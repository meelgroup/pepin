/*
 PepinInt

 Copyright (c) 2021, Mate Soos and Kuldeep S. Meel. All rights reserved.

 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in
 all copies or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 THE SOFTWARE.
 */

#pragma once

#include <vector>
#include <cstdint>
#include <cassert>
#include <limits>
#include <random>
#include <iostream>
#include <utility>
#include <type_traits>
#include <algorithm>
#include <unordered_set>
#include <gmpxx.h>
#include <string.h>
#include "pepin.h"

using std::vector;
using std::pair;
using std::make_pair;
using std::cout;
using std::endl;


#define release_assert(a) \
    do { \
        if (!(a)) {\
            fprintf(stderr, "*** ASSERTION FAILURE in %s() [%s:%d]: %s\n", \
            __FUNCTION__, __FILE__, __LINE__, #a); \
            abort(); \
        } \
    } while (0)

using PepinNS::Lit;
namespace PepinIntNS {

typedef uint32_t WeightPrec;


#define print_verb(n, X) \
    if (verbosity >= n) cout << "c [dnfs] " << X << endl

struct Weight {
    Weight() {}
    Weight(WeightPrec _dividend, WeightPrec _divisor) :
        dividend(_dividend),
        divisor(_divisor)
    {
        assert(dividend <= divisor);
        bits_of_entropy = calc_bits_of_entropy();
    }
    WeightPrec dividend = 1;
    WeightPrec divisor = 2;
    double bits_of_entropy = 1.0;

    double calc_bits_of_entropy() const {
        if (dividend == 1 && divisor == 2) return 1;
        // TODO must calculate a sane entropy value. This is a VERY
        // weak estimate now
        return 0;
    }
};

typedef unsigned char value;

struct Sample {
    uint32_t sol_at;
    uint32_t ws_at;
    uint32_t gen_point;

    bool equals_sol_w(const Sample& other, uint32_t nvars,
                      const vector<value>& sol, const vector<WeightPrec>& w) const {
        for(uint32_t i = 0; i < nvars; i ++) {
            if (sol[sol_at+i] != sol[other.sol_at+i]) {
                return false;
            }
        }
        for(uint32_t i = 0; i < nvars; i ++) {
            if (w[ws_at+i] != w[other.ws_at+i]) {
                return false;
            }
        }
        return true;
    }
};

// Sample-indexed storage. Each "sample" holds nvars logical positions,
// each in {0, 1, 3=unset}. DenseElems packs all positions as 2-bit cells;
// HashElems stores only pinned positions and derives the rest from a seed.
//
// Hot path uses the *_ref accessors with a precomputed handle to skip the
// per-call (sample_idx * nvars / 4) multiplication on every get/set, and
// to let callers software-prefetch upcoming samples.
class DenseElems {
public:
    using SampleRef = uint8_t*;
    using ConstSampleRef = const uint8_t*;

    void set_nvars(uint32_t _nvars) {
        assert(_nvars % 4 == 0);
        nvars = _nvars;
        bytes_per_sample_ = _nvars / 4;
    }
    void set_seed(uint64_t /*s*/) {} // no-op: dense doesn't use seeds
    uint64_t num_samples() const { return n_samples; }

    SampleRef sample_ref(uint64_t sample_idx) {
        return data.data() + sample_idx * bytes_per_sample_;
    }
    ConstSampleRef sample_ref(uint64_t sample_idx) const {
        return data.data() + sample_idx * bytes_per_sample_;
    }

    static value get_ref(ConstSampleRef p, uint32_t var) {
        return (p[var >> 2] >> ((var & 3) << 1)) & 3;
    }
    static void set_ref(SampleRef p, uint32_t var, value val) {
        assert(val < 3);
        const uint32_t sub = (var & 3) << 1;
        uint8_t* b = p + (var >> 2);
        *b = (*b & ~((uint8_t)3 << sub)) | (uint8_t)(val << sub);
    }

    value get(uint64_t sample_idx, uint32_t var) const {
        return get_ref(sample_ref(sample_idx), var);
    }
    void set(uint64_t sample_idx, uint32_t var, value val) {
        set_ref(sample_ref(sample_idx), var, val);
    }

    // Append a new sample (all positions unset). Amortized O(nvars/4)
    // thanks to vector's exponential growth.
    uint64_t add_sample() {
        const uint64_t old_size = data.size();
        data.resize(old_size + bytes_per_sample_, 0xff);
        return n_samples++;
    }

    // Reset a previously allocated sample slot to all-unset (slot reuse).
    void reset_sample(uint64_t sample_idx) {
        memset(data.data() + sample_idx * bytes_per_sample_, 0xff, bytes_per_sample_);
    }

private:
    uint32_t nvars = 0;
    uint64_t bytes_per_sample_ = 0;
    uint64_t n_samples = 0;
    std::vector<uint8_t> data;
};

// Hash-based per-sample storage. Each sample is just a uint64_t seed plus
// the small sorted list of (var, value) pairs pinned by add_lazy. Unpinned
// vars are derived on demand from hash(seed, var) according to the var's
// weight, so the bucket is read-only during remove_sol scans.
class HashElems {
    struct Sample {
        uint64_t seed = 0;
        std::vector<std::pair<uint32_t, uint8_t>> pinnings; // sorted by var
    };

    static bool cmp_var(const std::pair<uint32_t, uint8_t>& p, uint32_t v) {
        return p.first < v;
    }

    // splitmix64 over (seed XOR varmix). Good enough for uniform single-bit
    // extraction; cheap (a few muls + shifts) and inlines well.
    static uint64_t mix(uint64_t seed, uint32_t var) {
        uint64_t x = seed ^ ((uint64_t)var * 0x9E3779B97F4A7C15ULL);
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
        return x ^ (x >> 31);
    }

public:
    using SampleRef = Sample*;
    using ConstSampleRef = const Sample*;

    void set_nvars(uint32_t _nvars) { nvars = _nvars; }
    void set_seed(uint64_t s) { seed_gen.seed(s); }
    void set_weights(const vector<Weight>* w, bool all_default) {
        weights = w;
        all_default_weights = all_default;
    }
    uint64_t num_samples() const { return samples.size(); }

    SampleRef sample_ref(uint64_t sample_idx) { return &samples[sample_idx]; }
    ConstSampleRef sample_ref(uint64_t sample_idx) const { return &samples[sample_idx]; }

    value get_ref(ConstSampleRef s, uint32_t var) const {
        const auto& p = s->pinnings;
        auto it = std::lower_bound(p.begin(), p.end(), var, cmp_var);
        if (it != p.end() && it->first == var) return it->second;
        const uint64_t h = mix(s->seed, var);
        if (all_default_weights) return (value)(h & 1);
        const Weight& w = (*weights)[var];
        // Lemire multiply-shift: uniform in [0, divisor) without a division
        return (value)((((h >> 32) * w.divisor) >> 32) < w.dividend);
    }

    static void set_ref(SampleRef s, uint32_t var, value val) {
        assert(val < 3);
        auto& p = s->pinnings;
        auto it = std::lower_bound(p.begin(), p.end(), var, cmp_var);
        if (it != p.end() && it->first == var) {
            it->second = (uint8_t)val;
        } else {
            p.emplace(it, var, (uint8_t)val);
        }
    }

    value get(uint64_t sample_idx, uint32_t var) const {
        return get_ref(sample_ref(sample_idx), var);
    }
    void set(uint64_t sample_idx, uint32_t var, value val) {
        set_ref(sample_ref(sample_idx), var, val);
    }

    uint64_t add_sample() {
        samples.emplace_back();
        samples.back().seed = seed_gen();
        return samples.size() - 1;
    }

    void reset_sample(uint64_t sample_idx) {
        Sample& s = samples[sample_idx];
        s.pinnings.clear();
        s.seed = seed_gen();
    }

private:
    uint32_t nvars = 0;
    const vector<Weight>* weights = nullptr;
    bool all_default_weights = true;
    std::mt19937_64 seed_gen;
    std::vector<Sample> samples;
};

struct BucketStats {
    uint64_t remove_sol_calls = 0;
    uint64_t checked = 0;
    uint64_t removed_sol = 0;
    uint64_t lazy_bit = 0;
    uint64_t lazy_uniform = 0;
    uint64_t remove_half_calls = 0;
    uint64_t removed_half = 0;
    uint64_t slot_new = 0;
    uint64_t slot_reused = 0;
    uint64_t max_size = 0;
};

class ElemDat {
public:
    explicit ElemDat (uint32_t  _dnf_cl_num)
        : dnf_cl_num(_dnf_cl_num)
    {}

    bool empty = false;
    uint32_t checked = 0;
    uint32_t updated = 0;
    uint64_t dnf_cl_num = 0; //step at which we generated it
};

template<typename T>
class Bucket {
public:
    Bucket (const bool& _all_default_weights, const uint32_t& _verbosity) :
        all_default_weights(_all_default_weights),
        verbosity(_verbosity)
    {}

    // Returns a sample_idx (not a linear position).
    uint64_t add_lazy_common(const uint64_t dnf_cl_num) {
        uint64_t at;
        if (empties.empty()) {
            st.slot_new++;
            at = elems.add_sample();
            elems_dat.push_back(ElemDat(dnf_cl_num));
        } else {
            st.slot_reused++;
            at = empties.back();
            empties.pop_back();
            elems.reset_sample(at);
            elems_dat[at] = ElemDat(dnf_cl_num);
        }
        return at;
    }

    uint64_t add_lazy(const vector<Lit>& cl, const uint64_t dnf_cl_num);
    void set_val(uint64_t at, uint32_t var, value v) { elems.set(at, var, v); }
    uint64_t get_size() const { return size; }
    const BucketStats& stats() const { return st; }
    size_t nVars() const { return nvars; }

    void remove_sol(const vector<Lit>& cl,
                    const vector<Weight>& var_weights,
                    std::mt19937_64& mtrand);

    void remove(const size_t at) {
        assert(elems_dat[at].empty == false);
        assert(elems.num_samples() > at);

        empties.push_back(at);
        elems_dat[at].empty = true;
        size--;
    }

    void remove_half(std::mt19937_64& mtrand);
    void print_contents() const;
    void set_nvars(uint64_t _nvars) {
        assert(_nvars > 0);
        assert(nvars == 0);
        nvars = _nvars;
        elems.set_nvars(_nvars);
    }
    void set_seed(uint64_t s) { elems.set_seed(s); }
    void set_weights(const vector<Weight>* w) {
        if constexpr (std::is_same_v<T, HashElems>) elems.set_weights(w, all_default_weights);
    }

    void print_elems_stats(const uint64_t tot_num_dnf_cls) const;

private:
    BucketStats st;
    uint64_t size = 0;
    uint32_t nvars = 0;
    T elems;
    vector<uint32_t> empties;
    vector<ElemDat> elems_dat;

    // inherited
    const bool& all_default_weights;
    const uint32_t verbosity;
};

// Base class for runtime polymorphism
struct PepinIntBase {
    virtual ~PepinIntBase() {}
    virtual void set_force_eager(const int _force_eager) = 0;
    virtual void set_fast_center_calc(const int _fast_center_calc) = 0;
    virtual uint32_t new_vars(uint32_t n) = 0;
    virtual bool add_clause(const vector<Lit>& cl) = 0;
    virtual uint32_t nVars() const = 0;
    virtual void set_var_weight(const uint32_t var, const uint32_t dividend, const uint32_t divisor) = 0;
    virtual void set_n_cls(uint32_t n_cls) = 0;
    virtual const mpf_t* get_low_prec_appx_num_points() const = 0;
    virtual const mpf_t* get_low_prec_appx_weighted_sol() const = 0;
    virtual const mpq_t* get_appx_weighted_sol() const = 0;
};

template<typename StorageType>
class PepinInt : public PepinIntBase {
public:
    PepinInt(const double _epsilon, const double _delta, const uint32_t seed,
              const uint32_t verbosity = 1);
    ~PepinInt();

    void set_force_eager(const int _force_eager) override {
        force_eager = _force_eager;
    }
    // no-op: the center caches it enabled are gone, the center is now cheap to compute
    void set_fast_center_calc(const int) override {}

    uint32_t new_vars(uint32_t n) override {
        release_assert(nvars == 0);
        // n == 0 still needs fake vars: the bucket cannot be 0 wide
        if (n == 0) num_fake_vars = 4;
        if ((n%4) != 0) num_fake_vars = 4-(n%4);
        n += num_fake_vars;
        print_verb(2, "fake num vars: " << num_fake_vars);

        nvars = n;
        weights.resize(nvars);
        bucket.set_nvars(nvars);
        seen.resize(nvars, false);

        return nvars;
    }

    bool add_clause(const vector<Lit>& cl) override;
    void magic(const vector<Lit>& cl, mpz_t ni);
    void get_cl_precision(const vector<Lit>& cl, mpz_t cl_prec_out);
    void poisson(mpz_t n_local, mpz_t samples_needed_out);
    void add_samples(const vector<Lit>& cl, const uint64_t dnf_cl_num, const uint64_t num_samples);
    void add_distinct_samples(const vector<Lit>& cl, const uint64_t dnf_cl_num,
                              const uint64_t num, const uint64_t npoints);

    void check_ready() const;
    void finalize();
    void print_stats() const;
    const mpf_t* get_low_prec_appx_num_points() const override;
    const mpf_t* get_low_prec_appx_weighted_sol() const override;
    const mpq_t* get_appx_weighted_sol() const override;

    uint32_t nVars() const override { return nvars; }
    inline void set_var_weight(
            const uint32_t var,
            const uint32_t dividend,
            const uint32_t divisor) override
    {
        if (num_cl_added > 0) {
            cout << "ERROR: weight of var " << var+1
                << " set after clauses were added. Weights must come first." << endl;
            exit(-1);
        }
        if (var >= nvars - num_fake_vars) {
            cout << "ERROR: weight given for var " << var+1
                << " but there are only " << nvars - num_fake_vars << " vars" << endl;
            exit(-1);
        }
        if (divisor == 0 || dividend > divisor) {
            cout << "ERROR: weight of var " << var+1 << " is " << dividend << "/" << divisor
                << ", it must be in [0,1] with a nonzero divisor" << endl;
            exit(-1);
        }
        if (!(dividend == 1 && divisor == 2)) all_default_weights = false;
        weights[var].dividend = dividend;
        weights[var].divisor = divisor;
        weights[var].bits_of_entropy =  weights[var].calc_bits_of_entropy();
        print_verb(2, "var " << (var+1)
        << " dividend:" << dividend
        << " divisor:" << divisor);
    }

    void set_n_cls(uint32_t n_cls) override;
    const char* get_version_info() const;
    const char* get_compilation_env() const;

private:

    // For calculating birthday paradox
    vector<Weight> weights;
    bool all_default_weights = true;
    vector<uint8_t> seen;

    uint32_t num_fake_vars = 0; // needed to be able to have nvars %4 == 0
    uint32_t nvars = 0;
    uint32_t n_cls_declared = 0;
    double epsilon;
    double delta;
    uint64_t thresh = 0; //intentionally wrong
    mpq_t sampl_prob;
    uint32_t sampl_prob_expbit = 0;
    mpz_t prod_precision;
    Bucket<StorageType> bucket;
    uint64_t num_cl_added = 0;
    uint32_t verbosity;
    bool force_eager = false;
    double last_10k_time;
    uint64_t added_samples_during_processing = 0;
    std::mt19937_64 mtrand;

    struct Stats {
        uint64_t cls_empty = 0;
        uint64_t cls_contradictory = 0;
        uint64_t cls_dup_lits = 0;
        uint64_t cls_fast_prec = 0;
        uint64_t cls_weighted_prec = 0;
        uint64_t cls_zero_prec = 0;
        uint64_t cls_got_samples = 0;
        uint64_t samples_added = 0;
        uint64_t binom_calls = 0;
        uint64_t cls_distinct = 0;
        uint64_t samples_distinct = 0;
        uint64_t poisson_calls = 0;
        uint64_t poisson_zero = 0;
        uint64_t halve_quick = 0;
        uint64_t halve_thresh = 0;
    } st;

    //constant values
    mpq_t constant_one;

    //temporaries
    mpz_t n;
    mpz_t ni_plus_bucketsz;
    mpz_t ni;
    mpz_t tmp_z;
    vector<Lit> cl_tmp;
    vector<uint32_t> free_digits;
    vector<uint64_t> chosen;
    std::unordered_set<uint64_t> chosen_set;

    // Return
    bool ret_set = false;
    mpq_t weigh_num_sols;
    mpf_t low_prec_weigh_num_sols;
    mpf_t low_prec_num_points;
};

}
