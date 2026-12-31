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

#include "GitSHA1.h"
#include "pepin-int.h"
#include "time_mem.h"

#include <iostream>
#include <iomanip>
#include <math.h>
#include <random>
#include <cmath>
#include <algorithm>

using std::cout;
using std::endl;

using namespace PepinIntNS;

// mpz_{get,set}_ui take unsigned long, which is 32 bits on Windows
static uint64_t mpz_get_u64(const mpz_t z) {
    if constexpr (sizeof(unsigned long) >= 8) return mpz_get_ui(z);
    uint64_t r = 0;
    mpz_export(&r, nullptr, -1, sizeof(r), 0, 0, z);
    return r;
}
static void mpz_set_u64(mpz_t z, uint64_t v) {
    if constexpr (sizeof(unsigned long) >= 8) mpz_set_ui(z, v);
    else mpz_import(z, 1, -1, sizeof(v), 0, 0, &v);
}

uint64_t PepinIntNS::calc_thresh(uint32_t n_cls, double epsilon, double delta) {
    const uint64_t t = (int)(4.0*(std::log2(n_cls+1)/
        (epsilon*epsilon))*std::log2(1.0/delta));
    // loose eps/delta with few clauses rounds to 0, which never terminates
    return std::max<uint64_t>(t, 16);
}

template<typename T>
void Bucket<T>::remove_half(std::mt19937_64& mtrand) {
    const auto orig_size = get_size();
    const uint64_t n = elems.num_samples();
    for(uint64_t at = 0; at < n; at++) {
        if (elems_dat[at].empty) continue;
        int ok = mtrand()&1;
        if (ok) continue;
        remove(at);
    }
    st.remove_half_calls++;
    st.removed_half += orig_size - get_size();
    if (orig_size > 0) {
        print_verb(2, " after: " << get_size() << " ratio: " << std::setprecision(2) << ((double)get_size()/(double)orig_size));
    }
}

template<typename T>
void Bucket<T>::remove_sol(const vector<Lit>& cl,
                        const vector<Weight>& var_weights,
                        std::mt19937_64& mtrand)
{
    const size_t size_before = get_size();
    uint64_t checked = 0;
    uint64_t lazy_bit = 0;
    uint64_t lazy_uniform = 0;
    uint64_t rand_pool = 0;
    uint32_t rand_pool_bits = 0;
    const uint64_t n = elems.num_samples();
    // Lookahead distance for the software prefetch. ~8 samples ahead lets
    // the memory subsystem keep multiple cache-line loads in flight, so
    // the bucket-wide pass becomes bandwidth-bound instead of latency-bound.
    constexpr uint64_t PREFETCH_AHEAD = 8;
    for(uint64_t at = 0; at < n; at++) {
        if (elems_dat[at].empty) continue;
        if (at + PREFETCH_AHEAD < n) {
            __builtin_prefetch(elems.sample_ref(at + PREFETCH_AHEAD), 0, 0);
        }
        elems_dat[at].checked++;
        checked++;

        auto sref = elems.sample_ref(at);
        bool sol = true;
        bool updated = false;
        for(const auto& lit: cl) {
            const uint32_t var = lit.var();
            const value v = elems.get_ref(sref, var);

            //lazy, let's make it real
            if (v == 3) {
                updated = true;
                WeightPrec w;

                if (all_default_weights || var_weights[var].divisor == 2) {
                    lazy_bit++;
                    if (rand_pool_bits == 0) {rand_pool = mtrand(); rand_pool_bits = 64;}
                    w = rand_pool & 1;
                    rand_pool_bits--;
                    rand_pool >>= 1;
                } else {
                    lazy_uniform++;
                    std::uniform_int_distribution<uint32_t> uid(0,var_weights[var].divisor-1);
                    w = uid(mtrand);
                }
                if ((all_default_weights && (w == 0))
                    || (!all_default_weights && w < var_weights[var].dividend)) {
                    elems.set_ref(sref, var, 1);
                    if (!lit.sign() != 1) {sol=false;break;}
                } else {
                    elems.set_ref(sref, var, 0);
                    if (!lit.sign() != 0) {sol=false;break;}
                }
            } else {
                //Filter on eager
                if (v != !lit.sign()) {sol=false;break;}
            }
        }
        if (sol) remove(at);
        else elems_dat[at].updated+=updated;
    }
    st.remove_sol_calls++;
    st.checked += checked;
    st.lazy_bit += lazy_bit;
    st.lazy_uniform += lazy_uniform;
    st.removed_sol += size_before - get_size();
    if (size_before > get_size()) {
        print_verb(2, "Filtered. Removed: " << size_before - get_size());
    }
}

template<typename T>
void Bucket<T>::print_contents() const {
    cout << "-- Bucket contents -- SZ: " << get_size() << endl;
    const uint64_t n = elems.num_samples();
    for(uint64_t at = 0; at < n; at++) {
        if (elems_dat[at].empty) continue;
        cout << "[" << std::setw(5) << at << "]: ";
        for(uint32_t v = 0; v < nvars; v++) {
            cout << (int)elems.get(at, v);
        }
        cout << endl;
    }
    cout << "-- Bucket contents end --: " << endl;
}

template<typename StorageType>
void PepinInt<StorageType>::set_n_cls(uint32_t n_cls) {
    thresh = calc_thresh(n_cls, epsilon, delta);
    print_verb(2, "Threshold computed: " << thresh
    << " -- cl num: " << n_cls
    << " epsilon: " << std::setprecision(5) << epsilon
    << " delta: " << std::setprecision(5) <<delta);

    n_cls_declared = n_cls;
    if (n_cls == 0) finalize();
}

template<typename StorageType>
PepinInt<StorageType>::PepinInt(const double _epsilon, const double _delta,
                     const uint32_t seed, const uint32_t _verbosity) :
    bucket(all_default_weights, _verbosity)
{
    mtrand.seed(seed);
    bucket.set_seed(seed);
    epsilon = _epsilon;
    delta = _delta;
    verbosity = _verbosity;

    // set sample probability to 1
    mpq_init(sampl_prob);
    mpz_init(tmp_z);

    //set prod_precision to 1
    mpz_init(prod_precision);
    mpz_set_ui(prod_precision, 1);

    //init ni
    mpz_init(ni);

    mpq_init(constant_one);
    mpq_set_ui(constant_one, 1, 1);

    mpz_init(n);



    mpz_init(ni_plus_bucketsz);


    mpq_init(weigh_num_sols);
    mpf_init2(low_prec_weigh_num_sols, 100);
    mpf_init2(low_prec_num_points, 1000);
}

template<typename StorageType>
PepinInt<StorageType>::~PepinInt()
{
    mpq_clear(constant_one);
    mpz_clear(ni);
    mpz_clear(prod_precision);
    mpq_clear(sampl_prob);
    mpz_clear(tmp_z);
    mpz_clear(n);
    mpz_clear(ni_plus_bucketsz);

    // Return values freed
    mpq_clear(weigh_num_sols);
    mpf_clear(low_prec_weigh_num_sols);
    mpf_clear(low_prec_num_points);
}

template<typename StorageType>
const char* PepinInt<StorageType>::get_version_info() const {
    return PepinIntNS::get_version_sha1();
}

template<typename StorageType>
const char* PepinInt<StorageType>::get_compilation_env() const {
    return PepinIntNS::get_compilation_env();
}

template<typename StorageType>
void PepinInt<StorageType>::get_cl_precision(const vector<Lit>& cl, mpz_t cl_prec_out)
{
    bool fast_ok = true;
    for(const Lit& l: cl) {
        if (weights[l.var()].divisor == 2 &&
            weights[l.var()].dividend == 1)
        {
            //
        } else {
            fast_ok = false;
            break;
        }
    }
    if (fast_ok) {
        st.cls_fast_prec++;
        // Not 2^(nvars-|cl|): other vars may have non-1/2 weights
        mpz_tdiv_q_2exp(cl_prec_out, prod_precision, cl.size());
    } else {
        st.cls_weighted_prec++;
        assert(cl.size() > 0);
        mpz_set(cl_prec_out, prod_precision);

        mpz_t x;
        mpz_init(x);
        mpz_set_ui(x, weights[cl[0].var()].divisor);
        for(uint32_t i = 1; i < cl.size(); i++) {
            uint32_t var = cl[i].var();
            mpz_mul_ui(x, x, weights[var].divisor);
        }
        mpz_divexact(cl_prec_out, cl_prec_out, x);
        mpz_clear(x);

        for(const Lit l: cl) {
            uint32_t var = l.var();
            if (!l.sign()) {
                mpz_mul_ui(cl_prec_out, cl_prec_out, weights[var].dividend);
            } else {
                mpz_mul_ui(cl_prec_out, cl_prec_out, weights[var].divisor-weights[var].dividend);
            }
        }
        if (mpz_sgn(cl_prec_out) == 0) st.cls_zero_prec++;
    }
}

template<typename StorageType>
void PepinInt<StorageType>::magic(const vector<Lit>& cl, mpz_t samples_needed)
{
    get_cl_precision(cl, n);

    print_verb(3, "Clause precision: " << n);

    // Smallest expbit with n*2^-expbit <= thresh, computed directly: halving one bit
    // at a time is quadratic when n has millions of bits (many vars/big divisors)
    uint32_t target = sampl_prob_expbit;
    const size_t nbits = mpz_sizeinbase(n, 2);
    const size_t tbits = 64 - __builtin_clzll(thresh);
    if (nbits > tbits + target + 1) target = nbits - tbits - 1; // still n > thresh*2^target
    mpz_set_u64(tmp_z, thresh);
    mpz_mul_2exp(tmp_z, tmp_z, target);
    while (mpz_cmp(n, tmp_z) > 0) {
        target++;
        mpz_mul_2exp(tmp_z, tmp_z, 1);
    }
    st.halve_quick += target - sampl_prob_expbit;
    while (sampl_prob_expbit < target) {
        sampl_prob_expbit++;
        // an empty bucket stays empty, no need to scan its slots
        if (bucket.get_size() == 0) {
            sampl_prob_expbit = target;
            break;
        }
        const uint64_t cur = num_cl_added + 1;
        const double pct = n_cls_declared ? 100.0*(double)cur/(double)n_cls_declared : 0.0;
        print_verb(1, "Removing half ... bucket size now: " << bucket.get_size()
            << "  cl: " << cur << "/" << n_cls_declared
            << " (" << std::fixed << std::setprecision(2) << pct << "%)"
            << "  T: " << std::setprecision(2) << cpuTime() << "s");
        bucket.remove_half(mtrand);
    }
    print_verb(2, "Sampl. prob is now: 2**-" << sampl_prob_expbit
        << " bucket size: " << bucket.get_size());
    mpz_set_ui(ni_plus_bucketsz, 0);

    // Poisson(n*p) is a poor stand-in for Binomial(n,p) when p is not small (TV
    // distance is up to p). Small p only: glibc's lgamma in libstdc++'s binomial
    // raises spurious FP exceptions for huge n, and n <= thresh/p.
    if (sampl_prob_expbit < 10 && mpz_sizeinbase(n, 2) <= 62) {
        st.binom_calls++;
        const double p = std::ldexp(1.0, -(int)sampl_prob_expbit);
        // libstdc++ takes log(1-p) for p==1, which traps with FE_DIVBYZERO enabled
        const uint64_t n_ui = mpz_get_u64(n);
        uint64_t s = 0;
        if (p == 1.0) s = n_ui;
        else if (p > 0 && n_ui > 0) {
            std::binomial_distribution<uint64_t> bin(n_ui, p);
            s = bin(mtrand);
        }
        mpz_set_u64(samples_needed, s);
    } else {
        poisson(n, samples_needed);
    }

    while(true)  {
        mpz_add_ui(ni_plus_bucketsz, samples_needed, bucket.get_size());
        print_verb(2, "bucket size: " << bucket.get_size());
        print_verb(2, "ni_plus_bucketsz:" << ni_plus_bucketsz);
        if (mpz_cmp_ui(ni_plus_bucketsz, thresh) < 0) {
            print_verb(3, "Less than threshold " << thresh << " -> breaking");
            break;
        }

        // binomial thinning: keeps Binomial/Poisson(n*p) exactly at n*p/2
        std::binomial_distribution<uint64_t> thin(mpz_get_u64(samples_needed), 0.5);
        mpz_set_u64(samples_needed, thin(mtrand));
        sampl_prob_expbit++;
        st.halve_thresh++;
        print_verb(2, "Sampl. prob is now: 2**-" << sampl_prob_expbit
        << " nvars-expprob = " << nvars-sampl_prob_expbit
        << " bucket size: " << bucket.get_size());
        if (bucket.get_size() > 0) {
            const uint64_t cur = num_cl_added + 1;
            const double pct = n_cls_declared ? 100.0*(double)cur/(double)n_cls_declared : 0.0;
            print_verb(1, "Removing half ... bucket size now: " << bucket.get_size()
                << "  cl: " << cur << "/" << n_cls_declared
                << " (" << std::fixed << std::setprecision(2) << pct << "%)"
                << "  T: " << std::setprecision(2) << cpuTime() << "s");
        }
        bucket.remove_half(mtrand);
    }
}

template<typename StorageType>
void PepinInt<StorageType>::poisson(mpz_t n_local, mpz_t samples_needed_out)
{
    // center = n*2^-expbit; via the double mantissa, an mpq product would need a gcd
    long n_exp;
    const double mant = mpz_get_d_2exp(&n_exp, n_local);
    const double center = std::ldexp(mant, (int)std::max<long>(n_exp - (long)sampl_prob_expbit, -2000));
    assert(!std::isinf(center));

    uint64_t ni = 0;
    if (center > 0) {
        std::poisson_distribution<uint64_t> poiss(center);
        ni = poiss(mtrand);
    }
    st.poisson_calls++;
    if (ni == 0) st.poisson_zero++;
    mpz_set_u64(samples_needed_out, ni);
    print_verb(2, "Poisson mu: " << center << " drew: " << ni);
}

struct SampleSorter {
    SampleSorter(const uint32_t _nvars, const vector<value>& _sol,
                 const vector<WeightPrec>& _w):
                 w(_w), sol(_sol), nvars(_nvars)
    {
    }

    bool operator()(const Sample& s1, const Sample& s2) const {
        for(uint32_t i = 0; i < nvars; i ++) {
            if (sol[s1.sol_at+i] != sol[s2.sol_at+i]) {
                return sol[s1.sol_at+i] < sol[s2.sol_at+i];
            }
        }
        for(uint32_t i = 0; i < nvars; i ++) {
            if (w[s1.ws_at+i] != w[s2.ws_at+i]) {
                return w[s1.ws_at+i] < w[s2.ws_at+i];
            }
        }

        assert(s1.gen_point != s2.gen_point);
        return s1.gen_point < s2.gen_point;
    }

    const vector<WeightPrec>& w;
    const vector<value>& sol;
    const uint32_t nvars;
};

struct SampleSorterGenpoint {
    bool operator()(const Sample& s1, const Sample& s2) const {
        //return TRUE when s1.gen_point is earlier
        return s1.gen_point < s2.gen_point;
    }
};

template<typename T>
uint64_t Bucket<T>::add_lazy(const vector<Lit>& cl, const uint64_t dnf_cl_num)
{
    const uint64_t at = add_lazy_common(dnf_cl_num);
    auto sref = elems.sample_ref(at);
    for(const Lit l: cl) elems.set_ref(sref, l.var(), !l.sign());
    size++;
    st.max_size = std::max(st.max_size, size);
    return at;
}

template<typename StorageType>
void PepinInt<StorageType>::add_samples(
        const vector<Lit>& cl, const uint64_t dnf_cl_num, const uint64_t num)
{
    st.cls_got_samples++;
    st.samples_added += num;
    added_samples_during_processing += num;
    for(uint64_t i = 0; i < num; i ++) {
        bucket.add_lazy(cl, dnf_cl_num);
    }
}

// Lazy samples are drawn with replacement, but the bucket must be a set: when the
// clause has few points, duplicates are likely, so draw distinct point indices
// (Floyd) and decode each into a full assignment. A point index is mixed-radix:
// first the weighted sub-points of the clause's own vars, then one digit per free
// var with radix = its divisor (sub-point r means var=1 iff r < dividend).
template<typename StorageType>
void PepinInt<StorageType>::add_distinct_samples(
        const vector<Lit>& cl, const uint64_t dnf_cl_num, const uint64_t num, const uint64_t npoints)
{
    st.cls_distinct++;
    st.samples_added += num;
    st.samples_distinct += num;
    added_samples_during_processing += num;

    uint64_t cl_points = 1;
    for(const Lit l: cl) {
        seen[l.var()] = 1;
        const auto& w = weights[l.var()];
        cl_points *= l.sign() ? w.divisor - w.dividend : w.dividend;
    }
    free_digits.clear();
    uint64_t check = cl_points;
    for(uint32_t v = 0; v < nvars; v++) {
        if (seen[v] || weights[v].divisor < 2) continue;
        free_digits.push_back(v);
        check *= weights[v].divisor;
    }
    for(const Lit l: cl) seen[l.var()] = 0;
    release_assert(check == npoints);

    chosen_set.clear();
    chosen.clear();
    for(uint64_t j = npoints - num; j < npoints; j++) {
        std::uniform_int_distribution<uint64_t> d(0, j);
        uint64_t t = d(mtrand);
        if (!chosen_set.insert(t).second) {t = j; chosen_set.insert(j);}
        chosen.push_back(t);
    }
    for(uint64_t idx: chosen) {
        const uint64_t at = bucket.add_lazy(cl, dnf_cl_num);
        idx /= cl_points;
        for(const uint32_t v: free_digits) {
            const auto& w = weights[v];
            bucket.set_val(at, v, (idx % w.divisor) < w.dividend);
            idx /= w.divisor;
        }
    }
}

template<typename T>
void Bucket<T>::print_elems_stats(const uint64_t tot_num_dnf_cls) const
{
    uint64_t num_elems = 0;
    uint64_t sum_dnf_cl_num = 0;
    uint64_t sum_updated = 0;
    uint64_t sum_checked = 0;
    uint64_t min_dnf_cl_num = std::numeric_limits<uint64_t>::max();
    uint64_t max_dnf_cl_num = 0;
    for(const auto& dat: elems_dat) {
        if (dat.empty) continue;
        num_elems++;
        sum_dnf_cl_num += dat.dnf_cl_num;
        sum_updated += dat.updated;
        sum_checked += dat.checked;
        min_dnf_cl_num = std::min(min_dnf_cl_num, dat.dnf_cl_num);
        max_dnf_cl_num = std::max(max_dnf_cl_num, dat.dnf_cl_num);
    }
    cout << "c Num elems: " << num_elems
    << " avg dnf_cl_num: " << std::setprecision(2) << std::fixed << (double)sum_dnf_cl_num/(double)num_elems
    << " avg num updated: " << std::setprecision(2) << std::fixed << (double)sum_updated/(double)num_elems
    << " avg num checked: " << std::setprecision(2) << std::fixed << (double)sum_checked/(double)num_elems
    << " max age: " << (tot_num_dnf_cls-min_dnf_cl_num)
    << " min age: " << (tot_num_dnf_cls-max_dnf_cl_num)
    << endl;
}

template<typename StorageType>
bool PepinInt<StorageType>::add_clause(const vector<Lit>& cl) {
    assert(thresh != 0 && "The number of clauses was not set beforehand!");
    if (num_cl_added == 0) {
        print_verb(2, "First clause added, calculating prod precision");
        // product tree: multiplying in one divisor at a time is quadratic in nvars
        vector<mpz_class> f;
        uint64_t acc = 1;
        for(const auto& w: weights) {
            if (acc > std::numeric_limits<uint64_t>::max() / w.divisor) {
                f.emplace_back(std::to_string(acc));
                acc = 1;
            }
            acc *= w.divisor;
        }
        f.emplace_back(std::to_string(acc));
        while (f.size() > 1) {
            for(size_t i = 0; i+1 < f.size(); i += 2) f[i/2] = f[i] * f[i+1];
            if (f.size() % 2) f[f.size()/2] = f.back();
            f.resize((f.size()+1)/2);
        }
        mpz_set(prod_precision, f[0].get_mpz_t());
        // weights are final once clauses start streaming
        bucket.set_weights(&weights);
        last_10k_time = cpuTime();
    }
    if (num_cl_added >= n_cls_declared) {
        cout << "ERROR: you are trying to add more clauses than were declared." << endl;
        exit(-1);
    }

    print_verb(2, "Adding clause: " << cl);
    print_verb(2, "CL num: " << num_cl_added);
    assert(bucket.nVars() == nVars());
    for(const Lit& l: cl) assert(l.var() < nvars);

    // No duplicates
    cl_tmp = cl;
    sort(cl_tmp.begin(), cl_tmp.end());
    cl_tmp.erase(unique( cl_tmp.begin(), cl_tmp.end() ), cl_tmp.end());
    if (cl_tmp.size() != cl.size()) st.cls_dup_lits++;
    if (cl_tmp.empty()) st.cls_empty++;

    // x and ~x are adjacent after sorting
    bool contradictory = false;
    for(uint32_t i = 1; i < cl_tmp.size(); i++) {
        if (cl_tmp[i-1].var() == cl_tmp[i].var()) {contradictory = true; break;}
    }

    if (contradictory) {
        st.cls_contradictory++;
        print_verb(2, "Clause has x and -x, it has no solutions, skipping");
    } else {
        print_verb(2, "Filtering bucket from solutions. Orig sz:" << bucket.get_size());
        bucket.remove_sol(cl_tmp, weights, mtrand);
        print_verb(2, "Bucket size now: " << bucket.get_size());
        if (verbosity >= 3) bucket.print_contents();

        // Computing number of samples needed
        magic(cl_tmp, ni);

        print_verb(2, "Generating " << ni << " samples");
        if (mpz_sizeinbase(ni, 2) > 64) {
            cout << "ERROR: ni does not fit a long unsigned int! Value is:" << endl;
            mpz_out_str(stdout, 10, ni);
            cout << endl;
            exit(-1);
        }
        uint64_t num_samples = mpz_get_u64(ni);
        if (num_samples >= 2 && mpz_sizeinbase(n, 2) <= 62 &&
            // s >= 2^21 means s^2*2^20 >= 2^62 > n; below that, no overflow
            (num_samples >= (1ULL << 21) || ((num_samples*num_samples) << 20) >= mpz_get_u64(n)))
        {
            add_distinct_samples(cl_tmp, num_cl_added, num_samples, mpz_get_u64(n));
        } else if (num_samples > 0) {
            add_samples(cl_tmp, num_cl_added, num_samples);
        }
    }

    num_cl_added++;
    if (verbosity >= 2) {
        cout << "-- after add_clause --" << endl;
        mpq_div_2exp(sampl_prob, constant_one, sampl_prob_expbit);
        //cout << "sampl_prob:" << sampl_prob << endl;
        cout << "bucket size:" << bucket.get_size() << endl;
        if (verbosity >= 3) bucket.print_contents();
        cout << "Threshold: " << thresh << endl;
    }
    if ((num_cl_added & 0x3fff) == 0x3fff) {
        print_verb(1, "--==>> Num CL processed: " << std::setw(10) << num_cl_added
        << " took T:" << std::setw(7) << std::setprecision(4) << cpuTime()-last_10k_time
        << " Bucket sz: " << std::setw(5) << bucket.get_size()
        << " sampl added since last print: " << added_samples_during_processing);
        last_10k_time = cpuTime();
        added_samples_during_processing = 0;
    }

    if (num_cl_added == n_cls_declared) {
        finalize();
        return true;
    }
    return false;
}

template<typename StorageType>
void PepinInt<StorageType>::finalize()
{
    print_verb(1, "*** Finished.***");
    print_verb(1, "Num CL processed: " << num_cl_added);
    if (verbosity >= 1) {
        if (bucket.get_size() > 0) bucket.print_elems_stats(num_cl_added);
        print_stats();
    }

    // bucket_size/sampl_prob/prod_precision
    mpq_set_ui(weigh_num_sols, bucket.get_size(), 1);
    mpq_div_2exp(sampl_prob, constant_one, sampl_prob_expbit);
    mpq_div(weigh_num_sols, weigh_num_sols, sampl_prob);
    mpq_t tmp2;
    mpq_init(tmp2);
    mpq_set_z(tmp2, prod_precision);
    mpq_div(weigh_num_sols, weigh_num_sols, tmp2);
    mpq_clear(tmp2);
    mpf_set_q(low_prec_weigh_num_sols, weigh_num_sols);

    // log2(0) would trap: FE_DIVBYZERO is enabled in the CLI
    if (bucket.get_size() == 0) {
        mpf_set_ui(low_prec_num_points, 0);
    } else {
        double buck_size_log2 = log2(bucket.get_size());
        buck_size_log2 += sampl_prob_expbit;
        print_verb(1, "Bucket expbit: " << sampl_prob_expbit << " bucket log2: " << log2(bucket.get_size()));
        print_verb(1, "bucket_size/sampl_prob : 2**" << buck_size_log2);

        // Bignum cannot do 2**(float), so: z*2**floor(float), z = 2**(float-floor(float))
        mpf_set_d(low_prec_num_points, std::exp2(buck_size_log2-std::floor(buck_size_log2)));
        // can be negative with fake vars and a small bucket; mp_bitcnt_t is unsigned
        const long e = (long)std::floor(buck_size_log2) - (long)num_fake_vars;
        if (e >= 0) mpf_mul_2exp(low_prec_num_points, low_prec_num_points, e);
        else mpf_div_2exp(low_prec_num_points, low_prec_num_points, -e);
    }
    ret_set = true;
}

template<typename StorageType>
void PepinInt<StorageType>::print_stats() const
{
    const auto& b = bucket.stats();
    uint64_t n_weighted = 0;
    uint64_t n_det = 0;
    for(uint32_t i = 0; i < nvars - num_fake_vars; i++) {
        const auto& w = weights[i];
        if (!(w.dividend == 1 && w.divisor == 2)) n_weighted++;
        if (w.dividend == 0 || w.dividend == w.divisor) n_det++;
    }
    auto p = [](const char* name, auto val) {
        cout << "c [stats] " << std::left << std::setw(24) << name << " " << val << endl;
    };
    p("repr", std::is_same_v<StorageType, HashElems> ? "hash" : "dense");
    p("vars", nvars - num_fake_vars);
    p("vars.fake", num_fake_vars);
    p("vars.weighted", n_weighted);
    p("vars.deterministic", n_det);
    p("thresh", thresh);
    p("cls", num_cl_added);
    p("cls.empty", st.cls_empty);
    p("cls.contradictory", st.cls_contradictory);
    p("cls.dup_lits", st.cls_dup_lits);
    p("cls.fast_prec", st.cls_fast_prec);
    p("cls.weighted_prec", st.cls_weighted_prec);
    p("cls.zero_prec", st.cls_zero_prec);
    p("cls.got_samples", st.cls_got_samples);
    p("samples.added", st.samples_added);
    p("samples.slot_new", b.slot_new);
    p("samples.slot_reused", b.slot_reused);
    p("binom.calls", st.binom_calls);
    p("cls.distinct", st.cls_distinct);
    p("samples.distinct", st.samples_distinct);
    p("poisson.calls", st.poisson_calls);
    p("poisson.zero", st.poisson_zero);
    p("halve.quick", st.halve_quick);
    p("halve.thresh", st.halve_thresh);
    p("remove_sol.calls", b.remove_sol_calls);
    p("remove_sol.checked", b.checked);
    p("remove_sol.removed", b.removed_sol);
    p("remove_sol.lazy_bit", b.lazy_bit);
    p("remove_sol.lazy_uniform", b.lazy_uniform);
    p("remove_half.calls", b.remove_half_calls);
    p("remove_half.removed", b.removed_half);
    p("bucket.max", b.max_size);
    p("bucket.final", bucket.get_size());
    p("expbit.final", sampl_prob_expbit);
}


template<typename StorageType>
void PepinInt<StorageType>::check_ready() const
{
    if (!ret_set) {
        cout << "ERROR, return value not yet available" << endl;
        assert(false);
        exit(-1);
    }
}

template<typename StorageType>
const mpf_t* PepinInt<StorageType>::get_low_prec_appx_num_points() const {
    check_ready();
    return &low_prec_num_points;
}
template<typename StorageType>
const mpf_t* PepinInt<StorageType>::get_low_prec_appx_weighted_sol() const {
    check_ready();
    return &low_prec_weigh_num_sols;
}
template<typename StorageType>
const mpq_t* PepinInt<StorageType>::get_appx_weighted_sol() const {
    check_ready();
    return &weigh_num_sols;
}

// Explicit template instantiations
namespace PepinIntNS {
    template class PepinInt<DenseElems>;
    template class PepinInt<HashElems>;
}
