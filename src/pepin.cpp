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

#include "pepin.h"
#include "pepin-int.h"
#include "GitSHA1.h"

#include <memory>

using namespace PepinIntNS;
using PepinNS::Lit;
using PepinNS::RepresentationType;

// Dense is faster while its bucket fits in the cache, and up to 10x+ slower when it does not
static constexpr uint64_t MAX_DENSE_BUCKET_BYTES = 8ULL << 20;

// With AUTO, the counter is created only once a clause arrives or a result is asked for,
// so that nvars and the clause count hint, if any, are known
struct PepinNS::PepinPrivate {
    PepinPrivate(double _epsilon, double _delta, uint32_t _seed, uint32_t _verbosity,
                 RepresentationType _repr) :
        epsilon(_epsilon), delta(_delta), seed(_seed), verbosity(_verbosity), repr(_repr)
    {
        if (repr != RepresentationType::AUTO) get();
    }

    PepinIntBase& get() {
        if (p) return *p;
        if (repr == RepresentationType::AUTO) {
            const uint64_t expected_cls = has_n_cls ? n_cls : 1U << 20;
            const uint64_t bytes = calc_thresh(expected_cls, epsilon, delta) * (pad_nvars(nvars) / 4);
            repr = bytes <= MAX_DENSE_BUCKET_BYTES ? RepresentationType::DENSE : RepresentationType::HASH;
            print_verb(1, "auto-selected representation: "
                << (repr == RepresentationType::HASH ? "hash" : "dense"));
        }
        if (repr == RepresentationType::HASH)
            p = std::make_unique<PepinInt<HashElems>>(epsilon, delta, seed, verbosity);
        else
            p = std::make_unique<PepinInt<DenseElems>>(epsilon, delta, seed, verbosity);
        if (has_nvars) p->new_vars(nvars);
        for(const auto& w: weights) p->set_var_weight(w.var, w.dividend, w.divisor);
        weights.clear();
        if (has_n_cls) p->set_n_cls(n_cls);
        return *p;
    }

    uint32_t new_vars(uint32_t n) {
        if (p || has_nvars) return get().new_vars(n);
        nvars = n;
        has_nvars = true;
        return pad_nvars(n);
    }

    void set_n_cls(uint32_t n) {
        if (p) { p->set_n_cls(n); return; }
        n_cls = n;
        has_n_cls = true;
    }

    void set_var_weight(uint32_t var, uint32_t dividend, uint32_t divisor) {
        if (p) p->set_var_weight(var, dividend, divisor);
        else weights.push_back({var, dividend, divisor});
    }

    uint32_t nVars() const {
        if (p) return p->nVars();
        return has_nvars ? pad_nvars(nvars) : 0;
    }

private:
    struct VarWeight { uint32_t var, dividend, divisor; };

    const double epsilon;
    const double delta;
    const uint32_t seed;
    const uint32_t verbosity;
    RepresentationType repr;
    uint32_t nvars = 0;
    uint32_t n_cls = 0;
    bool has_nvars = false;
    bool has_n_cls = false;
    std::vector<VarWeight> weights;
    std::unique_ptr<PepinIntBase> p;
};

PepinNS::Pepin::Pepin(const double epsilon, const double delta, const uint32_t seed,
          const uint32_t verbosity, const RepresentationType repr) :
    pepin(new PepinPrivate(epsilon, delta, seed, verbosity, repr)) {}
PepinNS::Pepin::~Pepin() { delete pepin; }

uint32_t PepinNS::Pepin::nVars() const { return pepin->nVars(); }
uint32_t PepinNS::Pepin::new_vars(const uint32_t n) { return pepin->new_vars(n); }


const mpf_t* PepinNS::Pepin::get_low_prec_appx_num_points() const {
    return pepin->get().get_low_prec_appx_num_points();
}
const mpf_t* PepinNS::Pepin::get_low_prec_appx_weighted_sol() const {
    return pepin->get().get_low_prec_appx_weighted_sol();
}
const mpq_t* PepinNS::Pepin::get_appx_weighted_sol() const {
    return pepin->get().get_appx_weighted_sol();
}

bool PepinNS::Pepin::add_clause(const std::vector<Lit>& cl) {
    return pepin->get().add_clause(cl);
}

void PepinNS::Pepin::set_var_weight(
        const uint32_t var,
        const uint32_t dividend,
        const uint32_t divisor)
{
    pepin->set_var_weight(var, dividend, divisor);
}

void PepinNS::Pepin::set_n_cls(uint32_t n_cls) { pepin->set_n_cls(n_cls); }
void PepinNS::Pepin::print_stats() const { pepin->get().print_stats(); }
const char* PepinNS::Pepin::get_version_sha1() { return PepinIntNS::get_version_sha1(); }
const char* PepinNS::Pepin::get_compilation_env() { return PepinIntNS::get_compilation_env(); }
