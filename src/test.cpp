/*
 Pepin

 Copyright (c) 2021 All rights reserved. Authors:
    Mate Soos
    Kuldeep S. Meel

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
#include <cmath>
#include <iostream>
using namespace PepinNS;

static int fails = 0;
static void check(const char* what, double got, double exact, double eps) {
  const bool ok = std::abs(got - exact) <= eps * exact;
  std::cout << what << ": " << got << " exact " << exact << (ok ? "" : "  FAIL") << std::endl;
  if (!ok) fails++;
}

int main() {
  // The README example: var 1 is true with probability 2/3
  Pepin pepin(0.1, 0.05);
  pepin.new_vars(20);
  pepin.set_var_weight(0, 2, 3);
  pepin.add_clause({itol(1), itol(2), itol(3)});
  check("weighted, 1 cube", mpf_get_d(*pepin.get_low_prec_appx_weighted_sol()), 1.0/6, 0.1);
  pepin.add_clause({itol(1), itol(-5)});
  check("weighted, 2 cubes", mpf_get_d(*pepin.get_low_prec_appx_weighted_sol()), 5.0/12, 0.1);
  check("weighted, exact type", mpq_get_d(*pepin.get_appx_weighted_sol()), 5.0/12, 0.1);

  for (auto repr : {RepresentationType::DENSE, RepresentationType::HASH, RepresentationType::AUTO}) {
    Pepin p(0.1, 0.05, 7, 0, repr);
    if (p.new_vars(21) != 24 || p.nVars() != 24) { std::cout << "nVars FAIL" << std::endl; fails++; }
    p.add_clause({itol(1), itol(2), itol(3)});
    p.add_clause({itol(1), itol(-5)});
    p.add_clause({itol(4), itol(-4)}); // no solutions
    check("points", mpf_get_d(*p.get_low_prec_appx_num_points()), 655360, 0.1);
    check("probability", mpf_get_d(*p.get_low_prec_appx_weighted_sol()), 0.3125, 0.1);
  }
  std::cout << (fails ? "FAILED" : "OK") << std::endl;
  return fails ? 1 : 0;
}
