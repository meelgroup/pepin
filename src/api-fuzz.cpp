// Replays a script of library calls, for scripts/fuzz_test.py.
// Usage: pepin-api-fuzz EPS DELTA SEED auto|0|1 VERB COPIES SCRIPT
// Script lines: "v N", "w VAR NUM DEN", "c LIT... 0", "q" (query), "s" (stats).
// Copy 0 prints every query. The other copies run at the same time in their own threads,
// each querying a random subset, and must see the same values.

#include "pepin.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
using namespace PepinNS;
using std::string;
using std::vector;

struct Op { char kind; vector<int64_t> args; };
struct Result { string exact; double low; double points; };

static Result query(const Pepin& p) {
    Result r;
    char* s = mpq_get_str(nullptr, 10, *p.get_appx_weighted_sol());
    r.exact = s;
    free(s);
    r.low = mpf_get_d(*p.get_low_prec_appx_weighted_sol());
    r.points = mpf_get_d(*p.get_low_prec_appx_num_points());
    return r;
}

static vector<std::pair<size_t, Result>> replay(const vector<Op>& ops, double eps, double delta,
        uint32_t seed, RepresentationType repr, uint32_t verb, int copy) {
    std::mt19937_64 rng(copy);
    Pepin p(eps, delta, seed, copy == 0 ? verb : 0, repr);
    vector<std::pair<size_t, Result>> out;
    size_t qnum = 0;
    vector<Lit> cl;
    for (const auto& op : ops) {
        switch (op.kind) {
            case 'v': p.new_vars(op.args[0]); break;
            case 'w': p.set_var_weight(op.args[0], op.args[1], op.args[2]); break;
            case 'c':
                cl.clear();
                for (auto l : op.args) cl.push_back(itol(l));
                p.add_clause(cl);
                break;
            case 's': if (copy == 0) p.print_stats(); break;
            case 'q':
                if (copy == 0 || rng() % 3 == 0) out.emplace_back(qnum, query(p));
                qnum++;
                break;
        }
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc != 8) {
        std::cerr << "usage: pepin-api-fuzz EPS DELTA SEED auto|0|1 VERB COPIES SCRIPT" << std::endl;
        return 2;
    }
    const double eps = std::stod(argv[1]);
    const double delta = std::stod(argv[2]);
    const uint32_t seed = std::stoul(argv[3]);
    const string r = argv[4];
    const RepresentationType repr = r == "auto" ? RepresentationType::AUTO
        : r == "0" ? RepresentationType::DENSE : RepresentationType::HASH;
    const uint32_t verb = std::stoul(argv[5]);
    const int copies = std::stoi(argv[6]);

    vector<Op> ops;
    std::ifstream in(argv[7]);
    string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        Op op;
        ss >> op.kind;
        int64_t x;
        while (ss >> x) {
            if (op.kind == 'c' && x == 0) break;
            op.args.push_back(x);
        }
        ops.push_back(op);
    }

    vector<vector<std::pair<size_t, Result>>> res(copies);
    vector<std::thread> threads;
    for (int c = 1; c < copies; c++)
        threads.emplace_back([&, c] { res[c] = replay(ops, eps, delta, seed, repr, verb, c); });
    res[0] = replay(ops, eps, delta, seed, repr, verb, 0);
    for (auto& t : threads) t.join();

    int bad = 0;
    bool any_cl = false;
    size_t qnum = 0;
    for (const auto& op : ops) {
        if (op.kind == 'c') any_cl = true;
        if (op.kind != 'q') continue;
        const Result& a = res[0][qnum].second;
        std::cout << std::setprecision(17) << "q " << qnum << " " << a.exact << " " << a.low << " " << a.points << std::endl;
        mpq_class e(a.exact);
        const double ed = e.get_d();
        if (!(a.low >= 0) || !(a.points >= 0) || std::abs(a.low - ed) > 1e-9 * ed) {
            std::cout << "BAD query " << qnum << ": low-precision value " << a.low
                << " does not match " << a.exact << std::endl;
            bad++;
        }
        if (!any_cl && e != 0) {
            std::cout << "BAD query " << qnum << ": nonzero with no clauses" << std::endl;
            bad++;
        }
        qnum++;
    }
    for (int c = 1; c < copies; c++) {
        for (const auto& [i, b] : res[c]) {
            const Result& a = res[0][i].second;
            if (a.exact != b.exact || a.low != b.low || a.points != b.points) {
                std::cout << "BAD copy " << c << " query " << i << ": " << b.exact
                    << " vs " << a.exact << std::endl;
                bad++;
            }
        }
    }
    return bad ? 1 : 0;
}
