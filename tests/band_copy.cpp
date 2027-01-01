// Compares the BAND solver embedded in cpp/nmc.cpp with the bandsolver library it was copied from, on random
// systems. Prints the number of systems compared; exit code 1 at the first difference. Run by tests/test_band_copy.py.
#define main program_main
#include "../cpp/nmc.cpp"
#undef main

#include <cstdlib>
#include <random>

#include "bandsolver/band.hpp"

struct System {
    int n, nj;
    std::vector<double> A, B, D, G;
};

// entries between -1 and 1; the rows of some systems differ in scale by up to 1e6, as the models' equations do
System random_system(std::mt19937& gen, int n, int nj, bool scaled) {
    auto uniform = [&] { return 2.0 * (gen() / 4294967295.0) - 1.0; };
    System s{n, nj, {}, {}, {}, {}};
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < n; ++i) {
            const double size = scaled ? std::pow(10.0, 6.0 * uniform()) : 1.0;
            for (auto* m : {&s.A, &s.B, &s.D})
                for (int k = 0; k < n; ++k) m->push_back(size * uniform());
            s.G.push_back(size * uniform());
        }
    return s;
}

// what both solvers report: success, and the solution if there is one
void require_same(const System& s, const char* solver, bool copy_ok, const std::vector<double>& copy,
                  bool library_ok, const std::vector<double>& library) {
    if (copy_ok == library_ok && (!copy_ok || copy == library)) return;
    std::printf("%s, n = %d, nj = %d: ", solver, s.n, s.nj);
    if (copy_ok != library_ok) std::printf("only the %s solved it\n", copy_ok ? "copy" : "library");
    for (std::size_t i = 0; copy_ok && library_ok && i < copy.size(); ++i)
        if (copy[i] != library[i]) {
            std::printf("x[%d] = %.17g, library %.17g\n", static_cast<int>(i), copy[i], library[i]);
            break;
        }
    std::exit(1);
}

void compare(const System& s) {
    const std::vector<double> none(static_cast<std::size_t>(s.n) * s.n, 0.0);
    std::vector<double> copy, library(s.G.size());
    auto check = [&](const char* name, band::Pivot pivot, bandsolver::Pivot lib_pivot, bool exact) {
        const bool ok = band::solve(s.n, s.nj, s.A, s.B, s.D, s.G, copy, pivot, exact);
        const bandsolver::SystemView view{s.n,        s.nj,       s.A.data(),  s.B.data(),
                                          s.D.data(), s.G.data(), none.data(), none.data()};
        const auto info = bandsolver::solve(view, library.data(), lib_pivot,
                                            exact ? bandsolver::Singular::exact : bandsolver::Singular::relative);
        require_same(s, name, ok, copy, info.status == bandsolver::Status::ok, library);
    };
    check("partial pivoting", band::Pivot::partial, bandsolver::Pivot::partial, false);
    check("legacy pivoting", band::Pivot::legacy, bandsolver::Pivot::legacy, false);
    check("legacy pivoting, exact", band::Pivot::legacy, bandsolver::Pivot::legacy, true);
}

int main() {
    std::mt19937 gen(12345);
    int count = 0;
    for (int n = 1; n <= 10; ++n)
        for (int nj : {3, 4, 17, 60})
            for (int k = 0; k < 10; ++k) {
                System s = random_system(gen, n, nj, k % 2 == 1);
                compare(s);
                // a zero column, two equal rows, and a value that is not finite: all must fail alike
                const std::size_t block = static_cast<std::size_t>(gen() % nj) * n * n;
                System zero = s, equal = s, bad = s;
                for (int i = 0; i < n; ++i)
                    for (auto* m : {&zero.A, &zero.B, &zero.D})
                        for (int j = 0; j < nj; ++j) (*m)[(static_cast<std::size_t>(j) * n + i) * n] = 0.0;
                if (n > 1)
                    for (auto* m : {&equal.A, &equal.B, &equal.D})
                        std::copy_n(m->begin() + block, n, m->begin() + block + n);
                bad.B[block] = std::numeric_limits<double>::quiet_NaN();
                for (const System* q : {&zero, &equal, &bad}) compare(*q);
                count += 4;
            }
    std::printf("%d systems: the embedded solver and bandsolver agree\n", count);
    return 0;
}
