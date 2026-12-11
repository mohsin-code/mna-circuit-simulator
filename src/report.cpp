#include "report.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>

void write_csv(const std::filesystem::path& path, const Table& t) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path.string());
    f.precision(10);
    for (size_t i = 0; i < t.cols.size(); i++) f << (i ? "," : "") << t.cols[i];
    f << "\n";
    for (auto& r : t.rows) { for (size_t i = 0; i < r.size(); i++) f << (i ? "," : "") << r[i]; f << "\n"; }
    std::cout << "wrote " << path.string() << " (" << t.rows.size() << " rows)\n";
}

void print_op(const Circuit& c, const Eigen::VectorXd& x) {
    for (auto& p : resolve(c, c.probes, true)) std::cout << p.label << " = " << x(p.idx) << "\n";
    if (c.probes.empty())
        for (auto& d : c.devices) if (d->br) std::cout << "i(" << d->name << ") = " << x(c.nodes + d->br - 1) << "\n";
}

static void print_pole(cd s) {
    std::cout << s.real() << (s.imag() < 0 ? " - " : " + ") << std::abs(s.imag()) << "j\n";
}

void print_poles(const std::vector<cd>& poles) {
    std::cout << "poles (rad/s):\n";
    for (cd s : poles) { std::cout << "  "; print_pole(s); }
}

void print_stats(const LuStats& s) {
    std::printf("unknowns        %d (%d nodes + %d branch currents)\n", s.n, s.nodes, s.branches);
    std::printf("nnz(G) %ld, nnz(C) %ld, nnz(G+C) %ld   density %.4f%%\n", s.nnzG, s.nnzC, s.nnzA, 100.0 * s.nnzA / ((double)s.n * s.n));
    std::printf("ordering        COLAMD (Eigen::SparseLU default)\n");
    if (s.nnzL >= 0) std::printf("nnz(L) %ld, nnz(U) %ld   fill-in (L+U)/A = %.2f\n", s.nnzL, s.nnzU, double(s.nnzL + s.nnzU) / s.nnzA);
    else std::printf("nnz(L), nnz(U) n/a (needs Eigen >= 3.4.90)\n");
    std::printf("sparse LU       factor %.3f ms, solve %.4f ms\n", s.t_factor_ms, s.t_solve_ms);
    if (s.t_dense_ms >= 0) std::printf("dense LU        factor %.3f ms (sparse is %.1fx faster)\n", s.t_dense_ms, s.t_dense_ms / std::max(s.t_factor_ms, 1e-9));
    else std::printf("dense LU        skipped (n > 2000)\n");
}

void print_tran_stats(const TranStats& s) {
    std::cout << "adaptive .tran: " << s.accepted << " accepted, " << s.rejected << " rejected steps, " << s.factorizations << " factorizations\n";
}

void print_reduce(const Rom& r, int unknowns) {
    std::cout << "reduce " << r.method << ": order " << r.q << " of " << unknowns << " unknowns, "
              << (r.stable ? "stable" : "UNSTABLE") << " (" << r.poles.size() << " poles)\n";
    if (r.method == "prima") std::cout << "  orthogonality error ||V'V - I|| = " << r.ortho_err << "\n";
    for (cd s : r.poles) { std::cout << "  pole "; print_pole(s); }
    std::cout << "  moment   exact          reduced        rel.err\n";
    for (size_t k = 0; k < r.m_exact.size(); k++) {
        double e = r.m_exact[k], x = r.m_rom[k];
        std::printf("  m%-6zu %-14.6g %-14.6g %.2e\n", k, e, x, std::abs(e - x) / std::max(std::abs(e), 1e-300));
    }
    double emax = 0; for (double e : r.resp.column("abs_err")) emax = std::max(emax, e);
    std::cout << "  max |exact - reduced| over the sweep = " << emax << "\n";
}
