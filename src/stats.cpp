// Sparse-solver statistics.
#include "analysis.hpp"

#include <chrono>
#include <stdexcept>
using namespace Eigen;

LuStats lu_stats(const Circuit& c, const Mna& m) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    LuStats s;
    s.n = m.n; s.nodes = c.nodes; s.branches = c.nbr;
    SpMat A = m.G + m.C; A.makeCompressed();
    s.nnzG = m.G.nonZeros(); s.nnzC = m.C.nonZeros(); s.nnzA = A.nonZeros();
    SparseLU<SpMat> lu;
    auto t0 = clk::now();
    lu.analyzePattern(A); lu.factorize(A);
    auto t1 = clk::now();
    if (lu.info() != Success) throw std::runtime_error("singular matrix (floating node, or loop of voltage sources/inductors?)");
    s.t_factor_ms = ms(t0, t1);
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
    s.nnzL = lu.nnzL(); s.nnzU = lu.nnzU();
#endif
    VectorXd rhs = VectorXd::Ones(m.n), x;
    auto t2 = clk::now();
    for (int i = 0; i < 10; i++) x = lu.solve(rhs);
    s.t_solve_ms = ms(t2, clk::now()) / 10;
    if (m.n <= 2000) {
        MatrixXd D = MatrixXd(A);
        auto t3 = clk::now();
        PartialPivLU<MatrixXd> dlu(D);
        s.t_dense_ms = ms(t3, clk::now());
    }
    return s;
}
