// Modified Nodal Analysis: matrix stamping, source vectors, nonlinear devices, Newton solver.
//   (G + sC) x + f(x) = b      x = [node voltages ; branch currents of V, L, E elements]
// Branch rows are stored negated, so G has an antisymmetric incidence block and G + G^T is positive
// semi-definite for RLC networks. That is the form PRIMA's passivity/stability guarantee needs.
#pragma once
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <complex>
#include <vector>

#include "netlist.hpp"

// Add v to entry (r, c) of a triplet list; 1-based indices, 0 is ground and is skipped.
inline void put(std::vector<Eigen::Triplet<double>>& t, int r, int c, double v) {
    if (r > 0 && c > 0) t.emplace_back(r - 1, c - 1, v);
}

using SpMat = Eigen::SparseMatrix<double>;
using cd = std::complex<double>;

struct Mna {
    SpMat G, C;
    int n = 0;  // total unknowns
};

enum class Src { DC, AC, Time };

Mna build(Circuit& c);                                       // assigns branch indices, stamps G and C
Eigen::VectorXd sources(const Circuit& c, Src mode, double t = 0);

// f(x): nonlinear device currents leaving each node; J = df/dx.
void nl_eval(const Circuit& c, const Eigen::VectorXd& x, Eigen::VectorXd& f, SpMat& J);

// Sparse LU that throws on a singular matrix.
struct LuReal {
    Eigen::SparseLU<SpMat> lu;
    explicit LuReal(SpMat A);
    Eigen::VectorXd solve(const Eigen::VectorXd& b) const;
};

// Solve A x + f(x) = r by damped Newton from the guess in x. Returns iterations, or -1 if not converged.
int newton(const Circuit& c, const SpMat& A, const Eigen::VectorXd& r, Eigen::VectorXd& x);
