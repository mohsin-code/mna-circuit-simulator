// Helpers shared between the analysis source files. Not part of the public API.
#pragma once
#include "analysis.hpp"

// G of the small-signal model: G itself for linear circuits, G + device Jacobian at the operating point otherwise.
SpMat linearized(const Circuit& c, const Mna& m);
// Frequencies of an .ac-style sweep (lin or dec).
std::vector<double> frequencies(const Sweep& s);
// Solve (G + j 2 pi f C) x = b with a sparse complex LU.
Eigen::VectorXcd solve_ac(const SpMat& G, const SpMat& C, const Eigen::VectorXd& b, double f);
