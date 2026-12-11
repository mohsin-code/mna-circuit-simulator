#include "mna.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

using Eigen::VectorXd;
using Trip = Eigen::Triplet<double>;

namespace {
constexpr double GMIN = 1e-12;  // shunt conductance on every node: keeps DC matrices non-singular
}  // namespace

Mna build(const Circuit& c) {
    Mna m; m.n = c.nodes + c.nbr;
    Stamper st; st.nodes = c.nodes;
    for (auto& d : c.devices) d->stamp(st);
    for (int i = 1; i <= c.nodes; i++) st.G(i, i, GMIN);
    m.G.resize(m.n, m.n); m.C.resize(m.n, m.n);
    m.G.setFromTriplets(st.g.begin(), st.g.end()); m.C.setFromTriplets(st.c.begin(), st.c.end());
    return m;
}

VectorXd sources(const Circuit& c, Src mode, double t) {
    VectorXd b = VectorXd::Zero(c.nodes + c.nbr);
    for (auto& d : c.devices) d->source(b, mode, t, c.nodes);
    return b;
}

void nl_eval(const Circuit& c, const VectorXd& x, VectorXd& f, SpMat& J) {
    f = VectorXd::Zero(x.size());
    std::vector<Trip> jt;
    for (auto& d : c.devices) if (d->nonlinear()) d->eval(x, f, jt);
    J.resize(x.size(), x.size());
    J.setFromTriplets(jt.begin(), jt.end());
}

LuReal::LuReal(SpMat A) {
    A.makeCompressed();
    lu.compute(A);
    if (lu.info() != Eigen::Success) throw std::runtime_error("singular matrix (floating node, or loop of voltage sources/inductors?)");
}
VectorXd LuReal::solve(const VectorXd& b) const {
    VectorXd x = lu.solve(b);
    if (!x.allFinite()) throw std::runtime_error("singular matrix (non-finite solution)");
    return x;
}

int newton(const Circuit& c, const SpMat& A, const VectorXd& r, VectorXd& x) {
    VectorXd f; SpMat J;
    for (int it = 1; it <= 100; it++) {
        nl_eval(c, x, f, J);
        VectorXd res = A * x + f - r;
        SpMat M = A + J;
        VectorXd dx = -LuReal(M).solve(res);  // ponytail: refactors every iteration; reuse the pattern if profiling says so
        double big = dx.head(c.nodes).cwiseAbs().maxCoeff();
        if (big > 1.0) dx *= 1.0 / big;       // damp: cap the node-voltage step at 1 V
        x += dx;
        if (dx.cwiseAbs().maxCoeff() < 1e-9 * (1 + x.cwiseAbs().maxCoeff())) return it;
    }
    return -1;
}
