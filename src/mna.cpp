#include "mna.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

using Eigen::VectorXd;
using Trip = Eigen::Triplet<double>;

namespace {
constexpr double GMIN = 1e-12;  // shunt conductance on every node: keeps DC matrices non-singular
double ipow(double v, int p) { double r = 1; while (p-- > 0) r *= v; return r; }
void put(std::vector<Trip>& t, int r, int c, double v) { if (r > 0 && c > 0) t.emplace_back(r - 1, c - 1, v); }
}  // namespace

Mna build(Circuit& c) {
    c.nbr = 0;
    for (auto& e : c.elems) e.br = (e.type == 'V' || e.type == 'L' || e.type == 'E') ? ++c.nbr : 0;
    Mna m; m.n = c.nodes + c.nbr;
    std::vector<Trip> g, cc;
    for (auto& e : c.elems) {
        int a = e.n[0], b = e.n[1], k = c.nodes + e.br;
        auto two = [&](std::vector<Trip>& t, double v) { put(t, a, a, v); put(t, b, b, v); put(t, a, b, -v); put(t, b, a, -v); };
        switch (e.type) {
            case 'R': if (e.val == 0) throw std::runtime_error("zero-ohm resistor " + e.name); two(g, 1 / e.val); break;
            case 'C': two(cc, e.val); break;
            case 'L': case 'V': case 'E':
                put(g, a, k, 1); put(g, b, k, -1); put(g, k, a, -1); put(g, k, b, 1);   // branch row is -(Va - Vb ...) = ...: antisymmetric incidence
                if (e.type == 'L') put(cc, k, k, e.val);
                if (e.type == 'E') { put(g, k, e.n[2], e.val); put(g, k, e.n[3], -e.val); }  // Va - Vb = gain (Vc - Vd)
                break;
            case 'G':  // current gm (Vc - Vd) flows a -> b through the source
                put(g, a, e.n[2], e.val); put(g, a, e.n[3], -e.val); put(g, b, e.n[2], -e.val); put(g, b, e.n[3], e.val); break;
        }
    }
    for (int i = 1; i <= c.nodes; i++) put(g, i, i, GMIN);
    m.G.resize(m.n, m.n); m.C.resize(m.n, m.n);
    m.G.setFromTriplets(g.begin(), g.end()); m.C.setFromTriplets(cc.begin(), cc.end());
    return m;
}

VectorXd sources(const Circuit& c, Src mode, double t) {
    VectorXd b = VectorXd::Zero(c.nodes + c.nbr);
    for (auto& e : c.elems) {
        if (e.type != 'V' && e.type != 'I') continue;
        double v = mode == Src::AC ? e.w.ac : mode == Src::Time ? e.w.at(t) : e.w.at(0);
        if (e.type == 'V') b(c.nodes + e.br - 1) = -v;   // branch row carries the negated KVL equation
        else { if (e.n[0] > 0) b(e.n[0] - 1) -= v; if (e.n[1] > 0) b(e.n[1] - 1) += v; }  // I flows n0 -> n1 through the source
    }
    return b;
}

void nl_eval(const Circuit& c, const VectorXd& x, VectorXd& f, SpMat& J) {
    f = VectorXd::Zero(x.size());
    std::vector<Trip> jt;
    auto V = [&](int n) { return n > 0 ? x(n - 1) : 0.0; };
    auto F = [&](int n, double v) { if (n > 0) f(n - 1) += v; };
    for (auto& e : c.elems) {
        if (e.type == 'D') {
            double arg = (V(e.n[0]) - V(e.n[1])) / e.p2, lim = 40;
            double ex = std::exp(std::min(arg, lim));  // linear continuation past exp(40) avoids overflow
            double id = e.val * (ex - 1) + (arg > lim ? e.val * ex * (arg - lim) : 0), g = e.val / e.p2 * ex;
            F(e.n[0], id); F(e.n[1], -id);
            put(jt, e.n[0], e.n[0], g); put(jt, e.n[1], e.n[1], g); put(jt, e.n[0], e.n[1], -g); put(jt, e.n[1], e.n[0], -g);
        } else if (e.type == 'B') {  // polynomial current source: I = sum k prod V^p, d/dV by the product rule
            double I = 0;
            for (auto& mo : e.poly) {
                double term = mo.k;
                for (auto& [n, pw] : mo.f) term *= ipow(V(n), pw);
                I += term;
                for (size_t i = 0; i < mo.f.size(); i++) {
                    double g = mo.k * mo.f[i].second * ipow(V(mo.f[i].first), mo.f[i].second - 1);
                    for (size_t j = 0; j < mo.f.size(); j++) if (j != i) g *= ipow(V(mo.f[j].first), mo.f[j].second);
                    put(jt, e.n[0], mo.f[i].first, g); put(jt, e.n[1], mo.f[i].first, -g);
                }
            }
            F(e.n[0], I); F(e.n[1], -I);
        } else if (e.type == 'M') {  // square-law NMOS, symmetric: drain is the higher-potential terminal
            int d = e.n[0], gt = e.n[1], s = e.n[2];
            if (V(d) < V(s)) std::swap(d, s);
            double vds = V(d) - V(s), vov = V(gt) - V(s) - e.p2, beta = e.val, id = 0, gm = 0, gds = 0;
            if (vov > 0) {
                if (vds < vov) { id = beta * (vov * vds - vds * vds / 2); gm = beta * vds; gds = beta * (vov - vds); }  // triode
                else { id = beta / 2 * vov * vov; gm = beta * vov; }                                                    // saturation
            }
            F(d, id); F(s, -id);
            put(jt, d, gt, gm); put(jt, s, gt, -gm); put(jt, d, d, gds); put(jt, s, d, -gds);
            put(jt, d, s, -(gm + gds)); put(jt, s, s, gm + gds);
        }
    }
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
