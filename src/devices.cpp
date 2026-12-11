// Nonlinear device models: diode, square-law NMOS, polynomial B source.
// For each device nl_eval adds the currents leaving its nodes to f(x) and the derivatives to the Jacobian J.
#include <algorithm>
#include <cmath>
#include <vector>

#include "mna.hpp"

using Eigen::VectorXd;
using Trip = Eigen::Triplet<double>;

namespace {
double ipow(double v, int p) { double r = 1; while (p-- > 0) r *= v; return r; }
}  // namespace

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
