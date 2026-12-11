// Operating point, DC sweep, AC sweep, poles, probe resolution.
#include "analysis.hpp"
#include "analysis_internal.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
using namespace Eigen;

const std::vector<double> Table::column(const std::string& name) const {
    auto it = std::find(cols.begin(), cols.end(), name);
    if (it == cols.end()) throw std::runtime_error("no column " + name);
    size_t j = it - cols.begin();
    std::vector<double> out;
    for (auto& r : rows) out.push_back(r[j]);
    return out;
}

std::vector<Probe> resolve(const Circuit& c, const std::vector<std::string>& specs, bool all_if_small) {
    std::vector<Probe> out;
    for (auto& s : specs) {
        size_t lp = s.find('('), rp = s.find(')');
        if (lp == std::string::npos || rp == std::string::npos || rp < lp) throw std::runtime_error("bad probe: " + s);
        std::string kind = s.substr(0, lp), name = s.substr(lp + 1, rp - lp - 1);
        if (kind == "v") {
            auto it = c.id.find(name);
            if (it == c.id.end() || it->second == 0) throw std::runtime_error("unknown node in probe " + s);
            out.push_back({s, it->second - 1});
        } else if (kind == "i") {
            const Device* e = c.find(name);
            if (!e || !e->br) throw std::runtime_error("probe " + s + ": only V, L and E elements have branch currents");
            out.push_back({s, c.nodes + e->br - 1});
        } else throw std::runtime_error("bad probe: " + s);
    }
    if (out.empty()) {  // default: every node if few, otherwise the last one
        int from = (all_if_small && c.nodes <= 12) ? 1 : c.nodes;
        for (int i = from; i <= c.nodes; i++) out.push_back({"v(" + c.names[i] + ")", i - 1});
    }
    return out;
}

VectorXd op(const Circuit& c, const Mna& m) {
    VectorXd x = VectorXd::Zero(m.n), b = sources(c, Src::DC);
    if (!c.nonlinear()) return LuReal(m.G).solve(b);
    if (newton(c, m.G, b, x) < 0) throw std::runtime_error("operating point did not converge");
    return x;
}

// Small-signal G: G plus the device Jacobian at the operating point (nonlinear circuits only).
SpMat linearized(const Circuit& c, const Mna& m) {
    if (!c.nonlinear()) return m.G;
    VectorXd x = op(c, m), f; SpMat J;
    nl_eval(c, x, f, J);
    return m.G + J;
}

Table dc(const Circuit& c, const Mna& m, const std::string& src, double start, double stop, double step, const std::vector<Probe>& p) {
    Circuit cc = c;  // sweep a private copy: the swept source is replaced by a DC source of the current value
    size_t idx = cc.devices.size();
    for (size_t i = 0; i < cc.devices.size(); i++) if (cc.devices[i]->name == lower(src) && cc.devices[i]->wave()) idx = i;
    if (idx == cc.devices.size()) throw std::runtime_error(".dc: no V or I source named " + src);
    const DevicePtr original = cc.devices[idx];
    if (step == 0 || (stop - start) * step < 0) throw std::runtime_error(".dc: bad step");
    Table t; t.cols.push_back(lower(src));
    for (auto& pr : p) t.cols.push_back(pr.label);
    VectorXd x = VectorXd::Zero(m.n);
    int npts = (int)std::floor((stop - start) / step + 1e-9) + 1;
    for (int i = 0; i < npts; i++) {
        double v = start + i * step;
        cc.devices[idx] = original->with_dc(v);
        VectorXd b = sources(cc, Src::DC);
        if (!c.nonlinear()) x = LuReal(m.G).solve(b);
        else if (newton(cc, m.G, b, x) < 0) throw std::runtime_error(".dc: Newton failed at " + std::to_string(v));  // warm start from previous point
        std::vector<double> row{v};
        for (auto& pr : p) row.push_back(x(pr.idx));
        t.rows.push_back(row);
    }
    return t;
}

std::vector<double> frequencies(const Sweep& s) {
    std::vector<double> f;
    if (s.n < 1) throw std::runtime_error("sweep needs at least 1 point");
    if (s.kind == "dec") {
        if (s.f1 <= 0 || s.f2 < s.f1) throw std::runtime_error(".ac dec needs 0 < f1 <= f2");
        for (int i = 0;; i++) { double v = s.f1 * std::pow(10.0, double(i) / s.n); if (v > s.f2 * (1 + 1e-9)) break; f.push_back(v); }
    } else {
        for (int i = 0; i < s.n; i++) f.push_back(s.n == 1 ? s.f1 : s.f1 + (s.f2 - s.f1) * i / (s.n - 1));
    }
    return f;
}

VectorXcd solve_ac(const SpMat& G, const SpMat& C, const VectorXd& b, double f) {
    SparseMatrix<cd> A = G.cast<cd>() + cd(0, 2 * std::numbers::pi * f) * C.cast<cd>();
    A.makeCompressed();
    SparseLU<SparseMatrix<cd>> lu(A);
    if (lu.info() != Success) throw std::runtime_error("singular matrix at f=" + std::to_string(f));
    return lu.solve(b.cast<cd>());
}

Table ac(const Circuit& c, const Mna& m, const Sweep& s, const std::vector<Probe>& p) {
    SpMat G = linearized(c, m);
    VectorXd b = sources(c, Src::AC);
    Table t; t.cols.push_back("freq");
    for (auto& pr : p) { t.cols.push_back(pr.label + "_mag"); t.cols.push_back(pr.label + "_deg"); }
    for (double f : frequencies(s)) {
        VectorXcd x = solve_ac(G, m.C, b, f);
        std::vector<double> row{f};
        for (auto& pr : p) { row.push_back(std::abs(x(pr.idx))); row.push_back(std::arg(x(pr.idx)) * 180 / std::numbers::pi); }
        t.rows.push_back(row);
    }
    return t;
}

// Transient analysis. Fixed step by default; with o.adapt the step follows the local truncation error (LTE),
// lands exactly on PWL corners, and restarts with a backward-Euler step after each corner.

std::vector<cd> poles(const MatrixXd& G, const MatrixXd& C) {   // s C x = -G x  ->  s = -1 / eig(G^-1 C)
    EigenSolver<MatrixXd> es(PartialPivLU<MatrixXd>(G).solve(C));
    std::vector<cd> p;
    double scale = es.eigenvalues().cwiseAbs().maxCoeff();
    for (int i = 0; i < G.rows(); i++) { cd l = es.eigenvalues()(i); if (std::abs(l) > 1e-12 * scale) p.push_back(-1.0 / l); }
    std::sort(p.begin(), p.end(), [](cd x, cd y) { return std::abs(x) < std::abs(y); });
    return p;
}
std::vector<cd> poles(const Circuit& c, const Mna& m) { return poles(MatrixXd(linearized(c, m)), MatrixXd(m.C)); }
