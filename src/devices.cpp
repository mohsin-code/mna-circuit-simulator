#include "devices.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "netlist.hpp"   // parse_value, lower

using Eigen::VectorXd;

double Wave::at(double t) const {
    if (sine) return off + amp * std::sin(2 * std::numbers::pi * freq * t);
    if (pt.empty()) return dc;
    if (t <= pt.front()) return pv.front();
    if (t >= pt.back()) return pv.back();
    size_t i = std::upper_bound(pt.begin(), pt.end(), t) - pt.begin();
    return pv[i - 1] + (pv[i] - pv[i - 1]) * (t - pt[i - 1]) / (pt[i] - pt[i - 1]);
}
double Wave::value(Src mode, double t) const { return mode == Src::AC ? ac : mode == Src::Time ? at(t) : at(0); }

namespace {

double ipow(double v, int p) { double r = 1; while (p-- > 0) r *= v; return r; }
double V(const VectorXd& x, int n) { return n > 0 ? x(n - 1) : 0.0; }      // node voltage, ground = 0
void F(VectorXd& f, int n, double v) { if (n > 0) f(n - 1) += v; }          // add to the KCL row of a node

// ---------- linear two-terminal devices ----------

class Resistor : public Device {
    double r;
public:
    Resistor(int a, int b, double ohms) : r(ohms) { n = {a, b}; if (r == 0) throw std::runtime_error("zero-ohm resistor"); }
    char kind() const override { return 'R'; }
    void stamp(Stamper& s) const override { s.conductance(s.g, n[0], n[1], 1 / r); }
};

class Capacitor : public Device {
    double cap;
public:
    Capacitor(int a, int b, double farads) : cap(farads) { n = {a, b}; }
    char kind() const override { return 'C'; }
    void stamp(Stamper& s) const override { s.conductance(s.c, n[0], n[1], cap); }
};

// Branch-current equations are stored negated (-(Va - Vb ...) = ...) so G has an antisymmetric incidence block.
void stamp_branch(Stamper& s, int a, int b, int k) {
    s.G(a, k, 1); s.G(b, k, -1); s.G(k, a, -1); s.G(k, b, 1);
}

class Inductor : public Device {
    double l;
public:
    Inductor(int a, int b, double henries) : l(henries) { n = {a, b}; }
    char kind() const override { return 'L'; }
    int branches() const override { return 1; }
    void stamp(Stamper& s) const override { int k = s.row(br); stamp_branch(s, n[0], n[1], k); s.C(k, k, l); }
};

// ---------- independent sources ----------

class VSource : public Device {
    Wave w;
public:
    VSource(int a, int b, Wave wave) : w(std::move(wave)) { n = {a, b}; }
    char kind() const override { return 'V'; }
    int branches() const override { return 1; }
    void stamp(Stamper& s) const override { stamp_branch(s, n[0], n[1], s.row(br)); }
    void source(VectorXd& b, Src mode, double t, int nodes) const override { b(nodes + br - 1) = -w.value(mode, t); }
    const Wave* wave() const override { return &w; }
    std::shared_ptr<const Device> with_dc(double v) const override {
        Wave d; d.dc = v;
        auto p = std::make_shared<VSource>(n[0], n[1], d); p->name = name; p->br = br; return p;
    }
};

class ISource : public Device {   // current flows n0 -> n1 through the source
    Wave w;
public:
    ISource(int a, int b, Wave wave) : w(std::move(wave)) { n = {a, b}; }
    char kind() const override { return 'I'; }
    void source(VectorXd& b, Src mode, double t, int) const override {
        double v = w.value(mode, t);
        if (n[0] > 0) b(n[0] - 1) -= v;
        if (n[1] > 0) b(n[1] - 1) += v;
    }
    const Wave* wave() const override { return &w; }
    std::shared_ptr<const Device> with_dc(double v) const override {
        Wave d; d.dc = v;
        auto p = std::make_shared<ISource>(n[0], n[1], d); p->name = name; return p;
    }
};

// ---------- controlled sources ----------

class Vcvs : public Device {   // Va - Vb = gain * (Vc - Vd)
    double gain;
public:
    Vcvs(int a, int b, int c, int d, double g) : gain(g) { n = {a, b, c, d}; }
    char kind() const override { return 'E'; }
    int branches() const override { return 1; }
    void stamp(Stamper& s) const override {
        int k = s.row(br);
        stamp_branch(s, n[0], n[1], k); s.G(k, n[2], gain); s.G(k, n[3], -gain);
    }
};

class Vccs : public Device {   // current gm * (Vc - Vd) flows a -> b through the source
    double gm;
public:
    Vccs(int a, int b, int c, int d, double g) : gm(g) { n = {a, b, c, d}; }
    char kind() const override { return 'G'; }
    void stamp(Stamper& s) const override {
        s.G(n[0], n[2], gm); s.G(n[0], n[3], -gm); s.G(n[1], n[2], -gm); s.G(n[1], n[3], gm);
    }
};

// ---------- nonlinear devices ----------

class Diode : public Device {   // I = Is (exp(V / nVt) - 1), anode n0, cathode n1
    double is, vt;
public:
    Diode(int a, int k, double is_, double vt_) : is(is_), vt(vt_) { n = {a, k}; }
    char kind() const override { return 'D'; }
    bool nonlinear() const override { return true; }
    void eval(const VectorXd& x, VectorXd& f, std::vector<Trip>& jac) const override {
        double arg = (V(x, n[0]) - V(x, n[1])) / vt, lim = 40;
        double ex = std::exp(std::min(arg, lim));   // linear continuation past exp(40) avoids overflow
        double id = is * (ex - 1) + (arg > lim ? is * ex * (arg - lim) : 0), g = is / vt * ex;
        F(f, n[0], id); F(f, n[1], -id);
        put(jac, n[0], n[0], g); put(jac, n[1], n[1], g); put(jac, n[0], n[1], -g); put(jac, n[1], n[0], -g);
    }
};

class Nmos : public Device {    // square-law, symmetric: the drain is whichever of n0, n2 is at the higher potential
    double beta, vth;
public:
    Nmos(int d, int g, int s, double b, double v) : beta(b), vth(v) { n = {d, g, s}; }
    char kind() const override { return 'M'; }
    bool nonlinear() const override { return true; }
    void eval(const VectorXd& x, VectorXd& f, std::vector<Trip>& jac) const override {
        int d = n[0], g = n[1], s = n[2];
        if (V(x, d) < V(x, s)) std::swap(d, s);
        double vds = V(x, d) - V(x, s), vov = V(x, g) - V(x, s) - vth, id = 0, gm = 0, gds = 0;
        if (vov > 0) {
            if (vds < vov) { id = beta * (vov * vds - vds * vds / 2); gm = beta * vds; gds = beta * (vov - vds); }   // triode
            else { id = beta / 2 * vov * vov; gm = beta * vov; }                                                       // saturation
        }
        F(f, d, id); F(f, s, -id);
        put(jac, d, g, gm); put(jac, s, g, -gm); put(jac, d, d, gds); put(jac, s, d, -gds);
        put(jac, d, s, -(gm + gds)); put(jac, s, s, gm + gds);
    }
};

struct Mono { double k = 0; std::vector<std::pair<int, int>> f; };   // k * prod(V(node)^power)

class PolySource : public Device {   // current sum(terms) flows n0 -> n1
    std::vector<Mono> poly;
public:
    PolySource(int a, int b, std::vector<Mono> p) : poly(std::move(p)) { n = {a, b}; }
    char kind() const override { return 'B'; }
    bool nonlinear() const override { return true; }
    void eval(const VectorXd& x, VectorXd& f, std::vector<Trip>& jac) const override {
        double I = 0;
        for (auto& mo : poly) {
            double term = mo.k;
            for (auto& [node, pw] : mo.f) term *= ipow(V(x, node), pw);
            I += term;
            for (size_t i = 0; i < mo.f.size(); i++) {   // product rule
                double g = mo.k * mo.f[i].second * ipow(V(x, mo.f[i].first), mo.f[i].second - 1);
                for (size_t j = 0; j < mo.f.size(); j++) if (j != i) g *= ipow(V(x, mo.f[j].first), mo.f[j].second);
                put(jac, n[0], mo.f[i].first, g); put(jac, n[1], mo.f[i].first, -g);
            }
        }
        F(f, n[0], I); F(f, n[1], -I);
    }
};

// ---------- netlist parsing: one maker per device letter ----------

using Tokens = std::vector<std::string>;
void need(const Tokens& t, size_t k) {
    if (t.size() < k) { std::string l; for (auto& s : t) l += s + " "; throw std::runtime_error("too few fields: " + l); }
}

Wave parse_wave(const Tokens& t, size_t from) {   // DC x | AC x | SIN(off amp freq) | PWL(t1 v1 ...) | bare number = DC
    Wave w;
    for (size_t i = from; i < t.size(); i++) {
        std::string k = lower(t[i]);
        if (k == "dc") { need(t, i + 2); w.dc = parse_value(t[++i]); }
        else if (k == "ac") { need(t, i + 2); w.ac = parse_value(t[++i]); }
        else if (k == "sin") { need(t, i + 4); w.sine = true; w.off = parse_value(t[i + 1]); w.amp = parse_value(t[i + 2]); w.freq = parse_value(t[i + 3]); i += 3; }
        else if (k == "pwl") { for (i++; i + 1 < t.size(); i += 2) { w.pt.push_back(parse_value(t[i])); w.pv.push_back(parse_value(t[i + 1])); } }
        else w.dc = parse_value(t[i]);
    }
    if (!w.pv.empty()) w.dc = w.pv.front();
    if (w.sine) w.dc = w.off;
    return w;
}

std::vector<Mono> parse_poly(const Tokens& t, const NodeFn& node) {   // B n+ n- poly coef monomial [coef monomial ...]
    need(t, 6);
    if (lower(t[3]) != "poly") throw std::runtime_error("B element supports only 'poly': " + t[0]);
    if ((t.size() - 4) % 2) throw std::runtime_error("B element needs coefficient/monomial pairs: " + t[0]);
    std::vector<Mono> out;
    for (size_t i = 4; i + 1 < t.size(); i += 2) {
        Mono mo; mo.k = parse_value(t[i]);
        std::istringstream fs(t[i + 1]); std::string fac;
        while (std::getline(fs, fac, '*')) {           // node[^p]
            size_t hat = fac.find('^');
            int pw = hat == std::string::npos ? 1 : std::stoi(fac.substr(hat + 1));
            if (pw < 1) throw std::runtime_error("power must be >= 1: " + t[i + 1]);
            mo.f.push_back({node(fac.substr(0, hat)), pw});
        }
        out.push_back(mo);
    }
    return out;
}

using Maker = std::function<std::unique_ptr<Device>(const Tokens&, const NodeFn&)>;

const std::unordered_map<char, Maker>& registry() {
    static const std::unordered_map<char, Maker> r = {
        {'R', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 4); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<Resistor>(a, b, parse_value(t[3])); }},
        {'C', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 4); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<Capacitor>(a, b, parse_value(t[3])); }},
        {'L', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 4); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<Inductor>(a, b, parse_value(t[3])); }},
        {'V', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 4); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<VSource>(a, b, parse_wave(t, 3)); }},
        {'I', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 4); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<ISource>(a, b, parse_wave(t, 3)); }},
        {'E', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 6); int a = nd(t[1]), b = nd(t[2]), c = nd(t[3]), d = nd(t[4]); return std::make_unique<Vcvs>(a, b, c, d, parse_value(t[5])); }},
        {'G', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 6); int a = nd(t[1]), b = nd(t[2]), c = nd(t[3]), d = nd(t[4]); return std::make_unique<Vccs>(a, b, c, d, parse_value(t[5])); }},
        {'D', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> {   // D anode cathode [Is [nVt]]
            need(t, 3); int a = nd(t[1]), k = nd(t[2]);
            return std::make_unique<Diode>(a, k, t.size() > 3 ? parse_value(t[3]) : 1e-14, t.size() > 4 ? parse_value(t[4]) : 0.026); }},
        {'M', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> {   // M drain gate source beta Vt
            need(t, 6); int d = nd(t[1]), g = nd(t[2]), s = nd(t[3]); return std::make_unique<Nmos>(d, g, s, parse_value(t[4]), parse_value(t[5])); }},
        {'B', [](const Tokens& t, const NodeFn& nd) -> std::unique_ptr<Device> { need(t, 6); int a = nd(t[1]), b = nd(t[2]); return std::make_unique<PolySource>(a, b, parse_poly(t, nd)); }},
    };
    return r;
}

}  // namespace

std::unique_ptr<Device> make_device(char kind, const std::vector<std::string>& tokens, const NodeFn& node) {
    auto it = registry().find(kind);
    if (it == registry().end()) throw std::runtime_error("unknown element: " + tokens[0]);
    auto d = it->second(tokens, node);
    d->name = lower(tokens[0]);
    return d;
}
