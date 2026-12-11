#include "netlist.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <numbers>
#include <sstream>
#include <stdexcept>

std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

double parse_value(const std::string& s) {
    size_t pos = 0;
    double v;
    try { v = std::stod(s, &pos); } catch (...) { throw std::runtime_error("bad number: " + s); }
    std::string suf = lower(s.substr(pos));
    if (suf.rfind("meg", 0) == 0) return v * 1e6;
    if (suf.empty()) return v;
    switch (suf[0]) {
        case 'f': return v * 1e-15; case 'p': return v * 1e-12; case 'n': return v * 1e-9;
        case 'u': return v * 1e-6;  case 'm': return v * 1e-3;  case 'k': return v * 1e3;
        case 'g': return v * 1e9;   case 't': return v * 1e12;
    }
    return v;  // bare unit letter (F, H, V, ...)
}

double Wave::at(double t) const {
    if (sine) return off + amp * std::sin(2 * std::numbers::pi * freq * t);
    if (pt.empty()) return dc;
    if (t <= pt.front()) return pv.front();
    if (t >= pt.back()) return pv.back();
    size_t i = std::upper_bound(pt.begin(), pt.end(), t) - pt.begin();
    return pv[i - 1] + (pv[i] - pv[i - 1]) * (t - pt[i - 1]) / (pt[i] - pt[i - 1]);
}

bool Circuit::nonlinear() const {
    return std::any_of(elems.begin(), elems.end(), [](const Element& e) { return e.type == 'D' || e.type == 'M' || e.type == 'B'; });
}
const Element* Circuit::find(const std::string& name) const {
    for (auto& e : elems) if (e.name == lower(name)) return &e;
    return nullptr;
}

static int node_id(Circuit& c, const std::string& raw) {
    std::string k = lower(raw);
    auto it = c.id.find(k);
    if (it != c.id.end()) return it->second;
    int n = ++c.nodes;
    c.id[k] = n;
    c.names.push_back(k);
    return n;
}

Circuit parse(std::istream& in) {
    Circuit ck;
    std::string line;
    while (std::getline(in, line)) {
        std::vector<std::string> t;
        {   // tokenise; parentheses/commas are separators except in .print specs like v(out)
            std::istringstream first(line); std::string f; first >> f;
            bool keep = lower(f) == ".print";
            for (char& ch : line) if (ch == '\r' || ch == ',' || (!keep && (ch == '(' || ch == ')'))) ch = ' ';
            std::istringstream ss(line); std::string w;
            while (ss >> w) t.push_back(w);
        }
        if (t.empty() || t[0][0] == '*') continue;
        auto need = [&](size_t k) { if (t.size() < k) throw std::runtime_error("too few fields: " + line); };
        std::string d = lower(t[0]);
        if (d[0] == '.') {
            if (d == ".print") { for (size_t i = 1; i < t.size(); i++) ck.probes.push_back(lower(t[i])); }
            else if (d == ".op" || d == ".dc" || d == ".ac" || d == ".tran" || d == ".poles" || d == ".prima" || d == ".reduce" || d == ".stats")
                ck.directives.push_back({d.substr(1), std::vector<std::string>(t.begin() + 1, t.end())});
            continue;  // .end and unknown directives are ignored
        }
        Element e; e.type = std::toupper(t[0][0]); e.name = d;
        auto nd = [&](int i, size_t tok) { e.n[i] = node_id(ck, t[tok]); };
        switch (e.type) {
            case 'R': case 'C': case 'L': need(4); nd(0, 1); nd(1, 2); e.val = parse_value(t[3]); break;
            case 'V': case 'I': {
                need(4); nd(0, 1); nd(1, 2);
                for (size_t i = 3; i < t.size(); i++) {
                    std::string k = lower(t[i]);
                    if (k == "dc") { need(i + 2); e.w.dc = parse_value(t[++i]); }
                    else if (k == "ac") { need(i + 2); e.w.ac = parse_value(t[++i]); }
                    else if (k == "sin") { need(i + 4); e.w.sine = true; e.w.off = parse_value(t[i + 1]); e.w.amp = parse_value(t[i + 2]); e.w.freq = parse_value(t[i + 3]); i += 3; }
                    else if (k == "pwl") { for (i++; i + 1 < t.size(); i += 2) { e.w.pt.push_back(parse_value(t[i])); e.w.pv.push_back(parse_value(t[i + 1])); } }
                    else e.w.dc = parse_value(t[i]);
                }
                if (!e.w.pv.empty()) e.w.dc = e.w.pv.front();
                if (e.w.sine) e.w.dc = e.w.off;
                break; }
            case 'E': case 'G': need(6); for (int i = 0; i < 4; i++) nd(i, 1 + i); e.val = parse_value(t[5]); break;  // out+ out- ctl+ ctl- gain
            case 'D': need(3); nd(0, 1); nd(1, 2); e.val = t.size() > 3 ? parse_value(t[3]) : 1e-14; e.p2 = t.size() > 4 ? parse_value(t[4]) : 0.026; break;  // anode cathode [Is [nVt]]
            case 'M': need(6); for (int i = 0; i < 3; i++) nd(i, 1 + i); e.val = parse_value(t[4]); e.p2 = parse_value(t[5]); break;  // drain gate source beta Vt
            case 'B': {  // B n+ n- poly coef monomial [coef monomial ...]   monomial = node[^p][*node[^p]...]
                need(6); nd(0, 1); nd(1, 2);
                if (lower(t[3]) != "poly") throw std::runtime_error("B element supports only 'poly': " + line);
                if ((t.size() - 4) % 2) throw std::runtime_error("B element needs coefficient/monomial pairs: " + line);
                for (size_t i = 4; i + 1 < t.size(); i += 2) {
                    Mono mo; mo.k = parse_value(t[i]);
                    std::istringstream fs(t[i + 1]); std::string fac;
                    while (std::getline(fs, fac, '*')) {
                        size_t hat = fac.find('^');
                        int pw = hat == std::string::npos ? 1 : std::stoi(fac.substr(hat + 1));
                        if (pw < 1) throw std::runtime_error("power must be >= 1: " + t[i + 1]);
                        mo.f.push_back({node_id(ck, fac.substr(0, hat)), pw});
                    }
                    e.poly.push_back(mo);
                }
                break; }
            default: throw std::runtime_error("unknown element: " + t[0]);
        }
        ck.elems.push_back(e);
    }
    if (ck.elems.empty()) throw std::runtime_error("netlist has no elements");
    return ck;
}
