#include "netlist.hpp"

#include <algorithm>
#include <cctype>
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

bool Circuit::nonlinear() const {
    return std::any_of(devices.begin(), devices.end(), [](const DevicePtr& d) { return d->nonlinear(); });
}
const Device* Circuit::find(const std::string& name) const {
    for (auto& d : devices) if (d->name == lower(name)) return d.get();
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
    NodeFn node = [&](const std::string& s) { return node_id(ck, s); };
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
        std::string d = lower(t[0]);
        if (d[0] == '.') {
            if (d == ".print") { for (size_t i = 1; i < t.size(); i++) ck.probes.push_back(lower(t[i])); }
            else if (d == ".op" || d == ".dc" || d == ".ac" || d == ".tran" || d == ".poles" || d == ".prima" || d == ".reduce" || d == ".stats")
                ck.directives.push_back({d.substr(1), std::vector<std::string>(t.begin() + 1, t.end())});
            continue;  // .end and unknown directives are ignored
        }
        auto dev = make_device(std::toupper(t[0][0]), t, node);
        if (dev->branches()) dev->br = ++ck.nbr;
        ck.devices.push_back(std::move(dev));
    }
    if (ck.devices.empty()) throw std::runtime_error("netlist has no elements");
    return ck;
}
