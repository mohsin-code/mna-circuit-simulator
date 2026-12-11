// Netlist data model and SPICE-style parser.
#pragma once
#include <array>
#include <istream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Time/AC description of an independent source.
struct Wave {
    double dc = 0, ac = 0;
    std::vector<double> pt, pv;  // PWL points
    bool sine = false;
    double off = 0, amp = 0, freq = 0;
    double at(double t) const;   // value at time t
    std::vector<double> breaks() const { return pt; }   // times where the slope jumps (PWL corners)
};

// One term of a polynomial source: k * prod(V(node)^power).
struct Mono { double k = 0; std::vector<std::pair<int, int>> f; };

// One circuit element. Types: R C L V I E(VCVS) G(VCCS) D(diode) M(NMOS) B(polynomial current source).
struct Element {
    char type = 0;
    std::string name;            // lower-case
    std::array<int, 4> n{};      // node ids, 0 = ground
    double val = 0, p2 = 0;      // see README for per-type meaning
    Wave w;
    std::vector<Mono> poly;      // B elements: I = sum of terms, flowing n[0] -> n[1]
    int br = 0;                  // 1-based branch-current index (V, L, E), set by build()
};

struct Directive {               // .op .dc .ac .tran .poles .prima
    std::string kind;
    std::vector<std::string> args;
};

struct Circuit {
    std::vector<Element> elems;
    std::vector<std::string> names{"0"};                 // node id -> name
    std::unordered_map<std::string, int> id{{"0", 0}, {"gnd", 0}};
    int nodes = 0;               // number of non-ground nodes
    int nbr = 0;                 // number of branch currents
    std::vector<Directive> directives;
    std::vector<std::string> probes;                     // from .print, e.g. "v(out)", "i(v1)"
    bool nonlinear() const;
    const Element* find(const std::string& name) const;
};

double parse_value(const std::string& s);  // "4.7k", "10u", "3Meg", "1e-9", "463pF"
Circuit parse(std::istream& in);           // throws std::runtime_error with a message
std::string lower(std::string s);
