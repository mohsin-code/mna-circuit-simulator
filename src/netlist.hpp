// Netlist data model and SPICE-style parser.
#pragma once
#include <istream>
#include <string>
#include <unordered_map>
#include <vector>

#include "devices.hpp"

struct Directive {               // .op .dc .ac .tran .poles .reduce .prima .stats
    std::string kind;
    std::vector<std::string> args;
};

struct Circuit {
    std::vector<DevicePtr> devices;
    std::vector<std::string> names{"0"};                 // node id -> name
    std::unordered_map<std::string, int> id{{"0", 0}, {"gnd", 0}};
    int nodes = 0;               // number of non-ground nodes
    int nbr = 0;                 // number of branch currents
    std::vector<Directive> directives;
    std::vector<std::string> probes;                     // from .print, e.g. "v(out)", "i(v1)"
    bool nonlinear() const;
    const Device* find(const std::string& name) const;   // by name, or nullptr
};

double parse_value(const std::string& s);  // "4.7k", "10u", "3Meg", "1e-9", "463pF"
Circuit parse(std::istream& in);           // throws std::runtime_error with a message
std::string lower(std::string s);
