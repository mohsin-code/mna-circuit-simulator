// Command-line front end: sim netlist.sp [-o outdir]
// Parses directive arguments, calls the analyses and hands results to report.cpp.
#include <filesystem>
#include <fstream>
#include <iostream>

#include "analysis.hpp"
#include "report.hpp"

namespace fs = std::filesystem;

static Sweep ac_sweep(const std::vector<std::string>& a) {  // lin|dec N f1 f2
    if (a.size() < 4) throw std::runtime_error("sweep needs: lin|dec N f1 f2");
    return {lower(a[0]), std::stoi(a[1]), parse_value(a[2]), parse_value(a[3])};
}

static TranOpts tran_opts(const std::vector<std::string>& a) {   // step stop [be|tr] [adapt] [raw] [reltol=x] [abstol=x]
    if (a.size() < 2) throw std::runtime_error(".tran needs: step stop [be|tr] [adapt [reltol=x] [abstol=x] [raw]]");
    TranOpts o; o.h = parse_value(a[0]); o.tstop = parse_value(a[1]);
    for (size_t i = 2; i < a.size(); i++) {
        std::string k = lower(a[i]);
        if (k == "be") o.trap = false;
        else if (k == "tr") o.trap = true;
        else if (k == "adapt") o.adapt = true;
        else if (k == "raw") o.raw = true;
        else if (k.rfind("reltol=", 0) == 0) o.reltol = parse_value(k.substr(7));
        else if (k.rfind("abstol=", 0) == 0) o.abstol = parse_value(k.substr(7));
        else throw std::runtime_error(".tran: unknown option " + a[i]);
    }
    return o;
}

static void run(const Circuit& c, const Mna& m, const Directive& d, const Sweep* last_ac, const fs::path& out) {
    const auto& a = d.args;
    if (d.kind == "op") {
        print_op(c, op(c, m));
    } else if (d.kind == "dc") {
        if (a.size() < 4) throw std::runtime_error(".dc needs: source start stop step");
        write_csv(out / "dc.csv", dc(c, m, a[0], parse_value(a[1]), parse_value(a[2]), parse_value(a[3]), resolve(c, c.probes)));
    } else if (d.kind == "ac") {
        write_csv(out / "ac.csv", ac(c, m, ac_sweep(a), resolve(c, c.probes)));
    } else if (d.kind == "tran") {
        TranOpts o = tran_opts(a);
        TranStats st;
        Table t = tran(c, m, o, resolve(c, c.probes), &st);
        if (o.adapt) print_tran_stats(st);
        write_csv(out / "tran.csv", t);
    } else if (d.kind == "poles") {
        print_poles(poles(c, m));
    } else if (d.kind == "stats") {
        print_stats(lu_stats(c, m));
    } else if (d.kind == "reduce" || d.kind == "prima") {   // .reduce prima|awe q   (.prima q = .reduce prima q)
        std::vector<std::string> ra = a;
        if (d.kind == "prima") ra.insert(ra.begin(), "prima");
        if (ra.size() < 2) throw std::runtime_error(".reduce needs: prima|awe order");
        if (!last_ac) throw std::runtime_error(".reduce needs an .ac line before it to set the frequency range");
        Rom r = reduce(c, m, lower(ra[0]), std::stoi(ra[1]), *last_ac, resolve(c, c.probes).front());
        print_reduce(r, m.n);
        write_csv(out / ("reduce_" + r.method + ".csv"), r.resp);
    }
}

int main(int argc, char** argv) {
    fs::path file, out = ".";
    for (int i = 1; i < argc; i++) {
        std::string s = argv[i];
        if (s == "-o" && i + 1 < argc) out = argv[++i];
        else if (s == "-h" || s == "--help") { std::cout << "usage: sim netlist.sp [-o outdir]\n"; return 0; }
        else file = s;
    }
    if (file.empty()) { std::cerr << "usage: sim netlist.sp [-o outdir]\n"; return 1; }
    try {
        std::ifstream in(file);
        if (!in) throw std::runtime_error("cannot open " + file.string());
        Circuit c = parse(in);
        Mna m = build(c);
        fs::create_directories(out);
        std::cout << "nodes=" << c.nodes << " branches=" << c.nbr << " elements=" << c.devices.size() << "\n";
        std::vector<Directive> ds = c.directives;
        if (ds.empty()) ds.push_back({"op", {}});
        Sweep ac_range; const Sweep* last_ac = nullptr;
        for (auto& d : ds) {
            if (d.kind == "ac") { ac_range = ac_sweep(d.args); last_ac = &ac_range; }
            run(c, m, d, last_ac, out);
        }
    } catch (std::exception& e) { std::cerr << "error: " << e.what() << "\n"; return 1; }
}
