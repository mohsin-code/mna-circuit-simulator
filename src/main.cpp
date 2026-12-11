// Command-line front end: sim netlist.sp [-o outdir]
#include <filesystem>
#include <cstdio>
#include <fstream>
#include <iostream>

#include "analysis.hpp"

namespace fs = std::filesystem;

static void write_csv(const fs::path& path, const Table& t) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path.string());
    f.precision(10);
    for (size_t i = 0; i < t.cols.size(); i++) f << (i ? "," : "") << t.cols[i];
    f << "\n";
    for (auto& r : t.rows) { for (size_t i = 0; i < r.size(); i++) f << (i ? "," : "") << r[i]; f << "\n"; }
    std::cout << "wrote " << path.string() << " (" << t.rows.size() << " rows)\n";
}

static Sweep ac_sweep(const std::vector<std::string>& a) {  // lin|dec N f1 f2
    if (a.size() < 4) throw std::runtime_error("sweep needs: lin|dec N f1 f2");
    return {lower(a[0]), std::stoi(a[1]), parse_value(a[2]), parse_value(a[3])};
}

static void run(const Circuit& c, const Mna& m, const Directive& d, const Sweep* last_ac, const fs::path& out) {
    const auto& a = d.args;
    if (d.kind == "op") {
        Eigen::VectorXd x = op(c, m);
        for (auto& p : resolve(c, c.probes, true)) std::cout << p.label << " = " << x(p.idx) << "\n";
        if (c.probes.empty())
            for (auto& e : c.elems) if (e.br) std::cout << "i(" << e.name << ") = " << x(c.nodes + e.br - 1) << "\n";
    } else if (d.kind == "dc") {
        if (a.size() < 4) throw std::runtime_error(".dc needs: source start stop step");
        write_csv(out / "dc.csv", dc(c, m, a[0], parse_value(a[1]), parse_value(a[2]), parse_value(a[3]), resolve(c, c.probes)));
    } else if (d.kind == "ac") {
        write_csv(out / "ac.csv", ac(c, m, ac_sweep(a), resolve(c, c.probes)));
    } else if (d.kind == "tran") {
        if (a.size() < 2) throw std::runtime_error(".tran needs: step stop [be|tr]");
        bool trap = a.size() < 3 || lower(a[2]) != "be";
        write_csv(out / "tran.csv", tran(c, m, parse_value(a[0]), parse_value(a[1]), trap, resolve(c, c.probes)));
    } else if (d.kind == "poles") {
        std::cout << "poles (rad/s):\n";
        for (cd s : poles(c, m)) std::cout << "  " << s.real() << (s.imag() < 0 ? " - " : " + ") << std::abs(s.imag()) << "j\n";
    } else if (d.kind == "reduce" || d.kind == "prima") {   // .reduce prima|awe q   (.prima q = .reduce prima q)
        std::vector<std::string> ra = a;
        if (d.kind == "prima") ra.insert(ra.begin(), "prima");
        if (ra.size() < 2) throw std::runtime_error(".reduce needs: prima|awe order");
        if (!last_ac) throw std::runtime_error(".reduce needs an .ac line before it to set the frequency range");
        Rom r = reduce(c, m, lower(ra[0]), std::stoi(ra[1]), *last_ac, resolve(c, c.probes).front());
        std::cout << "reduce " << r.method << ": order " << r.q << " of " << m.n << " unknowns, "
                  << (r.stable ? "stable" : "UNSTABLE") << " (" << r.poles.size() << " poles)\n";
        if (r.method == "prima") std::cout << "  orthogonality error ||V'V - I|| = " << r.ortho_err << "\n";
        for (cd s : r.poles) std::cout << "  pole " << s.real() << (s.imag() < 0 ? " - " : " + ") << std::abs(s.imag()) << "j\n";
        std::cout << "  moment   exact          reduced        rel.err\n";
        for (size_t k = 0; k < r.m_exact.size(); k++) {
            double e = r.m_exact[k], x = r.m_rom[k];
            std::printf("  m%-6zu %-14.6g %-14.6g %.2e\n", k, e, x, std::abs(e - x) / std::max(std::abs(e), 1e-300));
        }
        double emax = 0; for (double e : r.resp.column("abs_err")) emax = std::max(emax, e);
        std::cout << "  max |exact - reduced| over the sweep = " << emax << "\n";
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
        std::cout << "nodes=" << c.nodes << " branches=" << c.nbr << " elements=" << c.elems.size() << "\n";
        std::vector<Directive> ds = c.directives;
        if (ds.empty()) ds.push_back({"op", {}});
        Sweep ac_range; const Sweep* last_ac = nullptr;
        for (auto& d : ds) {
            if (d.kind == "ac") { ac_range = ac_sweep(d.args); last_ac = &ac_range; }
            run(c, m, d, last_ac, out);
        }
    } catch (std::exception& e) { std::cerr << "error: " << e.what() << "\n"; return 1; }
}
