// Circuit devices as a small class hierarchy. Each device knows how to stamp itself into the MNA matrices,
// contribute to the source vector, and (if nonlinear) evaluate its currents and Jacobian. Adding a device means
// adding one class and one entry in the registry in devices.cpp; nothing else changes.
#pragma once
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using Trip = Eigen::Triplet<double>;

// Add v to entry (r, c) of a triplet list; 1-based indices, 0 is ground and is skipped.
inline void put(std::vector<Trip>& t, int r, int c, double v) {
    if (r > 0 && c > 0) t.emplace_back(r - 1, c - 1, v);
}

enum class Src { DC, AC, Time };   // which value of an independent source to use

// Time/AC description of an independent source.
struct Wave {
    double dc = 0, ac = 0;
    std::vector<double> pt, pv;    // PWL points
    bool sine = false;
    double off = 0, amp = 0, freq = 0;
    double at(double t) const;                              // value at time t
    double value(Src mode, double t) const;                 // AC magnitude, value at t, or DC value
    std::vector<double> breaks() const { return pt; }       // times where the slope jumps (PWL corners)
};

// Collects the linear part of the MNA system: (G + sC) x = b. Branch currents follow the node voltages.
struct Stamper {
    std::vector<Trip> g, c;
    int nodes = 0;
    void G(int r, int col, double v) { put(g, r, col, v); }
    void C(int r, int col, double v) { put(c, r, col, v); }
    int row(int br) const { return nodes + br; }            // 1-based row of branch current br
    void conductance(std::vector<Trip>& t, int a, int b, double v) {   // two-terminal pattern
        put(t, a, a, v); put(t, b, b, v); put(t, a, b, -v); put(t, b, a, -v);
    }
};

class Device {
public:
    std::string name;              // lower-case
    std::array<int, 4> n{};        // node ids, 0 = ground; meaning depends on the device
    int br = 0;                    // 1-based branch-current index, assigned by the parser when branches() > 0

    virtual ~Device() = default;
    virtual char kind() const = 0;                          // netlist letter
    virtual int branches() const { return 0; }              // extra unknowns (V, L, E each add one current)
    virtual bool nonlinear() const { return false; }
    virtual void stamp(Stamper&) const {}                   // linear contribution to G and C
    // Nonlinear devices: add currents leaving each node to f and derivatives to the Jacobian triplets.
    virtual void eval(const Eigen::VectorXd& x, Eigen::VectorXd& f, std::vector<Trip>& jac) const { (void)x; (void)f; (void)jac; }
    // Independent sources: add this source's contribution to the right-hand side b.
    virtual void source(Eigen::VectorXd& b, Src mode, double t, int nodes) const { (void)b; (void)mode; (void)t; (void)nodes; }
    virtual const Wave* wave() const { return nullptr; }    // independent sources expose their waveform
    virtual std::shared_ptr<const Device> with_dc(double v) const { (void)v; return nullptr; }   // source replaced by a DC value
};
using DevicePtr = std::shared_ptr<const Device>;            // devices are immutable once the netlist is parsed

using NodeFn = std::function<int(const std::string&)>;      // node name -> id, creating nodes on demand

// Build a device from the tokens of one netlist line (tokens[0] is the name). Throws on unknown letters or bad fields.
std::unique_ptr<Device> make_device(char kind, const std::vector<std::string>& tokens, const NodeFn& node);
