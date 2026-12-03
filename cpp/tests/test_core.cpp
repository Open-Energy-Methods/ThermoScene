// Tests for thermoscene/core.hpp: reproduces the Python model on a golden case, conserves energy,
// matches an analytical radiative equilibrium, and reproduces the Python band radiance.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "thermoscene/core.hpp"

using namespace thermoscene;

static int failures = 0;
#define CHECK(cond, ...)                                  \
    do {                                                  \
        if (!(cond)) {                                    \
            ++failures;                                   \
            std::printf("FAIL %s:%d ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                     \
            std::printf("\n");                            \
        }                                                 \
    } while (0)

template <class T>
static std::vector<T> read_vec(std::ifstream& in, std::size_t n) {
    std::vector<T> v(n);
    for (auto& x : v) in >> x;
    return v;
}

static void golden(const std::string& path) {
    std::ifstream in(path);
    CHECK(in.good(), "cannot open %s", path.c_str());
    if (!in.good()) return;
    std::size_t nm;
    in >> nm;
    std::vector<Material> mats(nm);
    for (auto& m : mats) {
        int back, nl;
        in >> m.eps_lw >> back >> m.h_back >> m.T_back >> nl;
        m.back = static_cast<Back>(back);
        m.layers.resize(nl);
        for (auto& L : m.layers) in >> L.thickness >> L.k >> L.rho >> L.cp >> L.segments;
    }
    std::size_t F;
    in >> F;
    auto mi = read_vec<int>(in, F);
    auto area = read_vec<double>(in, F);
    auto zi = read_vec<int>(in, F);
    std::size_t nz;
    in >> nz;
    std::vector<Zone> zones(nz);
    for (auto& z : zones) in >> z.capacity >> z.T >> z.q_internal >> z.loss_UA;
    double T0;
    in >> T0;
    int steps;
    double dt;
    in >> steps >> dt;
    FacetModel model(mats, mi, area, zi, zones, T0);
    double worst_T = 0.0, worst_E = 0.0, worst_abs = 0.0, E_scale = 0.0;
    for (int k = 0; k < steps; ++k) {
        double T_air;
        in >> T_air;
        auto qs = read_vec<double>(in, F), G = read_vec<double>(in, F), h = read_vec<double>(in, F),
             qx = read_vec<double>(in, F), Ts = read_vec<double>(in, F), Tz = read_vec<double>(in, nz);
        const double E0 = model.stored_energy();
        model.step(dt, T_air, qs.data(), G.data(), h.data(), qx.data(), 30, 1e-12);
        const double dE = model.stored_energy() - E0;
        const double res = std::fabs(dE - dt * model.last_external_power());
        worst_abs = std::max(worst_abs, res);
        E_scale = std::max(E_scale, std::fabs(dE));
        worst_E = std::max(worst_E, res / std::fabs(dE));
        for (std::size_t f = 0; f < F; ++f) worst_T = std::max(worst_T, std::fabs(model.surface()[f] - Ts[f]));
        for (std::size_t z = 0; z < nz; ++z) worst_T = std::max(worst_T, std::fabs(model.zone_T(z) - Tz[z]));
    }
    std::printf("golden: %d steps, %zu facets, max |C++ - Python| = %.3e K\n", steps, F, worst_T);
    std::printf("energy: max residual %.3e J per step (largest step change %.3e J; worst ratio %.3e)\n", worst_abs,
                E_scale, worst_E);
    CHECK(worst_T < 1e-8, "C++ differs from Python by %g K", worst_T);
    CHECK(worst_abs < 1e-9 * E_scale, "energy residual %g J", worst_abs);
    std::size_t nb;
    in >> nb;
    auto T = read_vec<double>(in, nb), L = read_vec<double>(in, nb);
    Band band;
    double worst_L = 0.0, worst_inv = 0.0;
    for (std::size_t i = 0; i < nb; ++i) {
        worst_L = std::max(worst_L, std::fabs(band.radiance(T[i]) / L[i] - 1.0));
        worst_inv = std::max(worst_inv, std::fabs(band.temperature(L[i]) - T[i]));
    }
    std::printf("band: max relative difference from Python %.3e, inversion error %.3e K\n", worst_L, worst_inv);
    CHECK(worst_L < 1e-12, "band radiance differs by %g", worst_L);
    CHECK(worst_inv < 1e-8, "inversion error %g", worst_inv);
}

static void radiative_equilibrium() {
    Material plate;
    plate.layers = {{0.001, 45.0, 7850.0, 470.0, 2}};
    plate.eps_lw = 0.9;
    FacetModel m({plate}, {0}, {1.0}, {-1}, {}, 300.0);
    const double alpha_G = 0.7 * 800.0, Tsky = 255.0;
    const double G = kSigma * std::pow(Tsky, 4), h = 0.0;
    for (int k = 0; k < 300; ++k) m.step(1e5, 290.0, &alpha_G, &G, &h);
    const double exact = std::pow((alpha_G + 0.9 * kSigma * std::pow(Tsky, 4)) / (0.9 * kSigma), 0.25);
    std::printf("radiative equilibrium: %.12f K vs exact %.12f K\n", m.surface()[0], exact);
    CHECK(std::fabs(m.surface()[0] - exact) < 1e-8, "equilibrium error %g", m.surface()[0] - exact);
}

int main(int argc, char** argv) {
    golden(argc > 1 ? argv[1] : "golden_case.txt");
    radiative_equilibrium();
    Band band;
    const double L = band.sensor_radiance(333.15, 0.08, 255.0);
    CHECK(std::fabs(band.apparent_temperature(L, 0.08, 255.0) - 333.15) < 1e-8, "measurement-equation round trip");
    std::printf(failures ? "%d FAILED\n" : "all C++ checks passed\n", failures);
    return failures ? 1 : 0;
}
