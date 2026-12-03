// thermoscene/core.hpp - header-only C++17 port of the facet thermal step and LWIR band radiometry.
//
// Same algorithm as thermoscene/thermal.py: per-facet layered wall on vertex-centred finite volumes,
// backward Euler, surface T^4 linearised and iterated (Newton), lumped zones coupled implicitly by
// solving each facet system for two right-hand sides. No allocation inside step() after the first call.
// Intended to be wrapped by a game-engine component (see docs/UNREAL.md); depends only on the STL.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace thermoscene {

constexpr double kPi = 3.14159265358979323846;
constexpr double kH = 6.62607015e-34;
constexpr double kC = 299792458.0;
constexpr double kKB = 1.380649e-23;
constexpr double kSigma = 5.670374419184431e-8;   // 2 pi^5 k^4 / (15 h^3 c^2)
constexpr double kC1L = 2.0 * kH * kC * kC;
constexpr double kC2 = kH * kC / kKB;

// ------------------------------------------------------------------------------------ radiometry
inline double planck_radiance(double lam, double T) {
    const double x = kC2 / (lam * T);
    if (x > 700.0) return 0.0;
    return kC1L / std::pow(lam, 5) / std::expm1(x);
}

inline double planck_radiance_dT(double lam, double T) {
    const double x = kC2 / (lam * T);
    if (x > 700.0) return 0.0;
    const double em1 = std::expm1(x);
    return kC1L / std::pow(lam, 5) * x / T * (em1 + 1.0) / (em1 * em1);
}

// Gauss-Legendre nodes/weights on [-1, 1] by Newton iteration on P_n.
inline void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

class Band {
  public:
    explicit Band(double lam_lo = 8e-6, double lam_hi = 14e-6, int n = 96) {
        std::vector<double> x, w;
        gauss_legendre(n, x, w);
        lam_.resize(n);
        w_.resize(n);
        for (int i = 0; i < n; ++i) {
            lam_[i] = 0.5 * (lam_hi - lam_lo) * x[i] + 0.5 * (lam_hi + lam_lo);
            w_[i] = 0.5 * (lam_hi - lam_lo) * w[i];
        }
    }
    double radiance(double T) const {
        double s = 0.0;
        for (std::size_t i = 0; i < lam_.size(); ++i) s += w_[i] * planck_radiance(lam_[i], T);
        return s;
    }
    double radiance_dT(double T) const {
        double s = 0.0;
        for (std::size_t i = 0; i < lam_.size(); ++i) s += w_[i] * planck_radiance_dT(lam_[i], T);
        return s;
    }
    // brightness temperature for band radiance L (Newton from a Wien-like start)
    double temperature(double L, double T_guess = 300.0) const {
        double T = T_guess;
        for (int it = 0; it < 50; ++it) {
            const double dT = (radiance(T) - L) / radiance_dT(T);
            T -= dT;
            if (T < 50.0) T = 50.0;
            if (std::fabs(dT) < 1e-10) break;
        }
        return T;
    }
    // camera measurement equation (tau = 1) and its inverse
    double sensor_radiance(double T_obj, double eps, double T_refl) const {
        return eps * radiance(T_obj) + (1.0 - eps) * radiance(T_refl);
    }
    double apparent_temperature(double L, double eps_set, double T_refl_set) const {
        return temperature((L - (1.0 - eps_set) * radiance(T_refl_set)) / eps_set);
    }

  private:
    std::vector<double> lam_, w_;
};

// ------------------------------------------------------------------------------- thermal model
struct Layer {
    double thickness, k, rho, cp;
    int segments;
};

enum class Back { Adiabatic, Convective, Zone };

struct Material {
    std::vector<Layer> layers;
    double eps_lw = 0.9;
    Back back = Back::Adiabatic;
    double h_back = 0.0;
    double T_back = 293.15;
};

struct Zone {
    double capacity;          // J/K
    double T;                 // K
    double q_internal = 0.0;  // W
    double loss_UA = 0.0;     // W/K to air
};

class FacetModel {
  public:
    FacetModel(std::vector<Material> materials, std::vector<int> mat_index, std::vector<double> area,
               std::vector<int> zone_index, std::vector<Zone> zones, double T0)
        : mats_(std::move(materials)), mat_(std::move(mat_index)), area_(std::move(area)),
          zone_(std::move(zone_index)), zones_(std::move(zones)) {
        const std::size_t F = mat_.size();
        if (area_.size() != F || zone_.size() != F) throw std::invalid_argument("per-facet sizes differ");
        groups_.resize(mats_.size());
        for (std::size_t m = 0; m < mats_.size(); ++m) {
            Group& g = groups_[m];
            g.C.push_back(0.0);
            for (const Layer& L : mats_[m].layers) {
                const double dx = L.thickness / L.segments;
                for (int s = 0; s < L.segments; ++s) {
                    const double c = L.rho * L.cp * dx;
                    g.C.back() += 0.5 * c;
                    g.C.push_back(0.5 * c);
                    g.G.push_back(L.k / dx);
                }
            }
            g.M = g.C.size();
        }
        for (std::size_t f = 0; f < F; ++f) groups_.at(mat_[f]).facets.push_back(f);
        for (Group& g : groups_) {
            g.T.assign(g.facets.size() * g.M, T0);
            g.solA.assign(g.T.size(), 0.0);
            g.solB.assign(g.T.size(), 0.0);
        }
        surface_.assign(F, T0);
    }

    // Advance by dt. Per-facet arrays: absorbed solar (W/m2), longwave irradiation G_lw (W/m2),
    // exterior convection coefficient h (W/m2K), optional extra surface flux (W/m2).
    void step(double dt, double T_air, const double* q_solar, const double* G_lw, const double* h,
              const double* q_surface = nullptr, int newton_max = 8, double newton_tol = 1e-7) {
        const std::size_t F = mat_.size();
        lin_.assign(surface_.begin(), surface_.end());
        std::vector<double> Tz_new(zones_.size());
        for (std::size_t z = 0; z < zones_.size(); ++z) Tz_new[z] = zones_[z].T;
        std::vector<double> a(zones_.size()), b(zones_.size()), s_new(F);
        for (int it = 0; it < newton_max; ++it) {
            for (std::size_t m = 0; m < groups_.size(); ++m) solve_group(m, dt, T_air, q_solar, G_lw, h, q_surface);
            if (!zones_.empty()) {
                for (std::size_t z = 0; z < zones_.size(); ++z) {
                    a[z] = zones_[z].capacity / dt + zones_[z].loss_UA;
                    b[z] = zones_[z].capacity / dt * zones_[z].T + zones_[z].q_internal + zones_[z].loss_UA * T_air;
                }
                for (std::size_t m = 0; m < groups_.size(); ++m) {
                    const Group& g = groups_[m];
                    if (mats_[m].back != Back::Zone) continue;
                    for (std::size_t i = 0; i < g.facets.size(); ++i) {
                        const std::size_t f = g.facets[i];
                        const int z = zone_[f];
                        const double Ah = area_[f] * mats_[m].h_back;
                        a[z] += Ah * (1.0 - g.solB[i * g.M + g.M - 1]);
                        b[z] += Ah * g.solA[i * g.M + g.M - 1];
                    }
                }
                for (std::size_t z = 0; z < zones_.size(); ++z) Tz_new[z] = b[z] / a[z];
            }
            double change = 0.0;
            for (std::size_t m = 0; m < groups_.size(); ++m) {
                const Group& g = groups_[m];
                for (std::size_t i = 0; i < g.facets.size(); ++i) {
                    const std::size_t f = g.facets[i];
                    const double zf = mats_[m].back == Back::Zone ? Tz_new[zone_[f]] : 0.0;
                    s_new[f] = g.solA[i * g.M] + zf * g.solB[i * g.M];
                    change = std::max(change, std::fabs(s_new[f] - lin_[f]));
                }
            }
            lin_ = s_new;
            newton_iters_ = it + 1;
            if (change < newton_tol) break;
        }
        // commit
        double ext = 0.0;
        for (std::size_t m = 0; m < groups_.size(); ++m) {
            Group& g = groups_[m];
            for (std::size_t i = 0; i < g.facets.size(); ++i) {
                const std::size_t f = g.facets[i];
                const double zf = mats_[m].back == Back::Zone ? Tz_new[zone_[f]] : 0.0;
                for (std::size_t j = 0; j < g.M; ++j) g.T[i * g.M + j] = g.solA[i * g.M + j] + zf * g.solB[i * g.M + j];
                const double Ts = g.T[i * g.M];
                surface_[f] = Ts;
                const double qs = q_surface ? q_surface[f] : 0.0;
                double q = q_solar[f] + mats_[m].eps_lw * (G_lw[f] - kSigma * Ts * Ts * Ts * Ts) + h[f] * (T_air - Ts) + qs;
                if (mats_[m].back == Back::Convective) q += mats_[m].h_back * (mats_[m].T_back - g.T[i * g.M + g.M - 1]);
                ext += area_[f] * q;
            }
        }
        for (std::size_t z = 0; z < zones_.size(); ++z) {
            ext += zones_[z].q_internal + zones_[z].loss_UA * (T_air - Tz_new[z]);
            zones_[z].T = Tz_new[z];
        }
        last_external_power_ = ext;
    }

    const std::vector<double>& surface() const { return surface_; }
    double zone_T(std::size_t z) const { return zones_.at(z).T; }
    int newton_iterations() const { return newton_iters_; }
    double last_external_power() const { return last_external_power_; }
    double stored_energy() const {
        double E = 0.0;
        for (const Group& g : groups_)
            for (std::size_t i = 0; i < g.facets.size(); ++i)
                for (std::size_t j = 0; j < g.M; ++j) E += area_[g.facets[i]] * g.C[j] * g.T[i * g.M + j];
        for (const Zone& z : zones_) E += z.capacity * z.T;
        return E;
    }

  private:
    struct Group {
        std::vector<std::size_t> facets;
        std::vector<double> C, G, T, solA, solB;
        std::size_t M = 0;
        std::vector<double> cp, dpA, dpB;   // Thomas scratch
    };

    void solve_group(std::size_t m, double dt, double T_air, const double* q_solar, const double* G_lw,
                     const double* h, const double* q_surface) {
        Group& g = groups_[m];
        const Material& mat = mats_[m];
        const std::size_t M = g.M;
        g.cp.resize(M);
        g.dpA.resize(M);
        g.dpB.resize(M);
        for (std::size_t i = 0; i < g.facets.size(); ++i) {
            const std::size_t f = g.facets[i];
            const double k4 = mat.eps_lw * kSigma;
            const double Tl = lin_[f];
            auto diag = [&](std::size_t j) {
                double d = g.C[j] / dt;
                if (j > 0) d += g.G[j - 1];
                if (j + 1 < M) d += g.G[j];
                if (j == 0) d += h[f] + 4.0 * k4 * Tl * Tl * Tl;
                if (j + 1 == M && mat.back != Back::Adiabatic) d += mat.h_back;
                return d;
            };
            auto rhsA = [&](std::size_t j) {
                double r = g.C[j] / dt * g.T[i * M + j];
                if (j == 0) {
                    r += q_solar[f] + mat.eps_lw * G_lw[f] + h[f] * T_air + (q_surface ? q_surface[f] : 0.0)
                         + 3.0 * k4 * Tl * Tl * Tl * Tl;
                }
                if (j + 1 == M && mat.back == Back::Convective) r += mat.h_back * mat.T_back;
                return r;
            };
            auto rhsB = [&](std::size_t j) { return (j + 1 == M && mat.back == Back::Zone) ? mat.h_back : 0.0; };
            // Thomas algorithm; off-diagonals are -G
            double d0 = diag(0);
            g.cp[0] = M > 1 ? -g.G[0] / d0 : 0.0;
            g.dpA[0] = rhsA(0) / d0;
            g.dpB[0] = rhsB(0) / d0;
            for (std::size_t j = 1; j < M; ++j) {
                const double low = -g.G[j - 1];
                const double den = diag(j) - low * g.cp[j - 1];
                g.cp[j] = j + 1 < M ? -g.G[j] / den : 0.0;
                g.dpA[j] = (rhsA(j) - low * g.dpA[j - 1]) / den;
                g.dpB[j] = (rhsB(j) - low * g.dpB[j - 1]) / den;
            }
            double* A = &g.solA[i * M];
            double* B = &g.solB[i * M];
            A[M - 1] = g.dpA[M - 1];
            B[M - 1] = g.dpB[M - 1];
            for (std::size_t j = M - 1; j-- > 0;) {
                A[j] = g.dpA[j] - g.cp[j] * A[j + 1];
                B[j] = g.dpB[j] - g.cp[j] * B[j + 1];
            }
        }
    }

    std::vector<Material> mats_;
    std::vector<int> mat_;
    std::vector<double> area_;
    std::vector<int> zone_;
    std::vector<Zone> zones_;
    std::vector<Group> groups_;
    std::vector<double> surface_, lin_;
    int newton_iters_ = 0;
    double last_external_power_ = 0.0;
};

}  // namespace thermoscene
