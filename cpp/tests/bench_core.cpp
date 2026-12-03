// Wall-clock cost of one thermal step for N facets (single thread), for the real-time budget.
#include <chrono>
#include <cstdio>
#include <vector>

#include "thermoscene/core.hpp"

using namespace thermoscene;

int main() {
    Material steel{{{0.0008, 45.0, 7850.0, 470.0, 2}}, 0.9, Back::Zone, 4.0, 293.15};
    Material asphalt{{{0.05, 0.75, 2300.0, 920.0, 5}, {0.95, 1.0, 1800.0, 1000.0, 10}}, 0.93, Back::Convective, 1e3, 283.15};
    for (std::size_t F : {1000u, 10000u, 100000u}) {
        std::vector<int> mi(F), zi(F);
        std::vector<double> area(F, 0.1), qs(F, 600.0), G(F, 330.0), h(F, 12.0);
        for (std::size_t f = 0; f < F; ++f) {
            mi[f] = f % 4 == 0 ? 0 : 1;
            zi[f] = mi[f] == 0 ? 0 : -1;
        }
        FacetModel m({steel, asphalt}, mi, area, zi, {{6e4, 290.0, 0.0, 10.0}}, 290.0);
        m.step(60.0, 293.0, qs.data(), G.data(), h.data());
        const int reps = F >= 100000 ? 5 : 50;
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) m.step(60.0, 293.0, qs.data(), G.data(), h.data());
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / reps;
        std::printf("facets %7zu  step %.3f ms  (%.1f us per facet, %d Newton iterations)\n", F, ms, 1e3 * ms / F,
                    m.newton_iterations());
    }
    return 0;
}
