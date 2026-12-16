#pragma once

namespace app {

// Deterministic quadratures vs Monte Carlo for the n-ball volume.
// parallel = false (the main mode) runs everything single-threaded and writes
// results/ball_results.csv; parallel = true uses OpenMP for the quadratures and
// the threaded simulator for Monte Carlo and writes
// results/ball_results_parallel.csv.
// Plots are built separately by `make plot`.
void run_ball_demo(bool parallel = false);

} // namespace app
