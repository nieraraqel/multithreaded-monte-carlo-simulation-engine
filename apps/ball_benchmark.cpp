#include "ball_benchmark.hpp"

#include "console.hpp"

#include "../deterministic/ball_integration.hpp"
#include "../engine/benchmark.hpp"
#include "../engine/parallel_simulator.hpp"
#include "../engine/simulator.hpp"
#include "../engine/statistics.hpp"
#include "../models/ball_volume_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>

namespace app {

static std::string fmt(const char *f, double v) {
  if (std::isnan(v))
    return "-";
  char buf[32];
  std::snprintf(buf, sizeof buf, f, v);
  return buf;
}

enum BallMethod { GRID, NESTED, CUBE, MONTE_CARLO, METHOD_COUNT };
static const char *METHOD_NAMES[METHOD_COUNT] = {"grid", "nested", "cube",
                                                 "mc"};

// Monte Carlo is averaged over a fixed number of independent runs. A single run
// is one random realization, so its eps is noise: the T*eps curve jumps by a
// factor of three between neighbouring dimensions. Averaging over k runs with
// different seeds makes eps a smooth quantity and gives it an uncertainty.
// k is fixed (rather than adapted per dimension) so that every point of the
// comparison is produced under the same rule.
static constexpr int MC_RUNS = 10;

struct BallRow {
  int n;
  double exact;
  double value[METHOD_COUNT];
  double eps[METHOD_COUNT]; // |value - exact|
  double time_ms[METHOD_COUNT];
  double evals[METHOD_COUNT];
  double fit_ms[METHOD_COUNT];
  double u_mc; // standard error of the averaged Monte Carlo estimate
};

// Symmetric relative difference: |I - I_exact| / ((I + I_exact) / 2)
static double rel_diff(double value, double exact) {
  return std::fabs(value - exact) / ((value + exact) / 2.0);
}

// Deterministic entry points. Both variants use the symmetry reduction, so the
// serial and the parallel run compute the same quantity; only the execution
// differs. The parallel branch only exists when the compiler was given
// -fopenmp, otherwise the request silently degrades to the serial code.
static double volume_grid(int n, int m, bool parallel) {
#ifdef _OPENMP
  if (parallel)
    return deterministic::ball_volume_grid_omp(n, m);
#else
  (void)parallel;
#endif
  return deterministic::ball_volume_grid(n, m, true);
}

static double volume_nested(int n, int m, bool parallel) {
#ifdef _OPENMP
  if (parallel)
    return deterministic::ball_volume_omp(n, 1.0, m);
#else
  (void)parallel;
#endif
  return deterministic::ball_volume(n, 1.0, m, true);
}

static double volume_cube(int n, int m, bool parallel) {
#ifdef _OPENMP
  if (parallel)
    return deterministic::ball_volume_cube_omp(n, m);
#else
  (void)parallel;
#endif
  return deterministic::ball_volume_cube(n, m, true);
}

// Least-squares fit of ln(time) = a + b*n over the measured points with n >=
// min_n. Time grows exponentially in n, so ln(time) is close to a line; the
// fitted line is extended to all n and fills the cells that were not computed.
// base is the number of evaluations per added dimension: M/2 after the symmetry
// reduction, M without it.
static void fit_time(std::vector<BallRow> &rows, int base, int min_n) {
  for (int k = GRID; k <= CUBE; ++k) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int cnt = 0;
    for (const BallRow &r : rows) {
      if (r.n < min_n || std::isnan(r.time_ms[k]) || r.time_ms[k] <= 0)
        continue;
      double y = std::log(r.time_ms[k]);
      sx += r.n;
      sy += y;
      sxx += (double)r.n * r.n;
      sxy += r.n * y;
      ++cnt;
    }
    if (cnt < 2)
      continue;

    double b = (cnt * sxy - sx * sy) / (cnt * sxx - sx * sx);
    double a = (sy - b * sx) / cnt;
    std::printf(
        "fit %-7s: time grows x%.1f per dimension (theory: x%d), %d points\n",
        METHOD_NAMES[k], std::exp(b), base, cnt);

    for (BallRow &r : rows) {
      r.fit_ms[k] = std::exp(a + b * r.n);
      if (std::isnan(r.evals[k]))
        r.evals[k] = std::pow((double)base, k == GRID ? r.n : r.n - 1);
    }
  }
}

static void print_ball_tables(const std::vector<BallRow> &rows) {
  std::printf("\n=== Volume and symmetric relative difference ===\n");
  print_separator('-', 104);
  std::printf("  %-3s  %-10s", "n", "exact");
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::printf("  %-10s %-8s", METHOD_NAMES[k], "rel.diff");
  std::printf("\n");
  print_separator('-', 104);
  for (const BallRow &r : rows) {
    std::printf("  %-3d  %-10.5f", r.n, r.exact);
    for (int k = 0; k < METHOD_COUNT; ++k) {
      std::printf("  %-10s %-8s", fmt("%.5f", r.value[k]).c_str(),
                  fmt("%.1e", rel_diff(r.value[k], r.exact)).c_str());
    }
    std::printf("\n");
  }
  print_separator('-', 104);

  std::printf("\n=== Cost: function evaluations and time (ms) ===\n");
  print_separator('-', 104);
  std::printf("  %-3s", "n");
  for (int k = 0; k < METHOD_COUNT; ++k) {
    std::string ev = std::string(METHOD_NAMES[k]) + ".evals";
    std::string ms = std::string(METHOD_NAMES[k]) + ".ms";
    std::printf("  %-11s %-10s", ev.c_str(), ms.c_str());
  }
  std::printf("\n");
  print_separator('-', 104);
  for (const BallRow &r : rows) {
    std::printf("  %-3d", r.n);
    for (int k = 0; k < METHOD_COUNT; ++k) {
      std::string ms = fmt("%.3f", r.time_ms[k]);
      if (std::isnan(r.time_ms[k]) && !std::isnan(r.fit_ms[k]))
        ms = "~" + fmt("%.3g", r.fit_ms[k]);
      std::printf("  %-11s %-10s", fmt("%.1e", r.evals[k]).c_str(), ms.c_str());
    }
    std::printf("\n");
  }
  print_separator('-', 104);
}

// The averaged Monte Carlo estimate with its standard error. u_mc is the
// standard deviation of the k run means divided by sqrt(k); T_mc is the sum of
// all k run times, because that is what the averaging actually costs.
static void print_mc_table(const std::vector<BallRow> &rows) {
  std::printf("\n=== Monte Carlo averaged over k = %d runs ===\n", MC_RUNS);
  print_separator('-', 70);
  std::printf("  %-3s  %-14s %-12s %-12s %-10s\n", "n", "mean", "u_mc", "eps_mc",
              "T_mc, ms");
  print_separator('-', 70);
  for (const BallRow &r : rows) {
    std::printf("  %-3d  %-14s %-12s %-12s %-10s\n", r.n,
                fmt("%.8f", r.value[MONTE_CARLO]).c_str(),
                fmt("%.1e", r.u_mc).c_str(),
                fmt("%.2e", r.eps[MONTE_CARLO]).c_str(),
                fmt("%.1f", r.time_ms[MONTE_CARLO]).c_str());
  }
  print_separator('-', 70);
}

// Cost of one unit of accuracy: T * eps, where eps = |I - I_exact|. Only the
// dimensions where the brute-force grid is evaluated are shown, so all four
// methods are present in every row.
static void print_merit_table(const std::vector<BallRow> &rows) {
  constexpr int MAX_MERIT_DIM = 7;

  std::printf("\n=== Cost x error, T*eps (ms), n = 2..%d ===\n", MAX_MERIT_DIM);
  print_separator('-', 70);
  std::printf("  %-3s", "n");
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::printf("  %-12s", METHOD_NAMES[k]);
  std::printf("\n");
  print_separator('-', 70);
  for (const BallRow &r : rows) {
    if (r.n > MAX_MERIT_DIM)
      continue;
    std::printf("  %-3d", r.n);
    for (int k = 0; k < METHOD_COUNT; ++k)
      std::printf("  %-12s", fmt("%.3g", r.time_ms[k] * r.eps[k]).c_str());
    std::printf("\n");
  }
  print_separator('-', 70);
}

static void write_ball_csv(const std::vector<BallRow> &rows, bool parallel) {
  const char *path = parallel ? "results/ball_results_parallel.csv"
                              : "results/ball_results.csv";
  std::FILE *csv = std::fopen(path, "w");
  if (!csv) {
    std::printf("Cannot open %s — run the binary from the repository root\n",
                path);
    return;
  }

  std::fprintf(csv, "n,exact");
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::fprintf(csv, ",%s", METHOD_NAMES[k]);
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::fprintf(csv, ",eps_%s", METHOD_NAMES[k]);
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::fprintf(csv, ",t_%s", METHOD_NAMES[k]);
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::fprintf(csv, ",fit_%s", METHOD_NAMES[k]);
  std::fprintf(csv, ",k_mc,u_mc\n");

  for (const BallRow &r : rows) {
    std::fprintf(csv, "%d,%.10g", r.n, r.exact);
    for (int k = 0; k < METHOD_COUNT; ++k)
      std::fprintf(csv, ",%s",
                   std::isnan(r.value[k]) ? ""
                                          : fmt("%.10g", r.value[k]).c_str());
    for (int k = 0; k < METHOD_COUNT; ++k)
      std::fprintf(csv, ",%s",
                   std::isnan(r.eps[k]) ? "" : fmt("%.10g", r.eps[k]).c_str());
    for (int k = 0; k < METHOD_COUNT; ++k)
      std::fprintf(
          csv, ",%s",
          std::isnan(r.time_ms[k]) ? "" : fmt("%.6g", r.time_ms[k]).c_str());
    for (int k = 0; k < METHOD_COUNT; ++k)
      std::fprintf(csv, ",%s",
                   std::isnan(r.fit_ms[k]) ? ""
                                           : fmt("%.6g", r.fit_ms[k]).c_str());
    std::fprintf(csv, ",%d,%.10g\n", MC_RUNS, r.u_mc);
  }
  std::fclose(csv);
}

void run_ball_demo(bool parallel) {
  constexpr int M = 20;             // nodes per axis for all classical methods
  constexpr int M_HALF = M / 2;     // nodes per axis after the symmetry step
  constexpr int64_t N = 10'000'000; // Monte Carlo samples per run
  constexpr int MAX_DIM = 20;
  // Symmetry divides the cost of the deterministic methods by 2^n (grid) or
  // 2^(n-1) (nested integrals), so the reachable dimension grows by one.
  constexpr int MAX_GRID_DIM = 9;      // grid costs (M/2)^n evaluations
  constexpr int MAX_INTEGRAL_DIM = 10; // nested integrals cost (M/2)^(n-1)

  const double nan = std::nan("");
  const int threads =
      std::max(1u, std::thread::hardware_concurrency());

  auto run_mc = [&](const mc::IModel &model, unsigned seed) {
    if (parallel)
      return mc::ParallelSimulator(threads).run(model, N, seed);
    return mc::Simulator().run(model, N, seed);
  };

  std::printf("%s, m=%d nodes/axis, N=%lld samples/run, k=%d MC runs\n",
              parallel ? "Parallel mode" : "Single-threaded mode", M,
              (long long)N, MC_RUNS);
#ifdef _OPENMP
  if (parallel)
    std::printf("OpenMP enabled, Monte Carlo on %d threads\n", threads);
#else
  if (parallel)
    std::printf("Warning: built without -fopenmp, the parallel run will use "
                "the serial code\n");
#endif

  std::vector<BallRow> rows;

  for (int n = 2; n <= MAX_DIM; ++n) {
    std::printf("computing n = %d\r", n);
    std::fflush(stdout);

    mc::models::BallVolumeModel model(n);
    BallRow r;
    r.n = n;
    r.exact = model.reference();
    for (int k = 0; k < METHOD_COUNT; ++k)
      r.value[k] = r.eps[k] = r.time_ms[k] = r.evals[k] = r.fit_ms[k] = nan;

    if (n <= MAX_GRID_DIM) {
      r.time_ms[GRID] =
          mc::time_ms([&] { r.value[GRID] = volume_grid(n, M, parallel); });
      r.evals[GRID] = std::pow((double)M_HALF, n);
    }

    if (n <= MAX_INTEGRAL_DIM) {
      r.time_ms[NESTED] = mc::time_ms(
          [&] { r.value[NESTED] = volume_nested(n, M, parallel); });
      r.evals[NESTED] = std::pow((double)M_HALF, n - 1);

      r.time_ms[CUBE] =
          mc::time_ms([&] { r.value[CUBE] = volume_cube(n, M, parallel); });
      r.evals[CUBE] = std::pow((double)M_HALF, n - 1);
    }

    // Average MC_RUNS independent runs. The seeds differ per run so the runs
    // are independent; the reported time is the sum of all of them.
    mc::WelfordAccumulator runs;
    double t_mc = 0.0;
    for (int j = 0; j < MC_RUNS; ++j) {
      mc::Statistics s = run_mc(model, 42 + j);
      runs.add(s.mean);
      t_mc += s.elapsed_ms;
    }
    r.value[MONTE_CARLO] = runs.mean();
    r.time_ms[MONTE_CARLO] = t_mc;
    r.evals[MONTE_CARLO] = (double)N * MC_RUNS;
    r.u_mc = runs.std_dev() / std::sqrt((double)MC_RUNS);

    // Absolute error of every method against the exact volume. Used for the
    // eps(n) and T*eps plots; the deterministic cells that were not computed
    // keep NaN because their value is unknown.
    for (int k = 0; k < METHOD_COUNT; ++k)
      if (!std::isnan(r.value[k]))
        r.eps[k] = std::fabs(r.value[k] - r.exact);

    rows.push_back(r);
  }

  std::printf("                    \r");
  std::printf("m=%d (grid, nested, cube), N=%lld x k (mc)", M, (long long)N);
  fit_time(rows, M_HALF, 5);
  print_ball_tables(rows);
  print_mc_table(rows);
  print_merit_table(rows);
  write_ball_csv(rows, parallel);

  std::printf("\nWrote %s — run `make plot` to rebuild the graphs\n",
              parallel ? "results/ball_results_parallel.csv"
                       : "results/ball_results.csv");
}

} // namespace app
