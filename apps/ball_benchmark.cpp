#include "ball_benchmark.hpp"

#include "console.hpp"

#include "../deterministic/ball_integration.hpp"
#include "../engine/benchmark.hpp"
#include "../engine/simulator.hpp"
#include "../models/ball_volume_model.hpp"

#include <cmath>
#include <cstdio>
#include <string>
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

struct BallRow {
  int n;
  double exact;
  double value[METHOD_COUNT];
  double eps[METHOD_COUNT]; // |value - exact|
  double time_ms[METHOD_COUNT];
  double evals[METHOD_COUNT];
  double fit_ms[METHOD_COUNT];
};

// Symmetric relative difference: |I - I_exact| / ((I + I_exact) / 2)
static double rel_diff(double value, double exact) {
  return std::fabs(value - exact) / ((value + exact) / 2.0);
}

// Least-squares fit of ln(time) = a + b*n over the measured points with n >=
// min_n. Time of M^n evaluations grows exponentially in n, so ln(time) is close
// to a line; the fitted line is extended to all n and fills the cells that were
// not computed.
static void fit_time(std::vector<BallRow> &rows, int M, int min_n) {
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
        METHOD_NAMES[k], std::exp(b), M, cnt);

    for (BallRow &r : rows) {
      r.fit_ms[k] = std::exp(a + b * r.n);
      if (std::isnan(r.evals[k]))
        r.evals[k] = std::pow((double)M, k == GRID ? r.n : r.n - 1);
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

// Cost of one unit of accuracy: T * eps, where eps = |I - I_exact|. Only the
// dimensions where the brute-force grid is evaluated are shown, so all four
// methods are present in every row.
static void print_merit_table(const std::vector<BallRow> &rows) {
  constexpr int MAX_MERIT_DIM = 7; // == MAX_GRID_DIM of the experiment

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

static void write_ball_csv(const std::vector<BallRow> &rows) {
  std::FILE *csv = std::fopen("results/ball_results.csv", "w");
  if (!csv) {
    std::printf("Cannot open results/ball_results.csv — "
                "run the binary from the repository root\n");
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
  std::fprintf(csv, "\n");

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
    std::fprintf(csv, "\n");
  }
  std::fclose(csv);
}

void run_ball_demo() {
  constexpr int M = 20;             // nodes per axis for all classical methods
  constexpr int64_t N = 10'000'000; // Monte Carlo samples
  constexpr int MAX_DIM = 20;
  constexpr int MAX_GRID_DIM = 7; // grid costs M^n evaluations
  constexpr int MAX_INTEGRAL_DIM =
      8; // nested integrals cost M^(n-1) evaluations

  const double nan = std::nan("");
  mc::Simulator sim;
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
      r.time_ms[GRID] = mc::time_ms(
          [&] { r.value[GRID] = deterministic::ball_volume_grid(n, M); });
      r.evals[GRID] = std::pow((double)M, n);
    }

    if (n <= MAX_INTEGRAL_DIM) {
      r.time_ms[NESTED] = mc::time_ms(
          [&] { r.value[NESTED] = deterministic::ball_volume(n, 1.0, M); });
      r.evals[NESTED] = std::pow((double)M, n - 1);

      r.time_ms[CUBE] = mc::time_ms(
          [&] { r.value[CUBE] = deterministic::ball_volume_cube(n, M); });
      r.evals[CUBE] = std::pow((double)M, n - 1);
    }

    mc::Statistics s = sim.run(model, N);
    r.value[MONTE_CARLO] = s.mean;
    r.time_ms[MONTE_CARLO] = s.elapsed_ms;
    r.evals[MONTE_CARLO] = (double)N;

    // Absolute error of every method against the exact volume. Used for the
    // eps(n) and T*eps plots; the deterministic cells that were not computed
    // keep NaN because their value is unknown.
    for (int k = 0; k < METHOD_COUNT; ++k)
      if (!std::isnan(r.value[k]))
        r.eps[k] = std::fabs(r.value[k] - r.exact);

    rows.push_back(r);
  }

  std::printf("                    \r");
  std::printf("m=%d (grid, nested, cube), N=%lld (mc)", M, (long long)N);
  fit_time(rows, M, 5);
  print_ball_tables(rows);
  print_merit_table(rows);
  write_ball_csv(rows);

  std::printf("\nWrote results/ball_results.csv — run `make plot` to rebuild "
              "the graphs\n");
}

} // namespace app
