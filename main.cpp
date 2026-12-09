#include "deterministic/ball_integration.hpp"
#include "engine/benchmark.hpp"
#include "engine/parallel_simulator.hpp"
#include "engine/simulator.hpp"
#include "models/ball_volume_model.hpp"
#include "models/buffon_needle_pi_model.hpp"
#include "models/coprime_pi_model.hpp"
#include "models/random_points_pi_model.hpp"
#include <cstdlib>
#include <string>

#include <cmath>
#include <cstdio>
#include <thread>
#include <vector>

static void print_separator(char c = '-', int width = 90) {
  for (int i = 0; i < width; ++i) {
    std::putchar(c);
  }
  std::putchar('\n');
}

// --- single thread -----------------------------------------------------------

static void benchmark_single(const mc::IModel &model) {
  mc::Simulator sim;

  std::printf("\n=== Single-Thread Benchmark (%s) ===\n", model.name());

  print_separator();
  std::printf("  %-14s  %-12s  %-12s  %-10s  %s\n", "N (samples)", "π estimate",
              " error", " time (ms)", " 95% CI");
  print_separator();

  for (int64_t n : {1'000'000LL, 10'000'000LL, 100'000'000LL}) {

    mc::Statistics s = sim.run(model, n);

    double pi_est = model.estimate(s.mean);
    double error = std::abs(pi_est - model.reference());

    std::printf("  %-14lld  %-12.7f  %-12.7f  %-10.1f  [%.7f, %.7f]\n",
                (long long)n, pi_est, error, s.elapsed_ms, s.ci_low, s.ci_high);
  }

  print_separator();
}

// --- multithread -------------------------------------------------------------

static void benchmark_parallel(const mc::IModel &model) {

  constexpr int64_t N = 100'000'000LL;

  mc::Simulator single_sim;
  mc::Statistics base = single_sim.run(model, N);

  double base_time = base.elapsed_ms;

  std::vector<int> thread_counts = {1, 2, 4, 8, 16};

  int hw = static_cast<int>(std::thread::hardware_concurrency());

  if (hw > 1 && hw != 16)
    thread_counts.push_back(hw);

  std::printf("\n=== Parallel Benchmark (N=100M, %s) ===\n", model.name());

  print_separator();

  std::printf("  %-9s  %-12s  %-12s  %-10s  %-9s  %s\n", "Threads",
              "π estimate", " error", " time (ms)", " speedup", "95% CI");

  print_separator();

  for (int t : thread_counts) {

    mc::ParallelSimulator psim(t);
    mc::Statistics s = psim.run(model, N);

    double pi_est = model.estimate(s.mean);

    double error = std::abs(pi_est - model.reference());

    double speedup = base_time / s.elapsed_ms;

    std::printf("  %-9d  %-12.7f  %-12.7f  %-10.1f  %-9.2fx  [%.7f, %.7f]\n", t,
                pi_est, error, s.elapsed_ms, speedup, s.ci_low, s.ci_high);
  }

  print_separator();

  std::printf("  Hardware concurrency: %d threads\n", hw);
}

static void run_pi_demo() {

  mc::models::RandomPointsPiModel random_points;
  mc::models::CoprimePiModel coprime;
  mc::models::BuffonNeedlePiModel buffon;

  std::printf("\nMonte-Carlo Engine — π estimation demo\n");

  std::printf("Reference value: π = %.10f\n", M_PI);

  benchmark_single(random_points);
  benchmark_parallel(random_points);

  benchmark_single(coprime);
  benchmark_parallel(coprime);

  benchmark_single(buffon);
  benchmark_parallel(buffon);
}

// --- hyperball volume --------------------------------------------------------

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

static void write_ball_csv(const std::vector<BallRow> &rows) {
  std::FILE *csv = std::fopen("ball_results.csv", "w");
  if (!csv)
    return;

  std::fprintf(csv, "n,exact");
  for (int k = 0; k < METHOD_COUNT; ++k)
    std::fprintf(csv, ",%s", METHOD_NAMES[k]);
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

static void run_ball_demo() {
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
      r.value[k] = r.time_ms[k] = r.evals[k] = r.fit_ms[k] = nan;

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

    rows.push_back(r);
  }

  std::printf("                    \r");
  std::printf("m=%d (grid, nested, cube), N=%lld (mc)", M, (long long)N);
  fit_time(rows, M, 5);
  print_ball_tables(rows);
  write_ball_csv(rows);

  int rc = std::system(".venv/bin/python hyperball_volume_comparison.py");
  if (rc != 0)
    std::printf("Plot script failed (exit code %d)\n", rc);
}

int main() {
  std::printf("Select what to run:\n");
  std::printf("  1 - estimate pi (single and multithreaded benchmarks)\n");
  std::printf("  2 - hyperball volume (nested integrals vs Monte Carlo)\n");
  std::printf("> ");

  int choice = 0;
  if (std::scanf("%d", &choice) != 1)
    return 1;

  if (choice == 1) {
    run_pi_demo();
  } else if (choice == 2) {
    run_ball_demo();
  } else {
    std::printf("Unknown option\n");
    return 1;
  }
  return 0;
}
