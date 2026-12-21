# Multithreaded Monte Carlo Simulation Engine

Developed as part of a study of Monte Carlo methods and parallel computing.

A C++17 Monte Carlo simulation engine for creating custom probabilistic models,
running parallel simulations, and collecting statistical and performance
benchmarks.

## Features

* Single-threaded and multithreaded Monte Carlo simulations
* Simple interface for implementing custom probabilistic models
* Statistical analysis of simulation results
* Confidence interval estimation
* Performance benchmarking
* Configurable number of worker threads
* C++17 implementation with no external C++ dependencies
* Comparison of Monte Carlo against deterministic quadratures
* Exact symmetry reduction of the quadratures (`2^n` fewer evaluations)
* Single-run Monte Carlo with the binomial standard error of the hit fraction
* Optional parallel mode for the whole comparison, next to the serial one

## Implemented Examples

### Random Points Method

Estimation of π using the ratio between the area of a unit circle and its
bounding square.

### Coprime Numbers Method

Estimation of π using the probability that two randomly selected integers are
coprime.

### Buffon's Needle Method

Estimation of π using the probability of a randomly dropped needle crossing
parallel lines.

### n-Ball Volume

Estimation of the volume of an n-dimensional ball, `n = 2..20`, by four
independent methods:

| Method | Approach | Cost |
| --- | --- | --- |
| `grid` | Brute force over the cells of the cube `[-1, 1]^n` | `(M/2)^n` |
| `nested` | Nested midpoint integrals over ball slices | `(M/2)^(n-1)` |
| `cube` | Nested integrals with fixed limits, boundary handled in the integrand | `(M/2)^(n-1)` |
| `mc` | Monte Carlo over the cube `[-1, 1]^n` | `N` samples |

The exact value is computed as `π^(n/2) / Γ(n/2 + 1)`. Because the
deterministic methods grow exponentially in `n`, only the affordable dimensions
are evaluated directly (`(M/2)^n` up to `n = 9`, `(M/2)^(n-1)` up to `n = 10`);
the cost for larger `n` is extrapolated by a least-squares fit of
`ln(time) = a + b·n` and printed with a `~` prefix.

Sample counts: `M = 20` nodes per axis and a single Monte Carlo run of
`N = 500,000,000` samples for each dimension.

### Symmetry reduction

All three deterministic methods use the symmetry of the ball. The volume does
not change under `x_i -> -x_i`, and with an even `m` no cell centre falls on
`x = 0`, so the cell centres form mirror pairs of equal contribution. Only one
cell of every pair is evaluated and the sum is doubled — `2^n` times for the
grid, `2^(n-1)` for the nested integrals. This is an exact identity, not an
approximation: the volumes are bit-for-bit identical to a run without the
reduction. It divides the work by `2^n`, which moves the frontier from `n = 7`
and `n = 8` to `n = 9` and `n = 10`. The reduction requires an even `m`.

### Monte Carlo error estimate

Each dimension is evaluated with one Monte Carlo run of `N = 5·10^8` samples
(seed `42`). The hit fraction `p_hat = N' / N` estimates the cube fraction
`p = V_n / 2^n`; its binomial standard error is
`σ_p = √(p_hat·(1 − p_hat)/N)`. The empirical absolute volume error is
`ε_mc = |I_mc − I_exact|`, and the corresponding error of the fraction is
`|p_hat − p| = ε_mc / 2^n`. Thus `σ_p` does not contain the `2^n` factor; the
formulas are given next to the plot below.

The empirical error is one random realization, so it can be either below or
above the theoretical standard error. At `n = 20` the probability of hitting the
ball is about `2.5e-8`, so `N·p ≈ 12.3` hits are expected even in a single run.
The run used here produced `12` hits, which keeps the estimate meaningful. That
is a genuine property of the method, not a bug.

## Results

![Volume estimates and relative error](results/ball_plot.png)

*Left:* the four estimates against the exact volume. *Right:* symmetric
relative difference, `|I - I_exact| / ((I + I_exact) / 2)`.

![Execution time](results/ball_time.png)

Execution time per method against the number of dimensions. Solid lines are
measured, dashed lines are the exponential fit. Monte Carlo grows slowly and
linearly while the deterministic methods cost ten times more with every extra
dimension after the symmetry reduction.

![Absolute error](results/ball_eps.png)

Absolute error `eps(n) = |I - I_exact|`. The deterministic methods have no value
above their dimension limit, so their curves stop at `n = 9` and `n = 10`.
Monte Carlo stays within `5.2·10⁻⁵..1.2·10⁻²` over the whole range `n = 2..20` at
`N = 5·10^8`; at `n = 20` the single run finds 12 hits and gives `eps = 6.4·10⁻⁴`.
There are no error bars: the run is a single realization, and the theoretical
error estimated from the hit count is shown separately below.

![Monte Carlo hit-fraction error: empirical vs binomial standard error](results/ball_mc_error.png)

```text
p_hat = N' / N
ε_p = |p_hat − p| = |I_mc − I_exact| / 2^n
σ_p = √(p_hat · (1 − p_hat) / N)
```

Empirical error of the estimated cube fraction `p = V_n / 2^n` versus its
binomial standard error for the same single run. Neither quantity contains
the `2^n` factor. The empirical curve jumps because it is one random
realization, while the hit-count estimate is smooth and tracks its order of
magnitude.

![Cost of accuracy](results/ball_merit.png)

Cost of one unit of accuracy, `T * eps`, for `n = 2..7`, the dimensions where
all four methods produce a value. The brute-force grid is the most expensive of
the deterministic methods and its cost grows fastest; the two nested quadratures
are two to three orders of magnitude cheaper. For the single Monte Carlo run at
`N = 5·10^8`, `T * eps` grows from `1.275 ms` at `n = 2` to `28.57 ms` at `n = 7`.
The deterministic methods are cheaper per unit accuracy in this range, but their
time grows by a factor of about 10 per dimension: after `n = 10` they quickly
become impractical while Monte Carlo time grows only linearly (`15.8 s` at
`n = 2` to `87.2 s` at `n = 20`). At `n = 11` the nested quadratures are still
comparable with Monte Carlo by time, but by `n = 12` Monte Carlo is faster by
`4.2-6.8x`.

![Parallel speedup](results/ball_speedup.png)

Serial time divided by parallel time for the same method and the same work.
The parallel mode is optional (menu item `3`) and writes
`results/ball_results_parallel.csv`; it uses OpenMP for the quadratures and the
threaded simulator for Monte Carlo on all hardware threads. On 12 hardware
threads the total run drops from 957 s to 174 s (`×5.5`). For `n <= 5` a single
quadrature call takes less than a millisecond, so the start-up of the thread team
dominates and its parallel/serial ratio can fall under 1. The parallel run
produces the same deterministic values up to rounding (the largest difference is
`1e-12` in `eps_cube` at `n = 7`), the `fit_*` columns are refitted from the
parallel times, and the Monte Carlo column differs because the per-thread seeds
are different.

The raw numbers live in `results/ball_results.csv` (`eps_*` holds `|I - I_exact|`
for every method, `hits_mc` the number of samples inside the ball and `se_mc`
the binomial standard error of the hit fraction `N'/N`, without the `2^n`
factor); all six plots are produced from the two CSVs by `make plot`.

## Project Structure

```text
.
├── apps/
│   ├── main.cpp                  # menu and dispatch
│   ├── pi_benchmark.{hpp,cpp}    # single- and multi-threaded π benchmarks
│   ├── ball_benchmark.{hpp,cpp}  # n-ball experiment, single-run MC, CSV, fit
│   └── console.hpp               # table separators
│
├── engine/
│   ├── model.hpp                 # IModel interface
│   ├── simulator.{hpp,cpp}       # mc::Simulator
│   ├── parallel_simulator.{hpp,cpp}
│   ├── statistics.hpp            # Welford accumulator, merging, 95% CI
│   └── benchmark.hpp             # timing helpers
│
├── models/
│   ├── random_points_pi_model.hpp
│   ├── coprime_pi_model.hpp
│   ├── buffon_needle_pi_model.hpp
│   └── ball_volume_model.hpp
│
├── deterministic/
│   └── ball_integration.hpp      # quadratures, symmetry, OpenMP variants
│
├── scripts/
│   ├── hyperball_volume_comparison.py
│   └── requirements.txt
│
├── results/
│   ├── ball_results.csv
│   ├── ball_results_parallel.csv
│   ├── ball_plot.png
│   ├── ball_time.png
│   ├── ball_eps.png
│   ├── ball_mc_error.png
│   ├── ball_merit.png
│   └── ball_speedup.png
│
├── Makefile
├── README.md
└── LICENSE
```

## Requirements

* A C++17 compatible compiler
* GNU Make
* Python 3 with `matplotlib` and `numpy` — only for `make plot`

The `Makefile` compiles with `-fopenmp`. The flag is optional: without it the
code still builds without warnings, and the parallel menu item falls back to the
serial implementation (it prints a warning when it does).

## Building

```bash
make
```

The binary is written to `build/montecarlo`.

## Running

```bash
./build/montecarlo
# or
make run
```

The program asks which experiment to run:

```text
Select what to run:
  1 - estimate pi (single and multithreaded benchmarks)
  2 - hyperball volume, single-threaded (main mode)
  3 - hyperball volume, parallel (optional, separate results)
>
```

Option `1` runs every π model at `N = 1M, 10M, 100M` single-threaded and at
`N = 100M` for `1, 2, 4, 8, 16` threads plus the detected hardware concurrency.
It takes minutes.

Option `2` is the main mode: it runs the n-ball experiment for `n = 2..20`
single-threaded, prints the tables and writes `results/ball_results.csv`. With
`N = 5·10^8` Monte Carlo samples it takes about 16 minutes.

Option `3` is the same experiment in parallel — OpenMP for the quadratures, the
threaded simulator for Monte Carlo — and writes
`results/ball_results_parallel.csv`. It takes about three minutes on 12
hardware threads and is meant as an additional measurement, not as a replacement
for option `2`.

All options expect to be started from the repository root: the CSV path is
relative. Non-interactively:

```bash
echo 2 | ./build/montecarlo
```

## Plotting

Create a virtual environment and install the dependencies once:

```bash
python3 -m venv .venv
.venv/bin/pip install -r scripts/requirements.txt
```

Then rebuild the plots from the current CSV:

```bash
make plot
```

This rewrites `results/ball_plot.png`, `ball_time.png`, `ball_eps.png`,
`ball_mc_error.png`, `ball_merit.png` and — when
`results/ball_results_parallel.csv` exists — `ball_speedup.png`. The script
resolves its paths relative to its own location, so it can be started from any
directory.

## Cleaning

```bash
make clean
```

Removes `build/`. The generated `results/` files are kept.

## Creating Custom Models

To create a new Monte Carlo model, inherit from `mc::IModel` and implement the
required methods:

```cpp
class MyModel : public mc::IModel {
public:
    double sample(std::mt19937& rng) const override {
        // Perform one experiment
        return 0.0;
    }

    double estimate(double mean) const override {
        return mean;
    }

    double reference() const override {
        return 0.0;
    }

    const char* name() const override {
        return "My Model";
    }
};
```

`sample()` is called concurrently from multiple threads on a single shared
`const IModel&`, so it must be thread-safe.

Then pass an instance of the model to either `mc::Simulator` or
`mc::ParallelSimulator` to execute the simulation.

## Benchmark Output

The engine reports:

* Estimated value
* Absolute error
* Execution time
* Confidence interval
* Parallel speedup

allowing comparison between different Monte Carlo methods and execution
configurations.

## License

This project is licensed under the GNU General Public License v3.0 (GPL-3.0).
