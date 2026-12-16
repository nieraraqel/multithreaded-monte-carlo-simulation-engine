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
* Monte Carlo averaged over a fixed number of runs, with an uncertainty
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
| `mc` | Monte Carlo over the cube `[-1, 1]^n` | `k * N` samples |

The exact value is computed as `π^(n/2) / Γ(n/2 + 1)`. Because the
deterministic methods grow exponentially in `n`, only the affordable dimensions
are evaluated directly (`(M/2)^n` up to `n = 9`, `(M/2)^(n-1)` up to `n = 10`);
the cost for larger `n` is extrapolated by a least-squares fit of
`ln(time) = a + b·n` and printed with a `~` prefix.

Sample counts: `M = 20` nodes per axis, `k = 10` Monte Carlo runs of `N = 10M`
samples each.

### Symmetry reduction

All three deterministic methods use the symmetry of the ball. The volume does
not change under `x_i -> -x_i`, and with an even `m` no cell centre falls on
`x = 0`, so the cell centres form mirror pairs of equal contribution. Only one
cell of every pair is evaluated and the sum is doubled — `2^n` times for the
grid, `2^(n-1)` for the nested integrals. This is an exact identity, not an
approximation: the volumes are bit-for-bit identical to a run without the
reduction. It divides the work by `2^n`, which moves the frontier from `n = 7`
and `n = 8` to `n = 9` and `n = 10`. The reduction requires an even `m`.

### Monte Carlo averaging

Monte Carlo is averaged over a fixed number of `k = 10` independent runs (seeds
`42..51`). A single run is one random realization, so its `eps` is noise and the
`T·eps` curve jumps by a factor of three between neighbouring dimensions;
averaging turns it into a smooth quantity and, more importantly, gives it an
uncertainty `u_mc` — the standard error of the mean of the `k` run means. The
reported Monte Carlo time is the sum of all `k` run times, because that is what
the averaging actually costs.

The Monte Carlo estimate still degenerates for large `n`: at `n = 20` the
probability of hitting the ball is about `2.5e-8`, so even 10 runs of 10M samples
usually contain no hits at all and the estimate is `0`. That is a genuine
property of the method, not a bug.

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
Monte Carlo keeps working, but above `n = 13` its uncertainty (the error bar) is
as large as the value itself: the points that dip below `1e-4` are lucky runs,
not accuracy, and at `n = 20` even 10 runs of 10M samples find no point inside
the ball.

![Cost of accuracy](results/ball_merit.png)

Cost of one unit of accuracy, `T * eps`, for `n = 2..7` — the dimensions where
all four methods produce a value. The brute-force grid is the most expensive of
the deterministic methods and its cost grows fastest; the two nested quadratures
are two to three orders of magnitude cheaper. Monte Carlo is flat at about
`4.5 ms` — `eps ∝ 1/sqrt(kN)` while `T ∝ kN`, so the product does not depend on
the sample count — but with `k = 10` averaged runs it is the most expensive of
the four over the whole range. Averaging is what costs it the advantage: a
single run is ten times faster, yet its `eps` is then a random number and the
curve is not comparable from point to point.

![Parallel speedup](results/ball_speedup.png)

Serial time divided by parallel time for the same method and the same work.
The parallel mode is optional (menu item `3`) and writes
`results/ball_results_parallel.csv`; it uses OpenMP for the quadratures and the
threaded simulator for Monte Carlo on all hardware threads. On 12 hardware
threads the total run drops from 198 s to 33 s (`×5.9`). Below `n = 4` a single
call takes microseconds, so the start-up of the thread team dominates and the
ratio falls under 1. The parallel run produces the same deterministic values bit
for bit; only the Monte Carlo column differs, because the per-thread seeds are
different.

The raw numbers live in `results/ball_results.csv` (`eps_*` holds `|I - I_exact|`
for every method, `u_mc` the standard error of the averaged Monte Carlo
estimate); all five plots are produced from the two CSVs by `make plot`.

## Project Structure

```text
.
├── apps/
│   ├── main.cpp                  # menu and dispatch
│   ├── pi_benchmark.{hpp,cpp}    # single- and multi-threaded π benchmarks
│   ├── ball_benchmark.{hpp,cpp}  # n-ball experiment, MC averaging, CSV, fit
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
`k = 10` Monte Carlo runs it takes about three minutes.

Option `3` is the same experiment in parallel — OpenMP for the quadratures, the
threaded simulator for Monte Carlo — and writes
`results/ball_results_parallel.csv`. It takes about half a minute on 12 hardware
threads and is meant as an additional measurement, not as a replacement for
option `2`.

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
`ball_merit.png` and — when `results/ball_results_parallel.csv` exists —
`ball_speedup.png`. The script resolves its paths relative to its own location,
so it can be started from any directory.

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
