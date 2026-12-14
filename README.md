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
| `grid` | Brute force over `M^n` cells of the cube `[-1, 1]^n` | `M^n` |
| `nested` | Nested midpoint integrals over ball slices | `M^(n-1)` |
| `cube` | Nested integrals with fixed limits, boundary handled in the integrand | `M^(n-1)` |
| `mc` | Monte Carlo over the cube `[-1, 1]^n` | `N` samples |

The exact value is computed as `π^(n/2) / Γ(n/2 + 1)`. Because the
deterministic methods grow exponentially in `n`, only the affordable dimensions
are evaluated directly (`M^n` up to `n = 7`, `M^(n-1)` up to `n = 8`); the cost
for larger `n` is extrapolated by a least-squares fit of `ln(time) = a + b·n`
and printed with a `~` prefix.

Sample counts: `M = 20` nodes per axis, `N = 10M` Monte Carlo samples.

The Monte Carlo estimate degenerates for large `n`: at `n = 20` the probability
of hitting the ball is about `2.5e-8`, so 10M samples usually contain no hits
at all and the estimate is `0`. That is a genuine property of the method, not a
bug.

## Results

![Volume estimates and relative error](results/ball_plot.png)

*Left:* the four estimates against the exact volume. *Right:* symmetric
relative difference, `|I - I_exact| / ((I + I_exact) / 2)`.

![Execution time](results/ball_time.png)

Execution time per method against the number of dimensions. Solid lines are
measured, dashed lines are the exponential fit. Monte Carlo stays flat while the
deterministic methods cost `M` times more with every extra dimension.

![Absolute error](results/ball_eps.png)

Absolute error `eps(n) = |I - I_exact|`. The deterministic methods have no value
above their dimension limit, so their curves stop at `n = 7` and `n = 8`.
Monte Carlo keeps working but its error grows as the ball occupies a smaller
share of the cube.

![Cost of accuracy](results/ball_merit.png)

Cost of one unit of accuracy, `T * eps`, for `n = 2..7` — the dimensions where
all four methods produce a value. The brute-force grid is the most expensive per
unit of accuracy and its cost grows fastest, while Monte Carlo stays roughly
flat and becomes the cheapest method from `n = 6` on. The product is noisy for
Monte Carlo because `eps` is a single random realization rather than a smooth
discretization error.

The raw numbers live in `results/ball_results.csv` (`eps_*` holds `|I - I_exact|`
for every method); all four plots are produced from it by `make plot`.

## Project Structure

```text
.
├── apps/
│   ├── main.cpp                  # menu and dispatch
│   ├── pi_benchmark.{hpp,cpp}    # single- and multi-threaded π benchmarks
│   ├── ball_benchmark.{hpp,cpp}  # n-ball experiment, CSV output, time fit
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
│   └── ball_integration.hpp      # grid, nested and fixed-limit quadratures
│
├── scripts/
│   ├── hyperball_volume_comparison.py
│   └── requirements.txt
│
├── results/
│   ├── ball_results.csv
│   ├── ball_plot.png
│   ├── ball_time.png
│   ├── ball_eps.png
│   └── ball_merit.png
│
├── Makefile
├── README.md
└── LICENSE
```

## Requirements

* A C++17 compatible compiler
* GNU Make
* Python 3 with `matplotlib` and `numpy` — only for `make plot`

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
  2 - hyperball volume (nested integrals vs Monte Carlo)
>
```

Option `1` runs every π model at `N = 1M, 10M, 100M` single-threaded and at
`N = 100M` for `1, 2, 4, 8, 16` threads plus the detected hardware concurrency.
It takes minutes.

Option `2` runs the n-ball experiment for `n = 2..20`, prints the tables and
writes `results/ball_results.csv`. It takes under a minute.

Both options expect to be started from the repository root: the CSV path is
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

This rewrites `results/ball_plot.png` and `results/ball_time.png`. The script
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
