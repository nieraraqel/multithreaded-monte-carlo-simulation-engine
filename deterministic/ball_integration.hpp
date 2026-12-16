#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace deterministic {

// All routines below take sym: the ball is symmetric under x_i -> -x_i, and
// with an even m no cell centre falls on x = 0, so the centres form mirror
// pairs of equal contribution. With sym = true only one cell of every pair is
// evaluated and the sum is doubled, which halves the work at every recursion
// level: 2^(n-1) for the nested integrals and 2^n for the grid. The result is
// exactly the same as with sym = false; it is not an approximation.
//
// The *_omp variants parallelize only the outermost level and recurse
// sequentially inside, otherwise every recursive call would open a new thread
// team. They always use the symmetry reduction.

// Volume of the n-ball of radius r as n nested midpoint integrals.
// The slice of the ball at coordinate x is an (n-1)-ball of radius
// sqrt(r^2 - x^2), so the volume is the integral of slice volumes over [-r, r].
inline double ball_volume(int n, double r, int m, bool sym = false) {
  if (n == 1)
    return 2.0 * r;

  double h = 2.0 * r / m;
  int count = sym ? m / 2 : m;
  double sum = 0.0;
  for (int i = 0; i < count; ++i) {
    double x = -r + (i + 0.5) * h;
    sum += ball_volume(n - 1, std::sqrt(std::max(0.0, r * r - x * x)), m, sym);
  }
  return (sym ? 2.0 : 1.0) * sum * h;
}

// Brute force: split [-1, 1]^n into m^n equal cells and count the cells whose
// center lies inside the unit ball. The volume is hits * cell volume.
// idx[] works like an odometer: the last index runs fastest and carries over
// into the previous one when it reaches m.
inline double ball_volume_grid(int n, int m, bool sym = false) {
  double h = 2.0 / m;
  int limit = sym ? m / 2 : m;

  std::vector<double> sq(limit);
  for (int i = 0; i < limit; ++i) {
    double x = -1.0 + (i + 0.5) * h;
    sq[i] = x * x;
  }

  std::vector<int> idx(n, 0);
  std::int64_t hits = 0;
  bool done = false;
  while (!done) {
    double s = 0.0;
    for (int d = 0; d < n; ++d)
      s += sq[idx[d]];
    if (s <= 1.0)
      ++hits;

    int d = n - 1;
    while (d >= 0 && ++idx[d] == limit) {
      idx[d] = 0;
      --d;
    }
    done = (d < 0);
  }
  std::int64_t total = sym ? (hits << n) : hits;
  return static_cast<double>(total) * std::pow(h, n);
}

// The ball is the region under the graph z = sqrt(1 - |x|^2) (and above its
// mirror image) over the first n-1 coordinates. This integrates the height
// 2 * sqrt(...) over the cube [-1, 1]^(n-1) with n-1 nested loops written as
// recursion. Unlike ball_volume, the limits of every loop stay fixed and the
// cut-off at the ball boundary happens inside the integrand.
inline double ball_volume_cube_rec(int dims_left, double rest, int m, double h,
                                   bool sym) {
  if (dims_left == 0)
    return 2.0 * std::sqrt(std::max(0.0, 1.0 - rest));

  int count = sym ? m / 2 : m;
  double sum = 0.0;
  for (int i = 0; i < count; ++i) {
    double x = -1.0 + (i + 0.5) * h;
    sum += ball_volume_cube_rec(dims_left - 1, rest + x * x, m, h, sym);
  }
  return (sym ? 2.0 : 1.0) * sum * h;
}

inline double ball_volume_cube(int n, int m, bool sym = false) {
  return ball_volume_cube_rec(n - 1, 0.0, m, 2.0 / m, sym);
}

#ifdef _OPENMP

inline double ball_volume_omp(int n, double r, int m) {
  if (n == 1)
    return 2.0 * r;

  double h = 2.0 * r / m;
  double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
  for (int i = 0; i < m / 2; ++i) {
    double x = -r + (i + 0.5) * h;
    sum += ball_volume(n - 1, std::sqrt(std::max(0.0, r * r - x * x)), m, true);
  }
  return 2.0 * sum * h;
}

inline double ball_volume_cube_omp(int n, int m) {
  if (n == 1)
    return 2.0;

  const int dims = n - 1;
  const double h = 2.0 / m;
  double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
  for (int i = 0; i < m / 2; ++i) {
    double x = -1.0 + (i + 0.5) * h;
    sum += ball_volume_cube_rec(dims - 1, x * x, m, h, true);
  }
  return 2.0 * sum * h;
}

inline double ball_volume_grid_omp(int n, int m) {
  const int limit = m / 2;
  const double h = 2.0 / m;

  std::vector<double> sq(limit);
  for (int i = 0; i < limit; ++i) {
    double x = -1.0 + (i + 0.5) * h;
    sq[i] = x * x;
  }

  std::int64_t hits = 0;
#pragma omp parallel for reduction(+ : hits) schedule(static)
  for (int i0 = 0; i0 < limit; ++i0) {
    const double sq0 = sq[i0];
    std::vector<int> idx(n - 1, 0);
    bool done = false;
    while (!done) {
      double s = sq0;
      for (int d = 0; d < n - 1; ++d)
        s += sq[idx[d]];
      if (s <= 1.0)
        ++hits;

      int d = n - 2;
      while (d >= 0 && ++idx[d] == limit) {
        idx[d] = 0;
        --d;
      }
      done = (d < 0);
    }
  }
  return static_cast<double>(hits << n) * std::pow(h, n);
}

#endif // _OPENMP

} // namespace deterministic
