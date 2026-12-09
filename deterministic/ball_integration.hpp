#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace deterministic {

// Volume of the n-ball of radius r as n nested midpoint integrals.
// The slice of the ball at coordinate x is an (n-1)-ball of radius
// sqrt(r^2 - x^2), so the volume is the integral of slice volumes over [-r, r].
inline double ball_volume(int n, double r, int m) {
  if (n == 1)
    return 2.0 * r;

  double h = 2.0 * r / m;
  double sum = 0.0;
  for (int i = 0; i < m; ++i) {
    double x = -r + (i + 0.5) * h;
    sum += ball_volume(n - 1, std::sqrt(std::max(0.0, r * r - x * x)), m);
  }
  return sum * h;
}

// Brute force: split [-1, 1]^n into m^n equal cells and count the cells whose
// center lies inside the unit ball. The volume is hits * cell volume.
// idx[] works like an odometer: the last index runs fastest and carries over
// into the previous one when it reaches m.
inline double ball_volume_grid(int n, int m) {
  double h = 2.0 / m;
  std::vector<double> sq(m);
  for (int i = 0; i < m; ++i) {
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
    while (d >= 0 && ++idx[d] == m) {
      idx[d] = 0;
      --d;
    }
    done = (d < 0);
  }
  return hits * std::pow(h, n);
}

// The ball is the region under the graph z = sqrt(1 - |x|^2) (and above its
// mirror image) over the first n-1 coordinates. This integrates the height
// 2 * sqrt(...) over the cube [-1, 1]^(n-1) with n-1 nested loops written as
// recursion. Unlike ball_volume, the limits of every loop stay fixed and the
// cut-off at the ball boundary happens inside the integrand.
inline double ball_volume_cube_rec(int dims_left, double rest, int m,
                                   double h) {
  if (dims_left == 0)
    return 2.0 * std::sqrt(std::max(0.0, 1.0 - rest));

  double sum = 0.0;
  for (int i = 0; i < m; ++i) {
    double x = -1.0 + (i + 0.5) * h;
    sum += ball_volume_cube_rec(dims_left - 1, rest + x * x, m, h);
  }
  return sum * h;
}

inline double ball_volume_cube(int n, int m) {
  return ball_volume_cube_rec(n - 1, 0.0, m, 2.0 / m);
}

} // namespace deterministic
