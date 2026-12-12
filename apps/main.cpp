#include "ball_benchmark.hpp"
#include "pi_benchmark.hpp"

#include <cstdio>

int main() {
  std::printf("Select what to run:\n");
  std::printf("  1 - estimate pi (single and multithreaded benchmarks)\n");
  std::printf("  2 - hyperball volume (nested integrals vs Monte Carlo)\n");
  std::printf("> ");

  int choice = 0;
  if (std::scanf("%d", &choice) != 1)
    return 1;

  if (choice == 1) {
    app::run_pi_demo();
  } else if (choice == 2) {
    app::run_ball_demo();
  } else {
    std::printf("Unknown option\n");
    return 1;
  }
  return 0;
}
