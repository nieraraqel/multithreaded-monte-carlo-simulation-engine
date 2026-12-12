#pragma once
#include <cstdio>

namespace app {

inline void print_separator(char c = '-', int width = 90) {
  for (int i = 0; i < width; ++i)
    std::putchar(c);
  std::putchar('\n');
}

} // namespace app
