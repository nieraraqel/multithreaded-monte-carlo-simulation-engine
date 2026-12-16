CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -fopenmp

TARGET = build/montecarlo

SRC = apps/main.cpp \
      apps/pi_benchmark.cpp \
      apps/ball_benchmark.cpp \
      engine/simulator.cpp \
      engine/parallel_simulator.cpp

HEADERS = $(wildcard apps/*.hpp engine/*.hpp models/*.hpp deterministic/*.hpp)

.PHONY: all run plot clean

all: $(TARGET)

$(TARGET): $(SRC) $(HEADERS)
	@mkdir -p $(dir $(TARGET))
	$(CXX) $(CXXFLAGS) $(SRC) -o $(TARGET)

run: $(TARGET)
	./$(TARGET)

plot:
	.venv/bin/python scripts/hyperball_volume_comparison.py

clean:
	rm -rf build
