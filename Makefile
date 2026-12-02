CXX = clang++
CXXFLAGS ?= -O2 -std=c++20
PYTHON ?= python3
BUILD ?= build

.PHONY: all test example clean
all: $(BUILD)/kidney-sim
$(BUILD)/kidney-sim: engine/future_sim.cpp $(wildcard engine/*.h) engine/liver_tiers.inc
	mkdir -p $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@
test: all
	$(PYTHON) tests/smoke.py $(BUILD)/kidney-sim
example: all
	mkdir -p $(BUILD)/example-output
	$(BUILD)/kidney-sim examples/market examples/market examples/market/policies.tsv $(BUILD)/example-output examples/market/backup.tsv
clean:
	rm -rf $(BUILD)
