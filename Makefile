# Define variables
CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -I.
LDFLAGS =
CXXDEPFLAGS = -MMD -MP

TARGETS = quantum_sim
LIB_NAME = libquantum_sim.a
LIB_SOURCES = state.cc display.cc swap.cc qft.cc modular_exp.cc \
	logging.cc \
	math/bit_ops.cc math/mod_arith.cc \
	algorithms/grover.cc algorithms/deutsch_jozsa.cc algorithms/bernstein_vazirani.cc \
	algorithms/qubo.cc algorithms/vqa_qaoa.cc algorithms/qaoa.cc algorithms/vqe.cc algorithms/anneal.cc \
	algorithms/shor_classical.cc algorithms/shor_quantum.cc \
	algorithms/latin_square.cc algorithms/qrng.cc algorithms/tsp.cc algorithms/quantum_counting.cc algorithms/simon.cc algorithms/qpe.cc algorithms/qec.cc algorithms/api/grover_api.cc \
	algorithms/api/shor_api.cc
LIB_OBJECTS = $(LIB_SOURCES:.cc=.o)
DEMO_SOURCES = demos/latin_demo.cc demos/shor_demo.cc \
	demos/grover_demo.cc demos/deutsch_jozsa_demo.cc demos/bernstein_vazirani_demo.cc \
	demos/qubo_demo.cc demos/vqa_demo.cc demos/qaoa_demo.cc demos/vqe_demo.cc demos/anneal_demo.cc \
	demos/tsp_demo.cc demos/quantum_counting_demo.cc demos/simon_demo.cc demos/qpe_demo.cc
DEMO_OBJECTS = $(DEMO_SOURCES:.cc=.o)
CLI_SOURCES = cli/commands.cc cli/help_catalog.cc cli/shell.cc cli/shell_setup.cc cli/shell_algorithms.cc cli/shell_gates.cc cli/viz_export.cc cli/main.cc
DRIVER_SOURCES = $(CLI_SOURCES)
DRIVER_OBJECTS = $(DRIVER_SOURCES:.cc=.o)
TEST_SOURCES = tests/unit_tests.cc tests/unit_qft_modexp.cc tests/unit_algorithms_and_cli.cc tests/unit_cli_and_shor.cc tests/grover_test.cc tests/grover_bench.cc tests/unit_new_features.cc tests/unit_edge_cases.cc
TEST_OBJECTS = $(TEST_SOURCES:.cc=.o)
DEPS    = $(LIB_SOURCES:.cc=.d) $(DEMO_SOURCES:.cc=.d) $(DRIVER_SOURCES:.cc=.d) $(TEST_SOURCES:.cc=.d) tests/all_tests.d

ALL_TESTS_SRC = tests/all_tests.cc
TEST_EXTRA_OBJECTS = cli/commands.o cli/help_catalog.o cli/shell.o cli/shell_setup.o cli/shell_algorithms.o cli/shell_gates.o cli/viz_export.o

# Default target: builds the executable
all: $(TARGETS)

# Offline lesson player: C++ generates snapshots; the browser renders them.
.PHONY: visualizations test-visualizations
qsim_visualize: tools/export_visual_lessons.cc $(LIB_NAME)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) tools/export_visual_lessons.cc $(LIB_NAME) -o $@

visualizations: qsim_visualize
	./qsim_visualize viewer/lessons.js

test-visualizations: qsim_visualize
	python3 tests/check_visual_lessons.py ./qsim_visualize
	node tests/check_player.cjs

# MCP server (mcp_server/): the official Python SDK lives in a local virtualenv.
.PHONY: mcp-venv test-mcp
# (.venv/bin/python is a symlink to the system interpreter, so a stamp file records the install.)
.venv/.installed: mcp_server/requirements.txt
	python3 -m venv .venv
	.venv/bin/pip install -q -r mcp_server/requirements.txt
	touch $@

mcp-venv: .venv/.installed

test-mcp: quantum_sim .venv/.installed
	.venv/bin/python -m unittest mcp_server/test_server.py

# Rule to link the object files into the final executable

$(LIB_NAME): $(LIB_OBJECTS)
	ar rcs $(LIB_NAME) $(LIB_OBJECTS)

quantum_sim : $(LIB_NAME) $(DEMO_OBJECTS) $(DRIVER_OBJECTS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $(DRIVER_OBJECTS) $(DEMO_OBJECTS) $(LIB_NAME) -o quantum_sim

all_tests : tests/all_tests.o $(TEST_OBJECTS) $(LIB_NAME) $(DEMO_OBJECTS) $(TEST_EXTRA_OBJECTS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) tests/all_tests.o $(TEST_OBJECTS) $(DEMO_OBJECTS) $(LIB_NAME) $(TEST_EXTRA_OBJECTS) -o all_tests

# Rule to compile .cc files into .o files (using implicit rule)
.cc.o:
	$(CXX) $(CXXFLAGS) $(CXXDEPFLAGS) -c $< -o $@

.cc.d:
	$(CXX) $(CXXDEPFLAGS) $< -o $@

# Cleanup target
clean:
	rm -f qsim_visualize $(FLAVOR_STAMP)
	rm -f $(LIB_OBJECTS) $(DEMO_OBJECTS) $(DRIVER_OBJECTS) $(DEPS) $(TARGETS) $(LIB_NAME) tests/all_tests.o all_tests unit_tests grover_test grover_bench tests/unit_tests.o tests/grover_test.o tests/grover_bench.o tests/unit_algorithms_and_cli.o tests/unit_cli_and_shor.o tests/unit_qft_modexp.o tests/unit_new_features.o
	rm -f *.o *.d
	find . -name "*.gcda" -delete
	find . -name "*.gcno" -delete
	find . -name "*.gcov" -delete

-include $(DEPS)

.PHONY: clean test

ifeq ($(COVERAGE),1)
CXXFLAGS += -O0 -g --coverage
LDFLAGS += --coverage
BUILD_FLAVOR = coverage
else
BUILD_FLAVOR = plain
endif

# Objects built with --coverage cannot be linked into a plain binary (undefined
# __gcov_* symbols), and vice versa. Record the flavor the objects were built
# with; when it changes, everything that depends on the stamp is rebuilt.
FLAVOR_STAMP = .build-flavor
.PHONY: FORCE
$(FLAVOR_STAMP): FORCE
	@echo $(BUILD_FLAVOR) | cmp -s - $@ || echo $(BUILD_FLAVOR) > $@

$(LIB_OBJECTS) $(DEMO_OBJECTS) $(DRIVER_OBJECTS) $(TEST_OBJECTS) tests/all_tests.o: $(FLAVOR_STAMP)
quantum_sim all_tests qsim_visualize: $(FLAVOR_STAMP)

test:
	$(MAKE) clean
	$(MAKE) COVERAGE=1 all_tests
	find . -name "*.gcda" -delete
	find . -name "*.gcov" -delete
	QSIM_TEST_VERBOSE=1 ./all_tests
	./scripts/coverage_check.sh

.PHONY: test-slow
test-slow:
	$(MAKE) clean
	$(MAKE) COVERAGE=1 all_tests
	find . -name "*.gcda" -delete
	find . -name "*.gcov" -delete
	QSIM_TEST_VERBOSE=1 QSIM_SLOW_TESTS=1 ./all_tests
	QSIM_SLOW_TESTS=1 ./scripts/coverage_check.sh

.PHONY: test-demo
test-demo:
	$(MAKE) clean
	$(MAKE) COVERAGE=1 all_tests
	find . -name "*.gcda" -delete
	find . -name "*.gcov" -delete
	QSIM_TEST_VERBOSE=1 QSIM_SLOW_TESTS=1 QSIM_DEMO_TESTS=1 ./all_tests
	QSIM_SLOW_TESTS=1 QSIM_DEMO_TESTS=1 ./scripts/coverage_check.sh

.PHONY: test-examples
test-examples:
	$(MAKE) clean
	$(MAKE) quantum_sim
	./examples/run_examples.sh

.PHONY: test-labs
test-labs:
	./examples/check_labs.sh

.PHONY: coverage
coverage:
	$(MAKE) COVERAGE=1 all_tests
	QSIM_TEST_VERBOSE=1 ./all_tests
	./scripts/coverage_check.sh

.PHONY: install
install: $(LIB_NAME)
	mkdir -p dist/lib dist/include/algorithms/api dist/include/math dist/include/demos
	cp $(LIB_NAME) dist/lib/
	cp include/quantum_sim.hh dist/include/
	cp include/quantum_sim_demos.hh dist/include/
	cp state.hh dist/include/
	cp logging.hh dist/include/
	cp modular_exp.hh dist/include/
	cp algorithms/latin_square.hh dist/include/algorithms/
	cp algorithms/deutsch_jozsa.hh dist/include/algorithms/
	cp algorithms/bernstein_vazirani.hh dist/include/algorithms/
	cp algorithms/qubo.hh dist/include/algorithms/
	cp algorithms/vqa_qaoa.hh dist/include/algorithms/
	cp algorithms/qaoa.hh dist/include/algorithms/
	cp algorithms/vqe.hh dist/include/algorithms/
	cp algorithms/anneal.hh dist/include/algorithms/
	cp algorithms/qrng.hh dist/include/algorithms/
	cp algorithms/tsp.hh dist/include/algorithms/
	cp algorithms/quantum_counting.hh dist/include/algorithms/
	cp algorithms/simon.hh dist/include/algorithms/
	cp algorithms/qpe.hh dist/include/algorithms/
	cp algorithms/qec.hh dist/include/algorithms/
	cp algorithms/api/grover_api.hh dist/include/algorithms/api/
	cp algorithms/api/shor_api.hh dist/include/algorithms/api/
	cp demos/latin_demo.hh dist/include/demos/
	cp demos/shor_demo.hh dist/include/demos/
	cp demos/grover_demo.hh dist/include/demos/
	cp demos/deutsch_jozsa_demo.hh dist/include/demos/
	cp demos/bernstein_vazirani_demo.hh dist/include/demos/
	cp demos/qubo_demo.hh dist/include/demos/
	cp demos/vqa_demo.hh dist/include/demos/
	cp demos/qaoa_demo.hh dist/include/demos/
	cp demos/vqe_demo.hh dist/include/demos/
	cp demos/anneal_demo.hh dist/include/demos/
	cp demos/tsp_demo.hh dist/include/demos/
	cp demos/quantum_counting_demo.hh dist/include/demos/
	cp demos/simon_demo.hh dist/include/demos/
	cp demos/qpe_demo.hh dist/include/demos/
	cp math/bit_ops.hh dist/include/math/
	cp math/mod_arith.hh dist/include/math/
