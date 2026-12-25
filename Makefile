# Small, dependency-free build/test interface.
# Override CC/CFLAGS/CPPFLAGS/LDFLAGS/LDLIBS on the command line when needed.
ifeq ($(origin CC), default)
CC := gcc
endif

TARGET   ?= xp_quantum_d128
BUILD    ?= build
CFLAGS   ?= -O3 -march=native -Wall -Wextra
INCLUDES ?= -Iinclude
CPPFLAGS ?=
LDFLAGS  ?=
LDLIBS   ?= -lm

.PHONY: all run check sanitize lab multiquery ising ising-zeromat sharp-p dashboard experiments clean help

all: $(TARGET)

$(TARGET): xp_quantum_d128.c
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

run: $(TARGET)
	./$(TARGET)

check: $(TARGET) $(BUILD)/multiqueue_bench $(BUILD)/ising_lab $(BUILD)/ising_zero_mat $(BUILD)/sharp_p_dos $(BUILD)/test_index
	python3 tests/test_project.py

$(BUILD)/test_index: tests/test_index.c $(BUILD)/xp_index.o include/xp_index.h
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) -std=c11 $< $(BUILD)/xp_index.o -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/xp_index.o: src/xp_index.c include/xp_index.h
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) -std=c11 -c $< -o $@

$(BUILD)/multiqueue_bench: examples/multiqueue_bench.c $(BUILD)/xp_index.o include/xp_index.h
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) -std=c11 $< $(BUILD)/xp_index.o -o $@ $(LDFLAGS) $(LDLIBS)

multiquery: $(BUILD)/multiqueue_bench
	@mkdir -p results
	@$(BUILD)/multiqueue_bench 64 8 > results/multiquery.json
	@cat results/multiquery.json

$(BUILD)/ising_lab: experiments/ising_lab.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=c11 $< -o $@ $(LDFLAGS) $(LDLIBS)

ising: $(BUILD)/ising_lab
	@mkdir -p results
	@VERIFY=1 $(BUILD)/ising_lab > results/ising_single.json
	@cat results/ising_single.json

$(BUILD)/ising_zero_mat: experiments/ising_zero_mat.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=c11 -Werror -DNQ=20 $< -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/ising_zero_mat_24: experiments/ising_zero_mat.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=c11 -Werror -DNQ=24 $< -o $@ $(LDFLAGS) $(LDLIBS)

ising-zeromat: $(BUILD)/ising_zero_mat $(BUILD)/ising_zero_mat_24
	@mkdir -p results
	@printf '{"nq20":%s,"nq24":%s}\n' \
	  "$$(VERIFY=1 EPS=0.01 $(BUILD)/ising_zero_mat)" \
	  "$$(VERIFY=0 EPS=0.05 $(BUILD)/ising_zero_mat_24)" > results/ising_zeromat.json
	@cat results/ising_zeromat.json

$(BUILD)/sharp_p_dos: experiments/sharp_p_dos.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=c11 -Werror $< -o $@ $(LDFLAGS) $(LDLIBS)

sharp-p: $(BUILD)/sharp_p_dos
	@mkdir -p results
	@NHALF=10 VERIFY=1 $(BUILD)/sharp_p_dos > results/sharp_p_dos.json
	@cat results/sharp_p_dos.json

dashboard: results/summary.json results/ising.jsonl results/multiquery.json
	python3 tools/build_dashboard.py

$(BUILD)/xp_lab: experiments/xp_lab.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=gnu11 $< -o $@ $(LDFLAGS) $(LDLIBS)

lab: $(BUILD)/xp_lab
	VERIFY=1 NOBRUTE=0 ./$(BUILD)/xp_lab

sanitize: $(BUILD)/xp_quantum_d128_asan $(BUILD)/test_index_asan $(BUILD)/ising_lab_asan $(BUILD)/ising_zero_mat_asan $(BUILD)/sharp_p_dos_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 ALGORITHM=exact $(BUILD)/xp_quantum_d128_asan --exact
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 $(BUILD)/xp_quantum_d128_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 $(BUILD)/test_index_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 VERIFY=1 $(BUILD)/ising_lab_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 VERIFY=1 EPS=0.01 $(BUILD)/ising_zero_mat_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 NHALF=8 VERIFY=1 $(BUILD)/sharp_p_dos_asan

$(BUILD)/xp_quantum_d128_asan: xp_quantum_d128.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) -O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer $< -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/xp_index_asan.o: src/xp_index.c include/xp_index.h
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(INCLUDES) -O1 -g -Wall -Wextra -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer -c $< -o $@

$(BUILD)/test_index_asan: tests/test_index.c $(BUILD)/xp_index_asan.o include/xp_index.h
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(INCLUDES) -O1 -g -Wall -Wextra -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer $< $(BUILD)/xp_index_asan.o -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/ising_lab_asan: experiments/ising_lab.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) -DNQ=12 -O1 -g -Wall -Wextra -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer $< -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/ising_zero_mat_asan: experiments/ising_zero_mat.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) -DNQ=14 -O1 -g -Wall -Wextra -Werror -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer $< -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD)/sharp_p_dos_asan: experiments/sharp_p_dos.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) -O1 -g -Wall -Wextra -Werror -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer $< -o $@ $(LDFLAGS) $(LDLIBS)

experiments: $(BUILD)/xp_lab $(BUILD)/multiqueue_bench $(BUILD)/ising_lab
	python3 tools/run_experiments.py --group baseline beta margins
	python3 tools/run_targeted.py
	python3 tools/run_ising_experiments.py
	$(MAKE) multiquery
	python3 tools/analyze_results.py
	python3 tools/build_dashboard.py

help:
	@printf '%s\n' \
	  'make              build the original XPv4 benchmark' \
	  'make run          build and run the benchmark' \
	  'make check        run oracle, exact-path, invalid-input and smoke tests' \
	  'make sanitize     build and run ASan/UBSan checks' \
	  'make lab          build and run the instrumented laboratory build' \
	  'make multiquery   benchmark the reusable multi-query index' \
	  'make ising        run the non-separable Ising benchmark' \
	  'make ising-zeromat run zero-materialization Ising B&B + THERMO_CERTIFIED(eps)' \
	  'make sharp-p      run J-52 SHARP-P exact spin-glass DOS solver (NHALF=10, VERIFY=1)' \
	  'make dashboard    build the local V2/V3 HTML dashboard and docs/index.html' \
	  'make experiments  run a compact experiment matrix and regenerate reports'

clean:
	rm -f $(TARGET) xp_quantum_d128.exe
	rm -rf $(BUILD)
