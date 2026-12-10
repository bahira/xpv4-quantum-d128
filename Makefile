# Small, dependency-free build/test interface.
# Override CC/CFLAGS/CPPFLAGS/LDFLAGS/LDLIBS on the command line when needed.
ifeq ($(origin CC), default)
CC := gcc
endif

TARGET   ?= xp_quantum_d128
BUILD    ?= build
CFLAGS   ?= -O3 -march=native -Wall -Wextra
CPPFLAGS ?=
LDFLAGS  ?=
LDLIBS   ?= -lm

.PHONY: all run check sanitize lab experiments clean help

all: $(TARGET)

$(TARGET): xp_quantum_d128.c
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

run: $(TARGET)
	./$(TARGET)

check: $(TARGET)
	python3 tests/test_project.py

$(BUILD)/xp_lab: experiments/xp_lab.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=gnu11 $< -o $@ $(LDFLAGS) $(LDLIBS)

lab: $(BUILD)/xp_lab
	VERIFY=1 NOBRUTE=0 ./$(BUILD)/xp_lab

sanitize: $(BUILD)/xp_quantum_d128_asan
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 ALGORITHM=exact $(BUILD)/xp_quantum_d128_asan --exact
	ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 $(BUILD)/xp_quantum_d128_asan

$(BUILD)/xp_quantum_d128_asan: xp_quantum_d128.c
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) -O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer $< -o $@ $(LDFLAGS) $(LDLIBS)

experiments: $(BUILD)/xp_lab
	python3 tools/run_experiments.py --group baseline beta margins
	python3 tools/analyze_results.py

help:
	@printf '%s\n' \
	  'make              build the original XPv4 benchmark' \
	  'make run          build and run the benchmark' \
	  'make check        run oracle, exact-path, invalid-input and smoke tests' \
	  'make sanitize     build and run ASan/UBSan checks' \
	  'make lab          build and run the instrumented laboratory build' \
	  'make experiments  run a compact experiment matrix and regenerate reports'

clean:
	rm -f $(TARGET) xp_quantum_d128.exe
	rm -rf $(BUILD)
