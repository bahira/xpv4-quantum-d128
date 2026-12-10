#!/usr/bin/env bash
set -euo pipefail

# Keep this one-command entry point independent from the Makefile while still
# allowing callers to select a compiler or flags:
#   CC=clang CFLAGS='-O2 -Wall -Wextra' ./run.sh
: "${CC:=gcc}"
: "${CFLAGS:=-O3 -march=native -Wall -Wextra}"

"$CC" $CFLAGS xp_quantum_d128.c -o /tmp/xp_quantum_d128 -lm
exec /tmp/xp_quantum_d128 "$@"
