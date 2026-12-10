#!/usr/bin/env python3
"""Run the non-separable Ising XPv4 experiments.

Outputs results/ising.jsonl and results/ising.csv. The default campaign uses
only the standard library and compiles several NQ variants.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
RESULTS = ROOT / "results"
SRC = ROOT / "experiments" / "ising_lab.c"


def compile_variant(name, nq):
    BUILD.mkdir(exist_ok=True)
    out = BUILD / name
    cmd = ["gcc", "-O3", "-march=native", "-std=c11", "-Wall", "-Wextra",
           f"-DNQ={nq}", str(SRC), "-o", str(out), "-lm"]
    p = subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr)
    return out


def run(binary, env, label):
    e = os.environ.copy()
    e.update({k: str(v) for k, v in env.items()})
    t0 = time.time()
    p = subprocess.run([str(binary)], cwd=ROOT, env=e, text=True,
                       capture_output=True, timeout=600)
    try:
        rec = json.loads(p.stdout.strip().splitlines()[-1])
    except Exception:
        rec = {"parse_error": p.stdout + p.stderr}
    rec.update({"label": label, "rc": p.returncode,
                "wall_s": round(time.time() - t0, 6),
                "stderr": p.stderr.strip()[:1000]})
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="omit NQ=20 and the larger margin grid")
    args = ap.parse_args()
    RESULTS.mkdir(exist_ok=True)
    rows = []

    nqs = [10, 12, 14, 16, 18] if args.quick else [10, 12, 14, 16, 18, 20]
    for nq in nqs:
        binary = compile_variant(f"ising_nq{nq}", nq)
        rows.append(run(binary, {"SEED": 1, "HMODE": "random",
                                  "VERIFY": 1},
                        f"scaling nq={nq}"))
        print(f"scaling NQ={nq}", flush=True)

    binary = compile_variant("ising_nq18", 18)
    for mode in ["random", "decoupled", "ferro", "zero"]:
        rows.append(run(binary, {"SEED": 0x243F6A8885A308D3,
                                  "HMODE": mode, "VERIFY": 1},
                        f"mode={mode}"))
    for dp, dc in [(0, 0), (1, 0.5), (2, 1), (4, 2), (8, 4)]:
        rows.append(run(binary, {"SEED": 1, "HMODE": "random",
                                  "DP": dp, "DC": dc, "VERIFY": 1},
                        f"margin dp={dp} dc={dc}"))

    path = RESULTS / "ising.jsonl"
    path.write_text("".join(json.dumps(r, sort_keys=True) + "\n" for r in rows))
    keys = ["label", "nq", "hmode", "beta", "exact_arg", "xp_arg", "hit",
            "F_exact", "F_lo", "F_hi", "bracket_width", "bracket_ok",
            "bounds_verified", "ground_certified", "thermo_certified",
            "bound_viol", "pages_pruned", "chunks_pruned", "chunks_open",
            "chunk_fraction",
            "states_scanned", "build_ms", "brute_ms", "xp_ms",
            "end_to_end_ms", "query_speedup", "end_to_end_speedup", "wall_s", "rc"]
    with (RESULTS / "ising.csv").open("w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")
    print(f"wrote {len(rows)} rows to {path}")
    bad = [r for r in rows if r.get("rc") != 0 or r.get("hit") != 1 or
           r.get("ground_certified") != 1 or r.get("thermo_certified") != 1 or
           r.get("bracket_ok") != 1 or r.get("bound_viol") != 0]
    if bad:
        print(f"FAILURES: {len(bad)}", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
