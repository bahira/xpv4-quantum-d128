#!/usr/bin/env python3
"""Dependency-free smoke/regression tests for the repository.

The exhaustive bound campaign lives in experiments/results. This suite stays
short enough for every commit and checks the production contract: deterministic
oracle, exact fast path, preserved XPv4 baseline, CLI help, and rejected input.
"""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "xp_quantum_d128"
MULTI = ROOT / "build" / "multiqueue_bench"
ISING = ROOT / "build" / "ising_lab"
ISING_ZM = ROOT / "build" / "ising_zero_mat"
SHARP_P = ROOT / "build" / "sharp_p_dos"
INDEX_TEST = ROOT / "build" / "test_index"


def run(args=(), env=None, timeout=120):
    e = os.environ.copy()
    for key in ("ALGORITHM", "BETA", "DP", "DC", "SEED"):
        e.pop(key, None)
    if env:
        e.update({key: str(value) for key, value in env.items()})
    return subprocess.run([str(BIN), *args], cwd=ROOT, env=e,
                          text=True, capture_output=True, timeout=timeout)


def expect(condition, message):
    if not condition:
        raise AssertionError(message)


def test_oracle():
    p = subprocess.run([sys.executable, "tools/oracle.py", "--json",
                        "--check-bounds", "--samples", "32"],
                       cwd=ROOT, text=True, capture_output=True, check=True)
    data = json.loads(p.stdout)
    expect(data["exact_arg"] == 42278, "oracle arg changed")
    expect(abs(data["exact_E_gs"] + 20.0896379054) < 1e-8,
           "oracle ground energy changed")
    expect(data["bounds"]["viol_min"] == 0, "oracle found a bound violation")


def test_xpv4_baseline():
    p = run()
    expect(p.returncode == 0, "XPv4 baseline failed:\n" + p.stderr)
    expect("arg=42278" in p.stdout, "XPv4 arg changed:\n" + p.stdout)
    expect("hits=1/1" in p.stdout, "XPv4 no longer matches brute force")
    expect("bounds 0 viol" in p.stdout, "XPv4 bound violation")

    wrapper = subprocess.run(["./run.sh"], cwd=ROOT, text=True,
                             capture_output=True, timeout=120)
    expect(wrapper.returncode == 0, "run.sh failed:\n" + wrapper.stderr)
    expect("hits=1/1" in wrapper.stdout, "run.sh changed the baseline")


def test_exact_fast_path():
    p = run(["--exact"])
    expect(p.returncode == 0, "exact path failed:\n" + p.stderr)
    m = re.search(r"Exact: arg=(\d+) E_gs=([-+0-9.eE]+) \| "
                  r"F=([-+0-9.eE]+) <E>=([-+0-9.eE]+) S=([-+0-9.eE]+)",
                  p.stdout)
    expect(m is not None, "exact output format changed:\n" + p.stdout)
    values = list(map(float, m.groups()[1:]))
    expected = [-20.0896379054, -20.9715788007,
                -18.7317523408, 4.47965291982]
    expect(int(m.group(1)) == 42278, "exact arg changed")
    for got, want in zip(values, expected):
        expect(abs(got - want) < 2e-7, f"exact value drift: {got} vs {want}")

    p_seed = run(["--exact"], {"SEED": "1", "BETA": "3"})
    expect(p_seed.returncode == 0, "seeded exact path failed")
    expect("arg=24468" in p_seed.stdout,
           "seeded exact arg changed")
    expect("seed=0x0000000000000001" in p_seed.stdout,
           "seed is not reported by exact path")


def test_index_contract():
    expect(INDEX_TEST.exists(), "index contract test was not built")
    p = subprocess.run([str(INDEX_TEST)], cwd=ROOT, text=True,
                       capture_output=True, timeout=120)
    expect(p.returncode == 0, "index contract failed:\n" + p.stderr)
    expect("index contract: PASS" in p.stdout, "index contract output changed")


def test_reusable_index():
    expect(MULTI.exists(), "multi-query benchmark was not built")
    p = subprocess.run([str(MULTI), "8", "8"], cwd=ROOT, text=True,
                       capture_output=True, timeout=120)
    expect(p.returncode == 0, "reusable index benchmark failed:\n" + p.stderr)
    data = json.loads(p.stdout)
    expect(data["hits"] == 8 and data["certified"] == 8,
           "reusable index lost exact/certified queries")
    expect(data["brute_hits"] == data["brute_queries"],
           "reusable index disagrees with brute force")
    expect(data["memory_bytes"] > 0 and data["query_total_ms"] >= 0,
           "reusable index metrics missing")


def test_ising():
    expect(ISING.exists(), "ising benchmark was not built")
    for mode in ("random", "ferro", "zero"):
        env = os.environ.copy()
        for key in ("HMODE", "BETA", "DP", "DC", "VERIFY"):
            env.pop(key, None)
        env.update({"HMODE": mode, "VERIFY": "1"})
        p = subprocess.run([str(ISING)], cwd=ROOT, env=env, text=True,
                           capture_output=True, timeout=120)
        expect(p.returncode == 0,
               f"Ising benchmark failed for {mode}:\n" + p.stderr)
        data = json.loads(p.stdout)
        expect(data["hit"] == 1 and data["bound_viol"] == 0 and
               data["bounds_verified"] == 1,
               f"Ising bound/ground-state failure for {mode}")
        expect(data["bracket_ok"] == 1 and data["thermo_certified"] == 1 and
               data["bracket_width"] >= 0,
               f"Ising thermodynamic bracket is invalid for {mode}")
    for env_delta, word in (({"BETA": "0"}, "beta"),
                            ({"DP": "-1"}, "DP"),
                            ({"HMODE": "invalid"}, "HMODE")):
        env = os.environ.copy()
        env.update(env_delta)
        p = subprocess.run([str(ISING)], cwd=ROOT, env=env, text=True,
                           capture_output=True, timeout=120)
        expect(p.returncode != 0 and word in p.stderr,
               f"invalid Ising input accepted: {env_delta}")


def test_ising_zero_mat():
    expect(ISING_ZM.exists(), "ising_zero_mat benchmark was not built")
    for mode, eps in (("random", "0.01"), ("decoupled", "0.01"),
                      ("ferro", "0.05"), ("zero", "0.05")):
        env = os.environ.copy()
        for key in ("HMODE", "BETA", "EPS", "MAX_NODES", "VERIFY", "SEED"):
            env.pop(key, None)
        env.update({"HMODE": mode, "EPS": eps, "VERIFY": "1"})
        p = subprocess.run([str(ISING_ZM)], cwd=ROOT, env=env, text=True,
                           capture_output=True, timeout=120)
        expect(p.returncode == 0,
               f"ising_zero_mat failed for {mode}:\n" + p.stderr)
        data = json.loads(p.stdout)
        expect(data["hit"] == 1 and data["ground_certified"] == 1 and
               data["bound_viol"] == 0,
               f"ising_zero_mat ground-state failure for {mode}")
        expect(data["bracket_ok"] == 1 and data["thermo_certified"] == 1 and
               data["bracket_width"] >= 0,
               f"ising_zero_mat thermo bracket invalid for {mode}")
        if mode in ("random", "decoupled"):
            expect(data["target_met"] == 1 and data["bracket_width"] <= float(eps),
                   f"ising_zero_mat did not meet EPS={eps} for {mode}")
    for env_delta, word in (({"BETA": "0"}, "beta"),
                            ({"EPS": "0"}, "EPS"),
                            ({"HMODE": "invalid"}, "HMODE")):
        env = os.environ.copy()
        env.update(env_delta)
        p = subprocess.run([str(ISING_ZM)], cwd=ROOT, env=env, text=True,
                           capture_output=True, timeout=120)
        expect(p.returncode != 0 and word in p.stderr,
               f"invalid ising_zero_mat input accepted: {env_delta}")


def test_cli():
    p = run(["--help"])
    expect(p.returncode == 0 and "ALGORITHM=xpv4|exact" in p.stdout,
           "--help contract failed")
    p = run(["--version"])
    expect(p.returncode == 0 and re.fullmatch(r"0\.3\.0\n", p.stdout),
           "--version contract failed")


def test_invalid_inputs():
    cases = [
        ({"BETA": "0"}, "BETA"),
        ({"BETA": "nan"}, "BETA"),
        ({"BETA": "abc"}, "BETA"),
        ({"DP": "-1"}, "DP"),
        ({"DC": "-1"}, "DC"),
        ({"SEED": "-1"}, "SEED"),
        ({"ALGORITHM": "unknown"}, "ALGORITHM"),
    ]
    for env, word in cases:
        p = run(env=env)
        expect(p.returncode != 0, f"invalid input accepted: {env}")
        expect(word in p.stderr, f"error did not mention {word}: {p.stderr}")


def test_sharp_p_dos():
    expect(SHARP_P.exists(), "sharp_p_dos benchmark was not built")
    env = os.environ.copy()
    for key in ("NHALF", "D_CUT", "SEED", "VERIFY"):
        env.pop(key, None)
    env.update({"NHALF": "9", "VERIFY": "1"})
    p = subprocess.run([str(SHARP_P)], cwd=ROOT, env=env, text=True,
                       capture_output=True, timeout=120)
    expect(p.returncode == 0, f"sharp_p_dos failed:\n{p.stderr}")
    data = json.loads(p.stdout)
    expect(data["n_qubits"] == 18, "sharp_p_dos n_qubits mismatch")
    expect(data["total_states"] == (1 << 18), "sharp_p_dos total_states mismatch")
    expect(data["thermo_ok"] == 1 and data["verified"] == 1,
           f"sharp_p_dos verification failed: {data}")
    expect(data["z_rel_diff"] < 1e-12, f"sharp_p_dos z_rel_diff too high: {data['z_rel_diff']}")
    expect(data["S_beta0_err"] < 1e-12, f"sharp_p_dos S_beta0_err too high: {data['S_beta0_err']}")
    expect(data["omega_gs"] >= 1, "sharp_p_dos omega_gs must be >= 1")

    bad_env = os.environ.copy()
    bad_env["NHALF"] = "99"
    p_bad = subprocess.run([str(SHARP_P)], cwd=ROOT, env=bad_env, text=True,
                           capture_output=True, timeout=120)
    expect(p_bad.returncode != 0 and "NHALF" in p_bad.stderr,
           f"invalid NHALF accepted: {p_bad.stderr}")


def main():
    if not BIN.exists():
        raise SystemExit("build first: make")
    test_oracle()
    test_xpv4_baseline()
    test_exact_fast_path()
    test_index_contract()
    test_reusable_index()
    test_ising()
    test_ising_zero_mat()
    test_sharp_p_dos()
    test_cli()
    test_invalid_inputs()
    print("project tests: PASS")


if __name__ == "__main__":
    main()
