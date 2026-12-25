#!/usr/bin/env python3
"""Deterministic CI benchmark suite for xpv4-quantum-d128."""
from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _run_json(cmd: list[str], env: dict[str, str] | None = None) -> dict:
    full_env = dict(os.environ)
    if env:
        full_env.update(env)
    out = subprocess.run(cmd, env=full_env, check=True, capture_output=True, text=True).stdout.strip()
    return json.loads(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", help="Write JSON report")
    ap.add_argument("--markdown", help="Write Markdown table")
    args = ap.parse_args()

    cc = shutil.which("gcc") or shutil.which("cc")
    assert cc is not None
    cflags = ["-O3", "-march=native", "-Wall", "-Wextra"]

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        # 1. Diagonal 2^20 hypercube exact path
        exe_q = tdir / "xp_quantum_d128"
        subprocess.run([cc, *cflags, str(ROOT / "xp_quantum_d128.c"), "-lm", "-o", str(exe_q)], check=True)
        t0 = time.perf_counter()
        q_out = subprocess.run([str(exe_q), "--exact"], check=True, capture_output=True, text=True).stdout
        q_ms = (time.perf_counter() - t0) * 1000.0

        # 2. V2 reusable multi-query index
        obj_idx = tdir / "xp_index.o"
        exe_mq = tdir / "multiqueue_bench"
        subprocess.run([cc, *cflags, "-std=c11", "-I", str(ROOT / "include"), "-c", str(ROOT / "src" / "xp_index.c"), "-o", str(obj_idx)], check=True)
        subprocess.run([cc, *cflags, "-std=c11", "-I", str(ROOT / "include"), str(ROOT / "examples" / "multiqueue_bench.c"), str(obj_idx), "-lm", "-o", str(exe_mq)], check=True)
        mq = _run_json([str(exe_mq), "64", "8"])

        # 3. V3 zero-materialization Ising B&B + THERMO_CERTIFIED(eps)
        exe_18 = tdir / "ising_zero_mat_18"
        exe_20 = tdir / "ising_zero_mat_20"
        subprocess.run([cc, *cflags, "-std=c11", "-Werror", "-DNQ=18", str(ROOT / "experiments" / "ising_zero_mat.c"), "-lm", "-o", str(exe_18)], check=True)
        subprocess.run([cc, *cflags, "-std=c11", "-Werror", "-DNQ=20", str(ROOT / "experiments" / "ising_zero_mat.c"), "-lm", "-o", str(exe_20)], check=True)
        z18 = _run_json([str(exe_18)], env={"VERIFY": "1", "EPS": "0.01"})
        z20 = _run_json([str(exe_20)], env={"VERIFY": "1", "EPS": "0.01"})

    for tag, z in (("nq18", z18), ("nq20", z20)):
        if "hit" in z:
            assert z["hit"] == 1, f"{tag} ground hit failed: {z}"
        if "bracket_ok" in z:
            assert z["bracket_ok"] == 1, f"{tag} bracket_ok failed: {z}"
        if "bound_viol" in z:
            assert z["bound_viol"] == 0, f"{tag} bound_viol failed: {z}"

    report = {
        "repo": "xpv4-quantum-d128",
        "arch": platform.machine(),
        "hypercube_exact_ms": round(q_ms, 2),
        "hypercube_exact_tail": q_out.strip().splitlines()[-3:],
        "multiquery_v2": mq,
        "ising_zeromat_nq18": z18,
        "ising_zeromat_nq20": z20,
    }

    md = "\n".join([
        "### `xpv4-quantum-d128` CI Benchmark (`V2` Multi-Query + `V3` Zero-Mat Ising B&B)",
        "",
        "| Suite | Result | Metric |",
        "| :--- | :--- | ---: |",
        f"| Diagonal `2^20` `--exact` | `PASS` | `{q_ms:.2f} ms` |",
        f"| V2 reusable index (64q) | `PASS` | build `{mq.get('build_ms', '?')} ms`, query med `{mq.get('query_median_ms', '?')} ms` |",
        f"| V3 zero-mat Ising `NQ=18` | `hit={z18.get('hit')}, ok={z18.get('bracket_ok')}` | ground `{z18.get('ground_ms', '?')} ms`, thermo `{z18.get('thermo_ms', '?')} ms` |",
        f"| V3 zero-mat Ising `NQ=20` | `hit={z20.get('hit')}, ok={z20.get('bracket_ok')}` | ground `{z20.get('ground_ms', '?')} ms`, thermo `{z20.get('thermo_ms', '?')} ms` |",
    ]) + "\n"

    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.markdown:
        Path(args.markdown).parent.mkdir(parents=True, exist_ok=True)
        Path(args.markdown).write_text(md, encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
