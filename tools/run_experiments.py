#!/usr/bin/env python3
"""Full experimental matrix for xp_quantum_d128.

Runs the instrumented build (experiments/xp_lab.c) plus the ORIGINAL program
under many configurations, and writes results/all.jsonl (one JSON object per
run) plus a per-group CSV.  Stdlib only.

Usage:
    python3 tools/run_experiments.py                 # everything
    python3 tools/run_experiments.py --group seeds beta
    python3 tools/run_experiments.py --list
"""
import argparse
import json
import math
import os
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
RESULTS = ROOT / "results"
LAB_SRC = "experiments/xp_lab.c"
ORIG_SRC = "xp_quantum_d128.c"
ALL = RESULTS / "all.jsonl"

LAB_FLAGS = ["-O3", "-march=native", "-std=gnu11", "-Wall", "-Wextra"]
ORIG_FLAGS = ["-O3", "-march=native", "-Wall", "-Wextra"]


def sh(cmd, **kw):
    return subprocess.run(cmd, cwd=ROOT, text=True,
                          capture_output=True, **kw)


def compile_variant(name, src, flags, defs=None, clean=False):
    BUILD.mkdir(exist_ok=True)
    out = BUILD / name
    if out.exists() and not clean:
        return out
    cmd = ["gcc"] + flags + ["-D%s=%s" % (k, v) for k, v in (defs or {}).items()]
    cmd += [src, "-o", str(out), "-lm"]
    r = sh(cmd)
    if r.returncode:
        raise RuntimeError("compile failed for %s:\n%s" % (name, r.stderr))
    return out


def run_lab(binary, env, group, label, timeout=300):
    e = os.environ.copy()
    e.update({k: str(v) for k, v in env.items()})
    t = time.time()
    r = sh([str(binary)], env=e, timeout=timeout)
    try:
        line = r.stdout.strip().splitlines()[-1]
        # C's printf emits nan/inf, which are not valid JSON tokens.
        line = re.sub(r"(?<![\w.])[-+]?inf(?![\w.])", "null", line, flags=re.I)
        line = re.sub(r"(?<![\w.])[-+]?nan(?![\w.])", "null", line, flags=re.I)
        rec = json.loads(line)
    except Exception:
        rec = {"_parse_error": r.stdout + r.stderr}
    rec.update({"_group": group, "_label": label, "_kind": "lab",
                "_rc": r.returncode, "_wall_s": round(time.time() - t, 3),
                "_stderr": r.stderr.strip()[:2000]})
    return rec


ORIG_RE = re.compile(
    r"Build\+index: ([\d.]+) ms \(D=(\d+), n=(\d+) qubits, N=(\d+), beta=([-\d.]+)\)\s*\n"
    r"Brute force FP32: ([\d.]+) ms\s+arg=(\d+) E_gs=([-\d.]+) \| "
    r"F=([-\d.e+]+|-?nan|-?inf) <E>=([-\d.e+]+|-?nan|-?inf) S=([-\d.e+]+|-?nan|-?inf)\s*\n"
    r"XPv4: ([\d.]+) ms \| hits=(\d+)/1 \(arg=(\d+)\) \| "
    r"dF=([-\d.e+]+|-?nan|-?inf) dE=([-\d.e+]+|-?nan|-?inf) dS=([-\d.e+]+|-?nan|-?inf) \| "
    r"chunks (\d+)/(\d+) \(([\d.]+)%\) \| bounds (\d+) viol")

EXACT_RE = re.compile(
    r"Algorithm: analytic-exact.*\n"
    r"Exact: arg=(\d+) E_gs=([-+\d.eE]+) \| F=([-+\d.eE]+) "
    r"<E>=([-+\d.eE]+) S=([-+\d.eE]+) \| exact_ms=([\d.]+) \| "
    r"seed=0x([0-9A-Fa-f]+)")


def num(x):
    try:
        return float(x)
    except Exception:
        return float("nan")


def run_orig(binary, env, group, label, timeout=300):
    e = os.environ.copy()
    e.update({k: str(v) for k, v in env.items()})
    t = time.time()
    r = sh([str(binary)], env=e, timeout=timeout)
    m = ORIG_RE.search(r.stdout)
    rec = {"_group": group, "_label": label, "_kind": "orig",
           "_rc": r.returncode, "_wall_s": round(time.time() - t, 3),
           "_stdout": r.stdout.strip(), "_stderr": r.stderr.strip()[:2000]}
    if m:
        g = m.groups()
        rec.update({
            "build_ms": num(g[0]), "D": int(g[1]), "nq": int(g[2]),
            "N": int(g[3]), "beta": num(g[4]),
            "brute_ms": num(g[5]), "bf_arg": int(g[6]), "bf_E_gs": num(g[7]),
            "bf_F": num(g[8]), "bf_E": num(g[9]), "bf_S": num(g[10]),
            "xp_ms": num(g[11]), "hits": int(g[12]), "xp_arg": int(g[13]),
            "dF_mf": num(g[14]), "dE_mf": num(g[15]), "dS_mf": num(g[16]),
            "chunks_open": int(g[17]), "N_CHUNKS": int(g[18]),
            "chunk_pct": num(g[19]), "bound_viol": int(g[20])})
    return rec


def run_exact(binary, env, group, label, timeout=60):
    e = os.environ.copy()
    e.update({k: str(v) for k, v in env.items()})
    e["ALGORITHM"] = "exact"
    t = time.time()
    r = sh([str(binary), "--exact"], env=e, timeout=timeout)
    m = EXACT_RE.search(r.stdout)
    rec = {"_group": group, "_label": label, "_kind": "exact",
           "_rc": r.returncode, "_wall_s": round(time.time() - t, 6),
           "_stdout": r.stdout.strip(), "_stderr": r.stderr.strip()[:2000]}
    if m:
        g = m.groups()
        rec.update({"exact_arg": int(g[0]), "exact_E_gs": num(g[1]),
                    "F_exact": num(g[2]), "E_exact": num(g[3]),
                    "S_exact": num(g[4]), "exact_ms": num(g[5]),
                    "seed": int(g[6], 16), "beta": num(env.get("BETA", 2))})
    return rec


def json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [json_safe(v) for v in value]
    return value


def append(records, fout):
    for rec in records:
        fout.write(json.dumps(json_safe(rec), sort_keys=True, allow_nan=False) + "\n")
    fout.flush()


def csv_group(records, group, columns):
    if not records:
        return
    path = RESULTS / ("%s.csv" % group)
    cols = [c for c in columns if any(c in r for r in records)]
    with path.open("w") as f:
        f.write(",".join(cols) + "\n")
        for r in records:
            f.write(",".join(str(r.get(c, "")) for c in cols) + "\n")


# --------------------------------------------------------------------------
# experiment groups
# --------------------------------------------------------------------------
def group_baseline(fout):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    orig = compile_variant("xp_orig", ORIG_SRC, ORIG_FLAGS)
    recs = [run_lab(lab, {"VERIFY": 1, "NOBRUTE": 0}, "baseline", "lab default")]
    recs += [run_orig(orig, {}, "baseline", "original default")]
    recs += [run_orig(orig, {}, "baseline", "original default (repeat)")]
    append(recs, fout)
    csv_group(recs, "baseline", ["_label", "beta", "build_ms", "verify_ms",
                                 "brute_ms", "xp_ms", "bf_arg", "xp_arg",
                                 "F_exact", "F_mf", "dF_mf", "dF_exact_rw",
                                 "chunks_open", "ball_lt_box", "max_box_gap"])
    return recs


def group_seeds(fout, n=64):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    recs = []
    for i in range(1, n + 1):
        seed = (i * 0x9E3779B97F4A7C15 + 12345) & ((1 << 64) - 1)
        recs.append(run_lab(lab, {"SEED": seed,
                                  "VERIFY": 0, "NOBRUTE": 1},
                            "seeds", "seed %d" % i))
        if i % 16 == 0:
            print("  seeds: %d/%d" % (i, n), flush=True)
    append(recs, fout)
    csv_group(recs, "seeds", ["seed", "exact_arg", "xp_arg", "hit_analytic",
                              "chunks_open", "pages_pruned", "dF_mf", "dE_mf",
                              "dS_mf", "dF_exact_rw", "F_lo", "F_hi",
                              "bracket_ok", "build_ms", "xp_ms"])
    return recs


def group_beta(fout):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    betas = [0, 0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 3, 5, 10, 20, 50, 100, -1]
    recs = [run_lab(lab, {"BETA": b, "VERIFY": 0, "NOBRUTE": 1},
                    "beta", "beta=%g" % b) for b in betas]
    append(recs, fout)
    csv_group(recs, "beta", ["beta", "F_exact", "E_exact", "S_exact", "F_mf",
                             "dF_mf", "dE_mf", "dS_mf", "dF_exact_rw",
                             "F_lo", "F_hi", "bracket_ok", "Z_mf",
                             "Z_exact_rw", "chunks_open"])
    return recs


def group_margins(fout):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    recs = []
    for dp in [0, 0.25, 0.5, 1, 2, 4, 8, 16, 32]:
        for dc in [0, 0.25, 0.5, 1, 2, 4, 8]:
            recs.append(run_lab(lab, {"DP": dp, "DC": dc, "VERIFY": 0,
                                      "NOBRUTE": 1},
                                "margins", "dp=%g dc=%g" % (dp, dc)))
    for dp, dc in [(-0.01, 1), (-1, 1), (-5, 1), (2, -0.01), (2, -1),
                   (-1, -1), (1e9, 1), (2, 1e9)]:
        recs.append(run_lab(lab, {"DP": dp, "DC": dc, "VERIFY": 0,
                                  "NOBRUTE": 1},
                            "margins", "dp=%g dc=%g (adversarial)" % (dp, dc)))
    append(recs, fout)
    csv_group(recs, "margins", ["dp", "dc", "chunks_open", "pages_pruned",
                                "states_scanned", "hit_analytic", "dF_mf",
                                "dE_mf", "dS_mf", "dF_exact_rw", "F_mf",
                                "F_exact_rw", "F_lo", "F_hi", "bracket_ok"])
    return recs


def group_scale(fout):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    recs = []
    for hs in [1e-9, 1e-6, 1e-3, 1, 1e3, 1e6, 1e9]:
        recs.append(run_lab(lab, {"HSCALE": hs, "VERIFY": 1, "NOBRUTE": 1},
                            "scale", "hscale=%g" % hs))
    append(recs, fout)
    csv_group(recs, "scale", ["hscale", "Qn", "sum_abs_h", "hit_analytic",
                              "bound_viol", "bound_viol_f64", "max_viol",
                              "max_box_gap", "ball_lt_box", "F_exact", "F_mf",
                              "dF_mf", "dF_exact_rw", "chunks_open"])
    return recs


def group_modes(fout):
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    recs = []
    for hm in ["gauss", "const", "zero", "onehot", "expdecay", "bimodal"]:
        for zb in [0, 4, 12, 20]:
            recs.append(run_lab(lab, {"HMODE": hm, "ZEROBITS": zb,
                                      "VERIFY": 1, "NOBRUTE": 1},
                                "modes", "%s zero=%d" % (hm, zb)))
    append(recs, fout)
    csv_group(recs, "modes", ["hmode", "zerobits", "exact_arg", "xp_arg",
                              "hit_analytic", "bound_viol", "ball_lt_box",
                              "max_box_gap", "chunks_open", "dF_mf",
                              "dF_exact_rw", "F_exact", "S_exact"])
    return recs


def group_geometry(fout):
    combos = [
        ("g_256_16_k8", {"PAGE": 256, "CHUNK": 16, "TOPK": 8}),
        ("g_256_4_k8", {"PAGE": 256, "CHUNK": 4, "TOPK": 8}),
        ("g_256_64_k8", {"PAGE": 256, "CHUNK": 64, "TOPK": 8}),
        ("g_256_256_k8", {"PAGE": 256, "CHUNK": 256, "TOPK": 8}),
        ("g_64_16_k8", {"PAGE": 64, "CHUNK": 16, "TOPK": 8}),
        ("g_1024_16_k8", {"PAGE": 1024, "CHUNK": 16, "TOPK": 8}),
        ("g_4096_16_k8", {"PAGE": 4096, "CHUNK": 16, "TOPK": 8}),
        ("g_256_16_k1", {"PAGE": 256, "CHUNK": 16, "TOPK": 1}),
        ("g_256_16_k2", {"PAGE": 256, "CHUNK": 16, "TOPK": 2}),
        ("g_256_16_k4", {"PAGE": 256, "CHUNK": 16, "TOPK": 4}),
        ("g_256_16_k16", {"PAGE": 256, "CHUNK": 16, "TOPK": 16}),
        ("g_256_16_k64", {"PAGE": 256, "CHUNK": 16, "TOPK": 64}),
    ]
    recs = []
    for name, defs in combos:
        b = compile_variant(name, LAB_SRC, LAB_FLAGS, defs)
        for dp, dc in [(2, 1), (0, 0)]:
            recs.append(run_lab(b, {"DP": dp, "DC": dc, "VERIFY": 0,
                                    "NOBRUTE": 1}, "geometry",
                                "%s dp=%g dc=%g" % (name, dp, dc)))
    append(recs, fout)
    csv_group(recs, "geometry", ["_label", "page", "chunk", "topk", "dp",
                                 "dc", "hit_analytic", "chunks_open",
                                 "pages_pruned", "dF_mf", "dF_exact_rw",
                                 "xp_ms", "prescan_ms", "build_ms"])
    return recs


def group_scaling(fout):
    recs = []
    for nq in [8, 10, 12, 14, 16, 18, 20, 22]:
        b = compile_variant("nq_%d" % nq, LAB_SRC, LAB_FLAGS, {"NQ": nq})
        recs.append(run_lab(b, {"VERIFY": 0, "NOBRUTE": 1},
                            "scaling_nq", "nq=%d" % nq))
    for d in [20, 32, 64, 128, 256]:
        b = compile_variant("ddim_%d" % d, LAB_SRC, LAB_FLAGS, {"DDIM": d})
        recs.append(run_lab(b, {"VERIFY": 0, "NOBRUTE": 1},
                            "scaling_D", "D=%d" % d))
    append(recs, fout)
    csv_group(recs, "scaling_nq", ["nq", "N", "build_ms", "xp_ms",
                                    "prescan_ms", "chunks_open",
                                    "N_CHUNKS", "dF_mf", "dF_exact_rw",
                                    "hit_analytic", "rss_kb", "F_exact"])
    return recs


def group_compiler(fout):
    flagsets = [
        ("O0", ["-O0", "-Wall", "-Wextra"]),
        ("O2", ["-O2", "-Wall", "-Wextra"]),
        ("O3", ["-O3", "-Wall", "-Wextra"]),
        ("O3_native", ["-O3", "-march=native", "-Wall", "-Wextra"]),
        ("Ofast", ["-Ofast", "-march=native", "-Wall", "-Wextra"]),
        ("ffast_math", ["-O3", "-march=native", "-ffast-math", "-Wall", "-Wextra"]),
        ("no_fma", ["-O3", "-march=native", "-ffp-contract=off", "-Wall", "-Wextra"]),
        ("lto", ["-O3", "-march=native", "-flto", "-Wall", "-Wextra"]),
        ("generic", ["-O3", "-march=x86-64", "-Wall", "-Wextra"]),
    ]
    recs = []
    for name, flags in flagsets:
        b = compile_variant("orig_" + name, ORIG_SRC, flags, clean=True)
        recs.append(run_orig(b, {}, "compiler", name))
    append(recs, fout)
    csv_group(recs, "compiler", ["_label", "build_ms", "brute_ms", "xp_ms",
                                 "bf_arg", "xp_arg", "hits", "dF_mf",
                                 "chunks_open", "bound_viol"])
    return recs


def group_edge(fout):
    orig = compile_variant("xp_orig", ORIG_SRC, ORIG_FLAGS)
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    cases = [
        ("BETA=0", {"BETA": 0}),
        ("BETA=-1", {"BETA": -1}),
        ("BETA=1e-9", {"BETA": 1e-9}),
        ("BETA=1e6", {"BETA": 1e6}),
        ("BETA=abc", {"BETA": "abc"}),
        ("DP=-1 DC=-1", {"DP": -1, "DC": -1}),
        ("DP=1e30 DC=1e30", {"DP": 1e30, "DC": 1e30}),
        ("BETA=5 DP=2 DC=1", {"BETA": 5, "DP": 2, "DC": 1}),
    ]
    recs = []
    for label, env in cases:
        recs.append(run_orig(orig, env, "edge", label))
        recs.append(run_lab(lab, dict(env, VERIFY=0, NOBRUTE=1),
                            "edge", label + " [lab]"))
    append(recs, fout)
    return recs


def group_breakthrough(fout):
    orig = compile_variant("xp_orig", ORIG_SRC, ORIG_FLAGS, clean=True)
    cases = [("default", {}), ("seed=1", {"SEED": 1}),
             ("seed=2 beta=0.5", {"SEED": 2, "BETA": 0.5}),
             ("seed=3 beta=10", {"SEED": 3, "BETA": 10}),
             ("seed=max", {"SEED": "0xffffffffffffffff"})]
    recs = [run_exact(orig, env, "breakthrough", label) for label, env in cases]
    append(recs, fout)
    csv_group(recs, "breakthrough", ["_label", "seed", "beta", "exact_arg",
                                     "exact_E_gs", "F_exact", "E_exact",
                                     "S_exact", "exact_ms", "_wall_s", "_rc"])
    return recs


def group_sanitize(fout):
    recs = []
    b = compile_variant("xp_lab_asan", LAB_SRC,
                        ["-O1", "-g", "-std=gnu11", "-Wall", "-Wextra",
                         "-fsanitize=address,undefined",
                         "-fno-omit-frame-pointer"],
                        {"NQ": 12}, clean=True)
    for env in [{"VERIFY": 1, "NOBRUTE": 0},
                {"BETA": 0, "VERIFY": 1, "NOBRUTE": 0},
                {"HMODE": "zero", "VERIFY": 1, "NOBRUTE": 0}]:
        recs.append(run_lab(b, env, "sanitize", json.dumps(env)))
    orig = compile_variant("xp_orig_asan", ORIG_SRC,
                           ["-O1", "-g", "-Wall", "-Wextra",
                            "-fsanitize=address,undefined",
                            "-fno-omit-frame-pointer"], clean=True)
    recs.append(run_orig(orig, {}, "sanitize", "original ASan+UBSan"))
    append(recs, fout)
    return recs


GROUPS = {
    "baseline": group_baseline,
    "seeds": group_seeds,
    "beta": group_beta,
    "margins": group_margins,
    "scale": group_scale,
    "modes": group_modes,
    "geometry": group_geometry,
    "scaling": group_scaling,
    "compiler": group_compiler,
    "edge": group_edge,
    "breakthrough": group_breakthrough,
    "sanitize": group_sanitize,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", nargs="*", default=list(GROUPS))
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--append", action="store_true",
                    help="append to existing all.jsonl instead of rewriting")
    args = ap.parse_args()
    if args.list:
        print("\n".join(GROUPS))
        return
    RESULTS.mkdir(exist_ok=True)
    BUILD.mkdir(exist_ok=True)
    mode = "a" if args.append else "w"
    with ALL.open(mode) as fout:
        for g in args.group:
            if g not in GROUPS:
                print("unknown group %s" % g, file=sys.stderr)
                continue
            print("== group %s ==" % g, flush=True)
            t = time.time()
            recs = GROUPS[g](fout)
            ok = sum(1 for r in recs if r.get("_rc") == 0)
            print("   %d runs, %d exit-0, %.1fs" %
                  (len(recs), ok, time.time() - t), flush=True)
    print("results in %s" % ALL)


if __name__ == "__main__":
    main()
