#!/usr/bin/env python3
"""Reproduce the focused edge campaigns saved under results/.

This is intentionally separate from the large matrix: the cases are designed
for numerical and pruning failures, not for representative averages.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_experiments import (  # noqa: E402
    LAB_FLAGS, ORIG_FLAGS, LAB_SRC, ORIG_SRC,
    compile_variant, json_safe, run_lab, run_orig,
)


def write_jsonl(path, rows):
    path.write_text("".join(json.dumps(json_safe(r), sort_keys=True) + "\n"
                                for r in rows))


def main():
    lab = compile_variant("xp_lab", LAB_SRC, LAB_FLAGS)
    orig = compile_variant("xp_orig", ORIG_SRC, ORIG_FLAGS)

    beta_rows = []
    for beta in [-10, -20, -50, -100, -1000, 10000, 1000000,
                 1000000000, 1e-12, 0]:
        env = {"BETA": beta}
        beta_rows.append(run_orig(orig, env, "targeted_beta", "orig beta=%g" % beta))
        beta_rows.append(run_lab(lab, dict(env, VERIFY=0, NOBRUTE=1),
                                 "targeted_beta", "lab beta=%g" % beta))
    write_jsonl(ROOT / "results/targeted_beta.jsonl", beta_rows)

    neg_rows = []
    cases = [("k1", {"PAGE": 256, "CHUNK": 16, "TOPK": 1}),
             ("k8", {"PAGE": 256, "CHUNK": 16, "TOPK": 8})]
    settings = [(-0.01, 1), (-1, 1), (-100, 1),
                (2, -0.01), (2, -1), (-1, -1)]
    modes = [("gauss", 1), ("gauss", 2), ("const", 7),
             ("bimodal", 9), ("expdecay", 11), ("onehot", 13),
             ("zero", 17)]
    for name, defs in cases:
        binary = compile_variant("target_" + name, LAB_SRC, LAB_FLAGS, defs)
        for dp, dc in settings:
            for mode, seed in modes:
                env = {"DP": dp, "DC": dc, "HMODE": mode, "SEED": seed,
                       "VERIFY": 0, "NOBRUTE": 1}
                row = run_lab(binary, env, "targeted_negative",
                              "%s dp=%g dc=%g %s seed=%d" %
                              (name, dp, dc, mode, seed))
                row.update({"case": name, "dp_in": dp, "dc_in": dc,
                            "mode_in": mode, "seed_in": seed})
                neg_rows.append(row)
    write_jsonl(ROOT / "results/targeted_negative.jsonl", neg_rows)
    print("wrote %d targeted beta and %d targeted pruning rows" %
          (len(beta_rows), len(neg_rows)))


if __name__ == "__main__":
    main()
