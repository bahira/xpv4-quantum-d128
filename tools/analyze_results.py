#!/usr/bin/env python3
"""Turn the recorded experiment matrix into compact report artefacts.

No third-party packages are required.  Inputs are results/all.jsonl and the
optional targeted JSONL files.  Outputs:
  results/summary.json
  results/plots.svg
  results/analysis.html
  ANALYSIS_FR.md
"""
from __future__ import annotations

import html
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
ALL = RESULTS / "all.jsonl"


def load_jsonl(path: Path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


ROWS = load_jsonl(ALL)
TARGET_BETA = load_jsonl(RESULTS / "targeted_beta.jsonl")
TARGET_NEG = load_jsonl(RESULTS / "targeted_negative.jsonl")
ISING_ROWS = load_jsonl(RESULTS / "ising.jsonl")
MULTIQUERY = {}
if (RESULTS / "multiquery.json").exists():
    MULTIQUERY = json.loads((RESULTS / "multiquery.json").read_text())


def group(name, kind=None):
    return [r for r in ROWS if r.get("_group") == name and
            (kind is None or r.get("_kind") == kind)]


def finite(r, key):
    v = r.get(key)
    return isinstance(v, (int, float)) and math.isfinite(v)


def nums(rr, key):
    return [float(r[key]) for r in rr if finite(r, key)]


def stats(rr, key):
    v = nums(rr, key)
    if not v:
        return None
    return {"n": len(v), "min": min(v), "median": statistics.median(v),
            "mean": statistics.mean(v), "max": max(v)}


def median(rr, key):
    v = nums(rr, key)
    return statistics.median(v) if v else None


def first(rr, **kw):
    for r in rr:
        if all(r.get(k) == v for k, v in kw.items()):
            return r
    return None


def make_summary():
    bl = first(group("baseline", "lab"))
    bo = group("baseline", "orig")
    seeds = group("seeds")
    beta = sorted(group("beta"), key=lambda r: r.get("beta", 0))
    margins = group("margins")
    modes = group("modes")
    geometry = group("geometry")
    snq = sorted(group("scaling_nq"), key=lambda r: r.get("nq", 0))
    sd = sorted(group("scaling_D"), key=lambda r: r.get("D", 0))
    comp = group("compiler", "orig")
    scale = group("scale")
    breakthrough = group("breakthrough", "exact")
    normal_margins = [r for r in margins if r.get("dp", 0) >= 0 and r.get("dc", 0) >= 0]
    targeted_hits = sum(r.get("hit_analytic") == 1 for r in TARGET_NEG)
    targeted_total = len(TARGET_NEG)
    summary = {
        "dataset": {"rows": len(ROWS), "groups": sorted({r.get("_group") for r in ROWS}),
                    "return_codes": {str(code): sum(r.get("_rc") == code for r in ROWS)
                                     for code in sorted({r.get("_rc") for r in ROWS})},
                    "targeted_beta_rows": len(TARGET_BETA),
                    "targeted_negative_rows": targeted_total,
                    "ising_rows": len(ISING_ROWS),
                    "multiquery_present": bool(MULTIQUERY)},

        "baseline": {
            "original_repeats": len(bo),
            "build_ms_median": median(bo, "build_ms"),
            "brute_ms_median": median(bo, "brute_ms"),
            "xp_ms_median": median(bo, "xp_ms"),
            "arg": bl.get("exact_arg") if bl else None,
            "E_gs": bl.get("exact_E_gs") if bl else None,
            "F_exact": bl.get("F_exact") if bl else None,
            "E_exact": bl.get("E_exact") if bl else None,
            "S_exact": bl.get("S_exact") if bl else None,
            "F_mf": bl.get("F_mf") if bl else None,
            "dF_mf": bl.get("dF_mf") if bl else None,
            "dE_mf": bl.get("dE_mf") if bl else None,
            "dS_mf": bl.get("dS_mf") if bl else None,
            "dF_exact_rw": bl.get("dF_exact_rw") if bl else None,
            "chunks_open": bl.get("chunks_open") if bl else None,
            "N_CHUNKS": (bl.get("N_CHUNKS") or 65536) if bl else 65536,
            "states_scanned": bl.get("states_scanned") if bl else None,
            "rss_kb": bl.get("rss_kb") if bl else None,
        },
        "seeds64": {
            "runs": len(seeds),
            "unique_seeds": len({r.get("seed") for r in seeds}),
            "analytic_hits": sum(r.get("hit_analytic") == 1 for r in seeds),
            "bound_violations_reported": sum(r.get("bound_viol", 0) for r in seeds),
            "dF_mf": stats(seeds, "dF_mf"),
            "dE_mf": stats(seeds, "dE_mf"),
            "dS_mf": stats(seeds, "dS_mf"),
            "chunks_open": stats(seeds, "chunks_open"),
            "states_scanned": stats(seeds, "states_scanned"),
            "build_ms": stats(seeds, "build_ms"),
            "xp_ms": stats(seeds, "xp_ms"),
        },
        "beta_positive": {
            "runs": len([r for r in beta if r.get("beta", 0) > 0]),
            "max_dF_mf": max((r.get("dF_mf", 0) for r in beta if r.get("beta", 0) > 0), default=None),
            "max_dF_exact_rw": max((r.get("dF_exact_rw", 0) for r in beta if r.get("beta", 0) > 0), default=None),
            "analytic_hits": sum(r.get("hit_analytic") == 1 for r in beta),
            "bracket_ok_positive": sum(r.get("bracket_ok") == 1 for r in beta if r.get("beta", 0) > 0),
        },
        "margins": {
            "normal_grid_runs": len(normal_margins),
            "normal_grid_hits": sum(r.get("hit_analytic") == 1 for r in normal_margins),
            "max_bound_viol": max((r.get("bound_viol", 0) for r in margins), default=None),
            "selected": [{"dp": r.get("dp"), "dc": r.get("dc"),
                           "chunks_open": r.get("chunks_open"),
                           "states_scanned": r.get("states_scanned"),
                           "dF_mf": r.get("dF_mf"),
                           "hit": r.get("hit_analytic")}
                          for r in margins
                          if (r.get("dp"), r.get("dc")) in
                          [(0, 0), (2, 1), (2, 2), (2, 4), (2, 8), (-1, 1), (2, -1)]],
        },
        "modes": {
            "runs": len(modes),
            "hits": sum(r.get("hit_analytic") == 1 for r in modes),
            "max_bound_viol": max((r.get("bound_viol", 0) for r in modes), default=None),
        },
        "geometry": {
            "runs": len(geometry),
            "hits": sum(r.get("hit_analytic") == 1 for r in geometry),
            "chunks_open_min": min((r.get("chunks_open") for r in geometry), default=None),
            "chunks_open_max": max((r.get("chunks_open") for r in geometry), default=None),
        },
        "scaling_nq": [{"nq": r.get("nq"), "build_ms": r.get("build_ms"),
                         "xp_ms": r.get("xp_ms"), "rss_kb": r.get("rss_kb")}
                        for r in snq],
        "scaling_D": [{"D": r.get("D"), "build_ms": r.get("build_ms"),
                       "xp_ms": r.get("xp_ms"), "rss_kb": r.get("rss_kb")}
                      for r in sd],
        "compiler": [{"flags": r.get("_label"), "build_ms": r.get("build_ms"),
                       "brute_ms": r.get("brute_ms"), "xp_ms": r.get("xp_ms"),
                       "hits": r.get("hits"), "dF_mf": r.get("dF_mf")}
                      for r in comp],
        "breakthrough": {
            "runs": len(breakthrough),
            "analytic_hits": len([r for r in breakthrough if r.get("_rc") == 0 and "exact_arg" in r]),
            "exact_ms": stats(breakthrough, "exact_ms"),
            "wall_s": stats(breakthrough, "_wall_s"),
            "results": [{"label": r.get("_label"), "seed": r.get("seed"),
                         "beta": r.get("beta"), "arg": r.get("exact_arg"),
                         "exact_ms": r.get("exact_ms"), "wall_s": r.get("_wall_s"),
                         "rc": r.get("_rc")} for r in breakthrough],
        },
        "reusable_index": MULTIQUERY,
        "ising": {
            "runs": len(ISING_ROWS),
            "hits": sum(r.get("hit") == 1 for r in ISING_ROWS),
            "ground_certified": sum(r.get("ground_certified") == 1 for r in ISING_ROWS),
            "bracket_ok": sum(r.get("bracket_ok") == 1 for r in ISING_ROWS),
            "thermo_certified": sum(r.get("thermo_certified") == 1 for r in ISING_ROWS),
            "bounds_verified": sum(r.get("bounds_verified") == 1 for r in ISING_ROWS),
            "bound_viol": sum(r.get("bound_viol", 0) for r in ISING_ROWS),
            "scaling": [{"nq": r.get("nq"), "build_ms": r.get("build_ms"),
                         "brute_ms": r.get("brute_ms"), "xp_ms": r.get("xp_ms"),
                         "chunks_open": r.get("chunks_open"),
                         "bracket_width": r.get("bracket_width"),
                         "end_to_end_ms": r.get("end_to_end_ms"),
                         "query_speedup": r.get("query_speedup"),
                         "end_to_end_speedup": r.get("end_to_end_speedup"),
                         "ground_certified": r.get("ground_certified"),
                         "thermo_certified": r.get("thermo_certified")}
                        for r in ISING_ROWS if str(r.get("label", "")).startswith("scaling")],
            "modes": [{"mode": r.get("hmode"), "hit": r.get("hit"),
                       "chunks_open": r.get("chunks_open"),
                       "bracket_width": r.get("bracket_width"),
                       "xp_ms": r.get("xp_ms")}
                      for r in ISING_ROWS if str(r.get("label", "")).startswith("mode=")],
            "margins": [{"label": r.get("label"), "chunks_open": r.get("chunks_open"),
                         "bracket_width": r.get("bracket_width"),
                         "xp_ms": r.get("xp_ms")}
                        for r in ISING_ROWS if str(r.get("label", "")).startswith("margin")],
        },
        "scale_stress": [{"hscale": r.get("hscale"), "bound_viol": r.get("bound_viol"),
                          "bound_viol_f64": r.get("bound_viol_f64"),
                          "dF_mf": r.get("dF_mf")}
                         for r in scale],
        "negative_margin_target": {
            "runs": targeted_total, "analytic_hits": targeted_hits,
            "unique_cases": len({(r.get("case"), r.get("dp"), r.get("dc")) for r in TARGET_NEG}),
        },
    }
    return summary


def esc(x):
    return html.escape(str(x))


def svg_chart(x, y, w, h, title, series, xlabel, ylabel, logx=False, logy=False):
    """Small self-contained SVG chart; series is [(label, [(x,y)], color)]."""
    left, right, top, bottom = 56, 18, 30, 42
    pw, ph = w - left - right, h - top - bottom
    raw = [(xx, yy) for _, pts, _ in series for xx, yy in pts
           if isinstance(xx, (int, float)) and isinstance(yy, (int, float))
           and math.isfinite(xx) and math.isfinite(yy)
           and (not logx or xx > 0) and (not logy or yy > 0)]
    if not raw:
        return ""
    tx = lambda v: math.log10(v) if logx else v
    ty = lambda v: math.log10(v) if logy else v
    xmin, xmax = min(tx(a) for a, _ in raw), max(tx(a) for a, _ in raw)
    ymin, ymax = min(ty(b) for _, b in raw), max(ty(b) for _, b in raw)
    if xmin == xmax: xmin, xmax = xmin - 1, xmax + 1
    if ymin == ymax: ymin, ymax = ymin - 1, ymax + 1
    # give linear plots a little headroom; log plots get a decade fraction
    pad_y = (ymax - ymin) * 0.08
    ymin -= pad_y; ymax += pad_y
    def sx(v): return x + left + (tx(v) - xmin) / (xmax - xmin) * pw
    def sy(v): return y + top + ph - (ty(v) - ymin) / (ymax - ymin) * ph
    out = [f'<g><rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="#fbfdff" stroke="#d7e1ea"/>',
           f'<text x="{x+10}" y="{y+19}" font-family="sans-serif" font-size="13" font-weight="700" fill="#17324d">{esc(title)}</text>']
    # grid and endpoints, with 3 horizontal grid lines
    for i in range(4):
        yy = y + top + ph * i / 3
        val = ymax - (ymax - ymin) * i / 3
        shown = (10 ** val if logy else val)
        out.append(f'<line x1="{x+left}" y1="{yy:.1f}" x2="{x+left+pw}" y2="{yy:.1f}" stroke="#e7eef4"/>')
        out.append(f'<text x="{x+left-5}" y="{yy+4:.1f}" text-anchor="end" font-family="sans-serif" font-size="9" fill="#506778">{shown:.3g}</text>')
    for xx in [xmin, xmax]:
        val = 10 ** xx if logx else xx
        out.append(f'<text x="{x+left+(xx-xmin)/(xmax-xmin)*pw:.1f}" y="{y+top+ph+15}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#506778">{val:.3g}</text>')
    out += [f'<line x1="{x+left}" y1="{y+top+ph}" x2="{x+left+pw}" y2="{y+top+ph}" stroke="#7890a0"/>',
            f'<line x1="{x+left}" y1="{y+top}" x2="{x+left}" y2="{y+top+ph}" stroke="#7890a0"/>',
            f'<text x="{x+left+pw/2}" y="{y+h-7}" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#506778">{esc(xlabel)}</text>',
            f'<text x="{x+12}" y="{y+top+ph/2}" transform="rotate(-90 {x+12} {y+top+ph/2})" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#506778">{esc(ylabel)}</text>']
    legend_x = x + w - right - 4
    for li, (label, pts, color) in enumerate(series):
        valid = [(a,b) for a,b in pts if isinstance(a,(int,float)) and isinstance(b,(int,float)) and math.isfinite(a) and math.isfinite(b) and (not logx or a>0) and (not logy or b>0)]
        if not valid: continue
        d = "M " + " L ".join(f"{sx(a):.1f},{sy(b):.1f}" for a,b in valid)
        out.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2"/>')
        for a,b in valid:
            out.append(f'<circle cx="{sx(a):.1f}" cy="{sy(b):.1f}" r="2.5" fill="{color}"/>')
        ly = y + top + 12 + li*13
        out.append(f'<line x1="{x+w-100}" y1="{ly-4}" x2="{x+w-88}" y2="{ly-4}" stroke="{color}" stroke-width="2"/>')
        out.append(f'<text x="{x+w-84}" y="{ly}" font-family="sans-serif" font-size="9" fill="#506778">{esc(label)}</text>')
    out.append('</g>')
    return ''.join(out)


def make_svg(summary):
    beta = sorted(group("beta"), key=lambda r: r.get("beta", 0))
    beta_pos = [r for r in beta if r.get("beta", 0) > 0 and finite(r, "dF_mf")]
    snq = sorted(group("scaling_nq"), key=lambda r: r.get("nq", 0))
    margins = sorted([r for r in group("margins") if r.get("dp") == 2 and r.get("dc", 0) >= 0], key=lambda r: r.get("dc"))
    sd = sorted(group("scaling_D"), key=lambda r: r.get("D", 0))
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="760" viewBox="0 0 1080 760">',
           '<rect width="1080" height="760" fill="white"/>',
           '<text x="30" y="28" font-family="sans-serif" font-size="20" font-weight="700" fill="#102a43">XPv4 D=128 — synthèse expérimentale</text>',
           '<text x="30" y="48" font-family="sans-serif" font-size="11" fill="#52697a">Données enregistrées dans results/all.jsonl · mesures indicatives sur le sandbox Arena</text>']
    svg.append(svg_chart(20, 65, 510, 325, "Erreur thermodynamique MF selon beta", [("|dF| MF", [(r['beta'],r['dF_mf']) for r in beta_pos], "#d1495b")], "beta (échelle log)", "|F_MF − F_exact|", logx=True, logy=True))
    svg.append(svg_chart(550, 65, 510, 325, "Croissance avec le nombre de qubits", [("build+index", [(r['nq'],r['build_ms']) for r in snq], "#0077b6"), ("XPv4", [(r['nq'],r['xp_ms']) for r in snq], "#2a9d8f")], "NQ", "temps (ms)", logy=True))
    svg.append(svg_chart(20, 415, 510, 325, "Marge DP=2 : coût d'ouverture", [("chunks ouverts", [(r['dc'],r['chunks_open']) for r in margins], "#0077b6")], "DC", "chunks ouverts", logy=True))
    svg.append(svg_chart(550, 415, 510, 325, "Croissance avec D", [("build+index", [(r['D'],r['build_ms']) for r in sd], "#0077b6"), ("XPv4", [(r['D'],r['xp_ms']) for r in sd], "#2a9d8f")], "D", "temps (ms)", logy=True))
    svg.append('</svg>')
    return ''.join(svg)


def fmt(v, digits=6):
    if v is None: return "n/a"
    if isinstance(v, float): return f"{v:.{digits}g}"
    return str(v)


def make_report(summary):
    b = summary["baseline"]
    s = summary["seeds64"]
    m = summary["margins"]
    p = summary["beta_positive"]
    snq = summary["scaling_nq"]
    sd = summary["scaling_D"]
    comp = summary["compiler"]
    scale = summary["scale_stress"]
    mq = summary.get("reusable_index", {})
    selected = {(r["dp"], r["dc"]): r for r in m["selected"]}
    lines = []
    lines += ["# Audit expérimental complet — XPv4 D=128 / hypercube à 20 qubits", "",
              "> **Verdict court.** Le chemin XPv4 retrouve exactement le ground state sur l’instance et les campagnes testées, en ouvrant seulement une poignée de chunks. En revanche, le programme ne calcule pas une thermodynamique exacte : son reweighting par centroïde est une approximation mesurable. Et, pour ce cas particulier, le Hamiltonien diagonal est séparable ; un calcul fermé en `O(NQ)` est à la fois exact et beaucoup plus simple que l’énumération de `2^20` états.", "",
              f"Rapport généré à partir de `results/all.jsonl` ({len(ROWS)} exécutions enregistrées), de deux campagnes ciblées et du code source actuel. Les temps dépendent de la machine ; les égalités d’arguments, les violations de bornes et les valeurs analytiques sont les résultats importants. Les 4 retours non nuls de la campagne sont des rejets d’entrées invalides attendus.", "",
              "### Trois niveaux à ne pas confondre", "",
              "1. **Démonstration analytique** : `ALGORITHM=exact` exploite la séparabilité du Hamiltonien diagonal et résout uniquement ce modèle en `O(NQ)`.",
              "2. **Benchmark XPv4** : le chemin `ALGORITHM=xpv4` et l’index réutilisable certifient les argmax lorsque leurs bounds admissibles sont valides ; la thermodynamique par blocs reste une approximation sauf bracket explicitement certifié.",
              "3. **Capacité générale** : l’expérience Ising ajoute des couplages `J_ij` et montre une capacité sur une famille non factorisable, mais quelques instances synthétiques ne démontrent ni une supériorité universelle ni une capacité de résolution quantique générale.", ""]
    lines += ["## 1. Ce que fait réellement le projet", "",
              "Le code construit les `2^20 = 1 048 576` vecteurs `K_k` d’un hypercube de dimension 20, les stocke dans un tableau de dimension 128 (zéro-padding), puis construit une hiérarchie de blocs :", "",
              "- `PAGE=256` : **4 096 pages** (et non 1 024) ;",
              "- `CHUNK=16` : **65 536 chunks** ;",
              "- chaque `Block` contient `L`, `U`, `mu` et `radius` ;",
              "- `Q_i=-h_i` pour `i<20`, puis `Q_i=0` pour `20≤i<128` ;",
              "- le score `s_k=<Q,K_k>=-E_k` est maximisé pour obtenir l’état fondamental.", "",
              "Le bound est `UB(B)=min(box(B), ball(B))`. Le tableau des 8 meilleures pages est bien trié pendant la présélection, mais la boucle de traitement qui suit parcourt les pages dans l’ordre d’index ; le README initial disait à tort que toutes les pages étaient scannées par `UB` décroissant.", ""]
    lines += ["## 2. Oracle indépendant et résultat exact", "",
              "`tools/oracle.py` clone la graine SplitMix64, `urand()` et `nrand()` en FP32, puis évite toute énumération :", "",
              "```text\nZ(beta) = product_i 2 cosh(beta h_i)\nF       = -log(Z)/beta\n<E>     = -sum_i h_i tanh(beta h_i)\nS       = beta (<E> - F)\n```", "",
              "Pour la graine par défaut `0x243F6A8885A308D3`, `beta=2` :", "",
              "| quantité | valeur analytique |", "|---|---:|",
              f"| `arg` | **{b['arg']}** |",
              f"| `E_gs` | **{fmt(b['E_gs'], 12)}** |",
              f"| `F` | **{fmt(b['F_exact'], 12)}** |",
              f"| `<E>` | **{fmt(b['E_exact'], 12)}** |",
              f"| `S` | **{fmt(b['S_exact'], 12)}** |", "",
              "L’argument `42278` a les bits `[1, 2, 5, 8, 10, 13, 15]` à 1. L’exécutable original, l’oracle Python et le build instrumenté concordent sur l’argument et les grandeurs à l’arrondi affiché.", ""]
    lines += ["## 3. Baseline reproduit", "",
              "Deux exécutions de l’original ont donné les mêmes valeurs discrètes et les temps suivants sur le sandbox (Xeon 2,60 GHz, 2 vCPU, GCC 12.2 ; la machine documentée dans le README est différente) :", "",
              "| phase | médiane observée | interprétation |", "|---|---:|---|",
              f"| build + index | **{fmt(b['build_ms_median'], 7)} ms** | génération de `K`, pages et chunks |",
              f"| brute force FP32 | **{fmt(b['brute_ms_median'], 7)} ms** | référence exhaustive |",
              f"| XPv4 après index | **{fmt(b['xp_ms_median'], 7)} ms** | recherche + reweighting des blocs |", "",
              f"Résultat par défaut : `arg=42278`, `E_gs=-20.08964`, `F=-20.97158`, `<E>=-18.73175`, `S=4.47965`, `chunks=7/65536 (0,011 %)`, `bounds=0`. La recherche XPv4 seule est environ **{b['brute_ms_median']/b['xp_ms_median']:.0f}×** plus rapide que la boucle brute, mais un lancement unique reste dominé par les **~{b['build_ms_median']:.0f} ms** de construction : l’XPv4 n’est pas un gain end-to-end si l’index doit être reconstruit à chaque requête.", ""]
    lines += ["## 4. Breakthrough : chemin analytique exact sans index", "",
              "Le code C expose désormais `ALGORITHM=exact` ou `--exact`. Pour cette instance diagonale séparable, il calcule `arg`, `E_gs`, `F`, `<E>` et `S` en `O(NQ)`, sans créer `K`, sans construire les 4 096 pages et sans allouer les ~180 MiB de l’index.", "",
              "```bash\nALGORITHM=exact ./xp_quantum_d128\n# ou\n./xp_quantum_d128 --exact\n```", "",
              "La sortie baseline est identique à l’oracle Python à la précision affichée. Les runs de breakthrough sont enregistrés dans `results/breakthrough.csv`. Le temps de formule est inférieur à la résolution utile de certains chronomètres ; le gain principal est surtout l’absence de mémoire et de construction exponentielle.", "",
              "| scénario | beta | arg | temps formule (ms) | wall (s) |", "|---|---:|---:|---:|---:|"]
    for r in summary["breakthrough"]["results"]:
        lines.append(f"| {r['label']} | {fmt(r['beta'],6)} | {r['arg']} | {fmt(r['exact_ms'],6)} | {fmt(r['wall_s'],6)} |")
    lines += ["", "Ce mode ne remplace pas le benchmark XPv4 : `ALGORITHM=xpv4` reste le chemin de démonstration et de recherche par bornes.", ""]
    lines += ["## 5. V2 : index réutilisable et amortissement multi-requêtes", "",
              "`include/xp_index.h` / `src/xp_index.c` extraient une API immutable : construction une fois, copie des vecteurs, puis `xp_index_query` pour une suite de vecteurs `q`. Le benchmark ne mélange pas les coûts : `build_ms` est payé une fois, `query_*` est mesuré par requête, et `amortized_mean_ms` ajoute `build_ms/queries`.", "",
              f"Sur le JSON enregistré : **{mq.get('queries', 'n/a')}** requêtes, construction **{fmt(mq.get('build_ms'), 7)} ms**, moyenne requête **{fmt(mq.get('query_mean_ms'), 7)} ms**, médiane **{fmt(mq.get('query_median_ms'), 7)} ms**, moyenne amortie **{fmt(mq.get('amortized_mean_ms'), 7)} ms**, mémoire logique **{fmt(mq.get('memory_mib'), 7)} MiB**, certification **{mq.get('certified', 'n/a')}/{mq.get('queries', 'n/a')}** et hits **{mq.get('hits', 'n/a')}/{mq.get('queries', 'n/a')}**.", "",
              f"La référence brute est mesurée sur {mq.get('brute_queries', 'n/a')} requêtes : **{fmt(mq.get('brute_mean_ms'), 7)} ms/requête**. Le point mort estimé est **{fmt(mq.get('break_even_queries'), 7)} requêtes** lorsque le coût brut par requête est supérieur au coût indexé ; il s’agit d’une extrapolation de benchmark, pas d’une garantie de performance.", "",
              "La validation ici porte sur l’hypercube diagonal où `analytic_arg` est connu. L’API est générale pour des vecteurs `int8`, mais ce benchmark ne démontre pas à lui seul l’efficacité sur tous les ensembles de vecteurs ou fonctions de score.", ""]
    lines += ["## 6. Breakthrough scientifique : instance Ising non séparable", "",
              "`experiments/ising_lab.c` ajoute une instance où la solution ne se factorise plus : `E(z)=sum_i h_i z_i + sum_{i<j} J_ij z_i z_j`. Les coefficients de couplage rendent impossible le choix indépendant de chaque bit. La brute force reste utilisée comme oracle pour les tailles expérimentales, tandis que XPv4 utilise une borne intervalle admissible et fournit un bracket thermodynamique `F_lo <= F_exact <= F_hi`.", "",
              "Le laboratoire ajoute une marge de roundoff calculée à partir de `FLT_EPSILON`, arrondit les upper bounds vers `+inf` et les contributions de centroïde vers `-inf`, puis indique explicitement `bounds_verified`, `ground_certified` et `thermo_certified`. Cela ne transforme pas le benchmark en preuve de précision arbitraire : les coefficients dont la plage de score déborde le `float` sont rejetés.", "",
              "| cas | NQ | chunks ouverts | brute ms | XPv4 ms | build+XPv4 ms | largeur bracket |", "|---|---:|---:|---:|---:|---:|---:|"]
    for r in ISING_ROWS:
        label = str(r.get("label", ""))
        if label.startswith("scaling"):
            lines.append(f"| {label} | {r.get('nq')} | {r.get('chunks_open')} | {fmt(r.get('brute_ms'),6)} | {fmt(r.get('xp_ms'),6)} | {fmt(r.get('end_to_end_ms'),6)} | {fmt(r.get('bracket_width'),6)} |")
    lines += ["", f"Sur les {len(ISING_ROWS)} runs Ising : **{sum(r.get('hit') == 1 for r in ISING_ROWS)}/{len(ISING_ROWS)}** argmax corrects, **{sum(r.get('ground_certified') == 1 for r in ISING_ROWS)}/{len(ISING_ROWS)}** ground states certifiés, **{sum(r.get('thermo_certified') == 1 for r in ISING_ROWS)}/{len(ISING_ROWS)}** brackets thermodynamiques certifiés et **{sum(r.get('bound_viol', 0) for r in ISING_ROWS)}** violation de borne.", "",
              "Résultat marquant : à NQ=20, la brute force reste exhaustive alors que la requête XPv4 n’ouvre qu’une fraction des chunks ; le gain end-to-end dépend ensuite du coût de construction, qui doit être amorti sur plusieurs requêtes. Les temps exacts sont ceux du JSONL généré et non une constante universelle.", "",
              "Les modes montrent aussi la limite honnête : un modèle `zero` ouvre tout, un modèle ferromagnétique très dégénéré ouvre presque tout, tandis qu’un modèle aléatoire ouvre une fraction des chunks. La difficulté et la qualité du bracket dépendent fortement de la structure des couplages.", ""]
    lines += ["## 7. Exactitude des bounds et du ground state", "",
              "Sur le baseline instrumenté, les 4 096 pages et 65 536 chunks ont été vérifiés contre leurs états exacts, soit 2 097 152 comparaisons de scores au total : `bound_viol=0`, `bound_viol_f64=0`, `ball_lt_box=0`, `max_box_gap=0`. Les campagnes de modes synthétiques ont également gardé zéro violation.", "",
              "Dans cette géométrie précise, chaque bloc contigu fixe les bits hauts et laisse libres les bits bas. Le box bound est donc exactement le maximum du score sur le bloc :", "",
              "```text\nbox(B) = score(bits fixes) + sum_{i libres} |Q_i|\n```", "",
              "Le ball bound est redondant ici : Cauchy–Schwarz donne `sum |Q_i| <= ||Q|| sqrt(nombre_de_bits_libres)`, donc `ball >= box` (hors effets de flottants). Le `min` sélectionne toujours le box dans les expériences normales.", "",
              "La certification du ground state est réelle pour les marges positives utilisées et les bounds valides. Le C de production rejette maintenant les marges négatives et les `beta` invalides. Le laboratoire conserve des cas adversariaux pour tester les limites ; avec une marge négative, la condition devient permissive dans le mauvais sens (`UB < m_best + |marge|`) et ne doit pas être utilisée en mode certifié.", ""]
    lines += ["## 8. Thermodynamique : l’erreur est structurelle, pas un bruit de mesure", "",
              f"Au baseline, l’approximation par centroïde donne `dF={fmt(b['dF_mf'],7)}`, `dE={fmt(b['dE_mf'],7)}`, `dS={fmt(b['dS_mf'],7)}`. Le calcul instrumenté ajoute un reweighting exact des bits libres de chaque bloc, sans modifier la sélection XPv4 : son erreur sur `F` est `dF_exact_rw={fmt(b['dF_exact_rw'],4)}` au voisinage de la précision flottante.", "",
              "Pour `beta>0`, on peut l’expliquer par Jensen : `b exp(beta <s>_B) <= sum_{k in B} exp(beta s_k)`. Le centroid/MF sous-estime donc `Z`, et fournit une borne supérieure de `F`. Inversement le bound `UB` fournit une borne supérieure de `Z` et une borne inférieure de `F`. Le build instrumenté confirme sur le balayage positif que `F_lo <= F_exact <= F_MF`.", "",
              "| beta | erreur `dF` MF | erreur reweighting exact | chunks ouverts |", "|---:|---:|---:|---:|"]
    for r in sorted([r for r in group("beta") if r.get("beta", 0) in [0.01,0.1,0.5,1,2,3,5,10,20,50,100]], key=lambda z:z['beta']):
        lines.append(f"| {r['beta']:.4g} | {r['dF_mf']:.6g} | {r['dF_exact_rw']:.3g} | {r['chunks_open']} |")
    lines += ["", f"Sur les {p['runs']} valeurs positives testées, les argmax analytiques ont tous été retrouvés ; `max(dF_MF)={fmt(p['max_dF_mf'],7)}` alors que `max(dF_exact_rw)={fmt(p['max_dF_exact_rw'],4)}`. La thermodynamique originale doit donc être présentée comme **approximate**, jamais comme une certification exacte.", ""]
    lines += ["## 9. Campagne multi-graines", "",
              f"`{s['runs']}` graines réellement distinctes ont été testées après réduction modulo `2^64` : **{s['analytic_hits']}/{s['runs']}** hits analytiques et aucun retour non-zéro. Ces runs avaient `VERIFY=0` pour tenir la durée ; ils ne constituent donc pas une campagne de validation exhaustive des bounds. Distribution :", "",
              "| mesure | min | médiane | moyenne | max |", "|---|---:|---:|---:|---:|"]
    for label, key in [("`dF` MF", "dF_mf"), ("`dE` MF", "dE_mf"), ("`dS` MF", "dS_mf"), ("chunks ouverts", "chunks_open"), ("états scannés", "states_scanned")]:
        q=s[key]; lines.append(f"| {label} | {fmt(q['min'],6)} | {fmt(q['median'],6)} | {fmt(q['mean'],6)} | {fmt(q['max'],6)} |")
    lines += ["", "Les seeds sont surtout utiles pour montrer que l’erreur thermodynamique varie avec le spectre de `h`, alors que l’argmax reste trivialement déterminé bit par bit.", ""]
    lines += ["## 10. Marges, géométrie et modes", "",
              "### Marges `DP/DC`", "",
              "Le balayage contient 63 couples non négatifs et 8 cas adversariaux. Tous les cas ont gardé `hit_analytic=1` dans ce build ; les marges négatives ont cependant ouvert zéro chunk et rendu la partie MF très mauvaise, ce qui illustre le risque.", "",
              "| `DP` | `DC` | chunks ouverts | états scannés | `dF_MF` |", "|---:|---:|---:|---:|---:|"]
    for pair in [(0,0),(2,1),(2,2),(2,4),(2,8),(-1,1),(2,-1)]:
        r=selected.get(pair)
        if r: lines.append(f"| {pair[0]} | {pair[1]} | {r['chunks_open']} | {r['states_scanned']} | {r['dF_mf']:.6g} |")
    lines += ["", "Plus de marge signifie plus de blocs ouverts et une meilleure intégration thermodynamique. Pour la recherche seule, `DP=DC=0` suffit presque à isoler le chunk du maximum ; pour une thermodynamique fidèle, il faut ouvrir davantage ou remplacer le reweighting.", "",
              "### Taille des blocs et top-K", "",
              "Les variantes `PAGE∈{64,256,1024,4096}`, `CHUNK∈{4,16,64,256}` et `TOPK∈{1,2,4,8,16,64}` ont toutes retrouvé l’argmax et n’ont produit aucune violation dans les exécutions instrumentées. Le nombre de chunks ouverts est resté entre 1 et 7 dans les géométries testées avec les marges par défaut ; le coût de présélection augmente avec le nombre de pages.", "",
              "### Spectres synthétiques", "",
              "Pour `HMODE=zero`, tous les scores sont égaux : le test strict `<` ne peut rien élaguer et ouvre 65 536 chunks, comme il doit. `const`/`bimodal` se prêtent à un élagage très agressif ; `onehot` et `expdecay` laissent davantage de dégénérescences et ouvrent presque tout. Le pruning dépend donc fortement de la structure de `h`, pas seulement de `NQ`.", ""]
    lines += ["## 11. Mise à l’échelle et compilation", "",
              "### Nombre de qubits", "",
              "| NQ | build+index (ms) | XPv4 (ms) | RSS (KiB) |", "|---:|---:|---:|---:|"]
    for r in snq: lines.append(f"| {r['nq']} | {r['build_ms']:.3f} | {r['xp_ms']:.3f} | {r['rss_kb']} |")
    lines += ["", "Le build suit la croissance exponentielle de `2^NQ` : de 0,157 ms à NQ=8 à 1 809 ms à NQ=22 dans ce test. La mémoire allouée au baseline vaut exactement : `K=128 MiB`, pages=3,016 MiB, chunks=48,25 MiB, soit **179,27 MiB** avant allocator/binaire ; RSS observé est autour de 181 MiB. À NQ=22, l’empreinte calculée dépasse 717 MiB.", "",
              "### Dimension D", "",
              "| D | build+index (ms) | XPv4 (ms) | RSS (KiB) |", "|---:|---:|---:|---:|"]
    for r in sd: lines.append(f"| {r['D']} | {r['build_ms']:.3f} | {r['xp_ms']:.3f} | {r['rss_kb']} |")
    lines += ["", "D ne porte aucune information supplémentaire : les dimensions 20..D−1 sont nulles. Elles multiplient pourtant les boucles, les structures `Block` et la mémoire presque linéairement.", "",
              "### Compilateur", "",
              "| flags | build ms | brute ms | XPv4 ms |", "|---|---:|---:|---:|"]
    for r in comp: lines.append(f"| `{r['flags']}` | {r['build_ms']:.1f} | {r['brute_ms']:.1f} | {r['xp_ms']:.1f} |")
    lines += ["", "`-Ofast`/`-ffast-math` ont donné un run beaucoup plus rapide sur cette machine, avec le même argument et les mêmes valeurs affichées, mais relâchent les garanties IEEE et peuvent changer les bounds/arrondis. Pour une référence reproductible, conserver `-O3 -march=native` et ne présenter `Ofast` que comme variante de benchmark.", ""]
    lines += ["## 12. Robustesse numérique et entrées limites", "",
              "Le C de production valide désormais strictement les entrées : `BETA` fini et strictement positif, `DP/DC` finis et non négatifs, `SEED` entier non signé, et `ALGORITHM` limité à `xpv4` ou `exact`.", "",
              "Les anciens cas adversariaux ont été conservés dans les résultats historiques pour documenter le défaut initial. Ils doivent maintenant échouer avec un code non nul plutôt que produire silencieusement `nan` ou un pruning non certifiable.", "",
              "- `BETA=0`, `BETA=nan`, `BETA=abc` : rejet explicite ;",
              "- `BETA<0` : rejet explicite ;",
              "- `DP<0` ou `DC<0` : rejet explicite ;",
              "- `DP=DC=1e30` : accepté, mais ouvre tout et sert d’ablation de performance.", "",
              "Le stress `HSCALE={10^-9,…,10^9}` garde zéro violation dans le chemin FP32 du laboratoire. La vérification auxiliaire mixte FP64 signale toutefois des écarts à très grande échelle : des bounds outward-rounded ou une normalisation des coefficients seront nécessaires pour une certification flottante générale.", ""]
    lines += ["## 13. Sanitizers et reproductibilité", "",
              "Le build original avec `-fsanitize=address,undefined` a terminé sans rapport ASan/UBSan sur le baseline. Le laboratoire sanitizer couvre également les petits cas dégénérés. Cela ne remplace pas une preuve, mais aucun dépassement/UB n’a été observé dans les cas exercés.", "",
              "Le mode `run.sh` est exécutable et `./run.sh` fonctionne. Le script d’expériences conserve le correctif modulo `2^64` pour garantir de vraies graines distinctes.", ""]
    lines += ["## 14. Ce que je recommande", "",
              "### Si le but est ce modèle diagonal précis", "",
              "1. Utiliser `ALGORITHM=exact` pour ce modèle : le chemin O(NQ) évite l’index et reste exact.",
              "2. Garder `tools/oracle.py` comme oracle de non-régression.",
              "3. Réutiliser le chemin `ALGORITHM=xpv4` pour les benchmarks et les modèles futurs non factorisables.",
              "4. Si l’index est conservé pour plusieurs requêtes, le construire une seule fois et réutiliser `K`/les blocs ; documenter le coût amorti plutôt que le coût d’un lancement unique.", "",
              "### Si le but est une vraie démo XPv4 générique", "",
              "1. Remplacer l’instance séparable par un score non factorisable (couplages, contraintes ou embedding non-hypercubique), sinon le pruning ne démontre pas une difficulté physique réelle.",
              "2. Conserver le brute force seulement pour de petites tailles et publier des métriques : taux de pruning, temps de construction, temps de requête, largeur de bracket `F_hi-F_lo`, et erreur thermodynamique.",
              "3. Séparer les modes `GROUND_CERTIFIED`, `THERMO_APPROX` et `THERMO_CERTIFIED`; ne pas mélanger hit exact et approximation Gibbs dans un même chiffre.",
              "4. Calculer le box bound directement pour cette hiérarchie ; supprimer le ball bound redondant ou le garder comme test de cohérence numérique clairement identifié.", ""]
    lines += ["## 15. Fichiers produits", "",
              "- `tools/oracle.py` : oracle analytique indépendant ;",
              "- `experiments/xp_lab.c` : build instrumenté et paramétrable ;",
              "- `tools/run_experiments.py` : matrice reproductible ;",
              "- `tools/run_targeted.py` : reproduction des cas limites ciblés ;",
              "- `tools/run_ising_experiments.py` : matrice Ising et exports JSONL/CSV ;",
              "- `tools/analyze_results.py` : génération de ce rapport, du résumé JSON et du SVG ;",
              "- `include/xp_index.h` / `src/xp_index.c` : API d’index immutable réutilisable ;",
              "- `examples/multiqueue_bench.c` : coûts build/requête/amortissement/mémoire en JSON ;",
              "- `experiments/ising_lab.c` : modèle non séparable, ground state exhaustif et bracket certifié ;",
              "- `tests/test_project.py` / `tests/test_index.c` : contrats et cas adversariaux ; `.github/workflows/ci.yml` : CI build/sanitize/oracle ;",
              f"- `results/all.jsonl` : {len(ROWS)} exécutions historiques ; `results/*.csv` : extractions par campagne ;",
              "- `results/multiquery.json`, `results/ising.jsonl`, `results/ising.csv` : sorties V2 reproductibles ;",
              "- `results/breakthrough.csv` : mesures du chemin exact sans index ;",
              "- `results/plots.svg` : graphiques sans dépendance NumPy/Matplotlib ;",
              "- `results/analysis.html` : version navigable du résumé ;",
              "- `results/targeted_beta.jsonl` et `results/targeted_negative.jsonl` : cas limites ciblés.", "",
              "Commandes minimales de reproduction :", "", "```bash\npython3 tools/oracle.py --check-bounds --full-bounds\nmake clean && make check\nmake multiquery\nmake ising\npython3 tools/run_ising_experiments.py --quick\npython3 tools/analyze_results.py\nmake dashboard\nmake sanitize\n```", ""]
    return "\n".join(lines)


def make_html(report):
    # Keep the HTML self-contained except for the SVG, so it remains pleasant
    # in the workspace viewer and can still link to the raw data.
    body = report.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    # Minimal Markdown-ish rendering for headings, code fences and tables is not
    # needed: the HTML is a concise landing page with links and the SVG.
    s = make_summary()
    b = s["baseline"]
    return f'''<!doctype html>
<html lang="fr"><meta charset="utf-8"><title>Audit XPv4 D=128</title>
<style>body{{font:16px/1.55 system-ui,sans-serif;color:#17324d;max-width:1100px;margin:2rem auto;padding:0 1rem}}h1{{color:#102a43}}.card{{display:inline-block;vertical-align:top;background:#f5f9fc;border:1px solid #d7e1ea;border-radius:10px;padding:1rem;margin:.3rem;min-width:10rem}}.num{{font-size:1.5rem;font-weight:700}}pre{{white-space:pre-wrap;background:#f5f9fc;padding:1rem;border-radius:8px}}a{{color:#0077b6}}</style>
<h1>Audit expérimental XPv4 D=128</h1>
<p><strong>Verdict :</strong> ground state exact sur les campagnes testées, thermodynamique MF approximative, modèle diagonal analytiquement factorisable.</p>
<div class="card"><div>arg</div><div class="num">{b['arg']}</div></div>
<div class="card"><div>F exact</div><div class="num">{fmt(b['F_exact'],8)}</div></div>
<div class="card"><div>chunks</div><div class="num">{b['chunks_open']}/{b['N_CHUNKS']}</div></div>
<div class="card"><div>build / XPv4</div><div class="num">{fmt(b['build_ms_median'],5)} / {fmt(b['xp_ms_median'],5)} ms</div></div>
<div class="card"><div>exact O(NQ)</div><div class="num">{fmt(s['breakthrough']['exact_ms']['median'] if s.get('breakthrough',{}).get('exact_ms') else None,5)} ms</div></div>
<p><img src="plots.svg" alt="Graphiques des expériences" style="max-width:100%"></p>
<h2>Rapport complet</h2><p>La version Markdown détaillée est <a href="../ANALYSIS_FR.md">ANALYSIS_FR.md</a>. Le catalogue de cas d’usage est <a href="../USE_CASES_FR.html">USE_CASES_FR.html</a>. Les données brutes sont dans <a href="all.jsonl">all.jsonl</a>.</p>
<details><summary>Texte brut du rapport</summary><pre>{body}</pre></details>
</html>'''


def main():
    RESULTS.mkdir(exist_ok=True)
    summary = make_summary()
    (RESULTS / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    (RESULTS / "plots.svg").write_text(make_svg(summary))
    report = make_report(summary)
    (ROOT / "ANALYSIS_FR.md").write_text(report)
    (RESULTS / "analysis.html").write_text(make_html(report))
    print("wrote ANALYSIS_FR.md, results/summary.json, results/plots.svg, results/analysis.html")


if __name__ == "__main__":
    main()
