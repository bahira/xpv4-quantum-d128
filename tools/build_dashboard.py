#!/usr/bin/env python3
"""Build the dependency-free V2/V3 dashboard into results/dashboard.html and docs/index.html."""
from __future__ import annotations

import html
import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"


def read_jsonl(path: Path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def num(value, digits=3):
    if value is None:
        return "—"
    if isinstance(value, (int, float)):
        return f"{value:.{digits}g}"
    return html.escape(str(value))


def main():
    summary = json.loads((RESULTS / "summary.json").read_text())
    ising = read_jsonl(RESULTS / "ising.jsonl")
    multi = json.loads((RESULTS / "multiquery.json").read_text()) if (RESULTS / "multiquery.json").exists() else {}
    zm = json.loads((RESULTS / "ising_zeromat.json").read_text()) if (RESULTS / "ising_zeromat.json").exists() else {}
    payload = json.dumps({"summary": summary, "ising": ising, "multiquery": multi, "zeromat": zm},
                         ensure_ascii=False, separators=(",", ":"))
    html_text = f'''<!doctype html>
<html lang="fr">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>XPv4 Quantum D=128 — V2/V3 Dashboard</title>
<style>
:root {{ color-scheme: light; --ink:#142b40; --muted:#5b7182; --line:#d9e3eb; --blue:#0077b6; --green:#2a9d8f; --orange:#e76f51; --paper:#f7fafc; }}
* {{ box-sizing:border-box }} body {{ margin:0; background:#eef3f7; color:var(--ink); font:15px/1.45 system-ui,-apple-system,Segoe UI,sans-serif }}
main {{ max-width:1240px; margin:auto; padding:28px 20px 48px }} h1 {{ margin:0 0 4px; font-size:clamp(1.6rem,3vw,2.4rem) }} h2 {{ margin:30px 0 12px; font-size:1.25rem }}
.subtitle {{ color:var(--muted); margin:0 0 22px }} .grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(175px,1fr)); gap:12px }}
.card {{ background:white; border:1px solid var(--line); border-radius:12px; padding:15px; box-shadow:0 2px 7px #183b5310 }}
.card .label {{ color:var(--muted); font-size:.83rem }} .card .value {{ font-weight:750; font-size:1.45rem; margin-top:4px }}
.panel {{ background:white; border:1px solid var(--line); border-radius:12px; padding:16px; overflow:auto }} table {{ width:100%; border-collapse:collapse; white-space:nowrap }} th,td {{ padding:8px 10px; border-bottom:1px solid #edf1f4; text-align:right }} th:first-child,td:first-child {{ text-align:left }} th {{ color:var(--muted); font-weight:650; font-size:.82rem }}
.charts {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(340px,1fr)); gap:14px }} canvas {{ width:100%; height:240px; display:block }} .badge {{ display:inline-block; padding:3px 8px; border-radius:999px; font-size:.8rem; background:#e6f5f2; color:#14685f }} .warn {{ background:#fff0e8; color:#a84527 }}
nav a {{ margin-right:12px; font-weight:600; text-decoration:none }}
small,footer {{ color:var(--muted) }} code {{ background:var(--paper); padding:2px 4px; border-radius:4px }} a {{ color:var(--blue) }}
</style></head>
<body><main>
<h1>XPv4 Quantum D=128 — V2/V3 Dashboard</h1>
<p class="subtitle">Index réutilisable C11, Ising non séparable, Branch-and-Bound zéro-matérialisation (<code>O(NQ)</code> RAM) et <code>THERMO_CERTIFIED(ε)</code>. Zéro dépendance réseau.</p>
<nav style="margin-bottom:18px">
  <a href="analysis.html">Rapport d'analyse</a>
  <a href="plots.svg">Graphiques SVG</a>
  <a href="USE_CASES_FR.html">Cas d'usage</a>
  <a href="https://github.com/bahira/xpv4-quantum-d128">GitHub</a>
  <a href="https://github.com/bahira/xpv4-quantum-d128/blob/main/LICENSE-COMMERCIAL.md">Dual-License (AGPL-3.0 / Commercial)</a>
</nav>
<section class="grid" id="cards"></section>
<h2>Positionnement expérimental</h2>
<div class="panel"><p><span class="badge">Démonstration analytique</span> Le chemin <code>ALGORITHM=exact</code> est exact en O(NQ) pour le Hamiltonien diagonal séparable.</p>
<p><span class="badge">Benchmark XPv4 V2</span> L’index réutilisable certifie les argmax lorsque les bounds sont admissibles et mesure séparément construction, requête, mémoire et amortissement.</p>
<p><span class="badge">V3 Zéro-Matérialisation + THERMO_CERTIFIED(ε)</span> <code>experiments/ising_zero_mat.c</code> explore l'arbre de préfixes sans allouer <code>K</code> (RAM <code>O(NQ)</code> pour l'état fondamental) et raffine <code>F_lo ≤ F ≤ F_hi</code> jusqu'à la tolérance <code>ε</code>.</p>
<p><span class="badge warn">Limites honnêtes</span> Les modèles dégénérés (<code>ferro</code>, <code>zero</code>) ouvrent presque tout l'arbre ; des instances Ising synthétiques ne prouvent ni supériorité universelle ni avantage quantique général.</p></div>
<h2>V3 Ising Zéro-Matérialisation &amp; <code>THERMO_CERTIFIED(ε)</code></h2>
<div class="panel"><table id="zm-table"><thead><tr><th>Instance</th><th>NQ</th><th>États</th><th>Ground ms</th><th>Brute ms</th><th>Speedup</th><th>Élagué</th><th>Bracket (ε)</th><th>Thermo ms</th><th>RAM pic</th><th>Cert.</th></tr></thead><tbody></tbody></table></div>
<h2>Courbes Ising V2 (<code>ising_lab.c</code>)</h2><div class="charts"><div class="panel"><canvas id="time"></canvas><small>Brute force et requête XPv4 selon NQ (construction exclue de la requête).</small></div><div class="panel"><canvas id="prune"></canvas><small>Chunks ouverts et largeur du bracket thermodynamique.</small></div></div>
<h2>Scaling Ising V2</h2><div class="panel"><table id="ising-table"><thead><tr><th>Cas</th><th>NQ</th><th>Build ms</th><th>Brute ms</th><th>XPv4 ms</th><th>Build+XPv4</th><th>Chunks ouverts</th><th>Bracket</th><th>Cert.</th></tr></thead><tbody></tbody></table></div>
<h2>Index réutilisable</h2><div class="panel"><table id="multi-table"><thead><tr><th>Mesure</th><th>Valeur</th><th>Interprétation</th></tr></thead><tbody></tbody></table></div>
<footer style="margin-top:24px">Sources : <a href="https://github.com/bahira/xpv4-quantum-d128/blob/main/ANALYSIS_FR.md">ANALYSIS_FR.md</a>, <a href="summary.json">summary.json</a>, <a href="ising.jsonl">ising.jsonl</a>, <a href="multiquery.json">multiquery.json</a>, <a href="ising_zeromat.json">ising_zeromat.json</a>. Dual-license <code>AGPL-3.0-only</code> / Commercial (<a href="mailto:romain@levier-ia.fr">romain@levier-ia.fr</a>). Généré par <code>python3 tools/build_dashboard.py</code>.</footer>
</main>
<script>
const DATA = {payload};
const S = DATA.summary || {{}}; const I = DATA.ising || []; const M = DATA.multiquery || {{}}; const ZM = DATA.zeromat || {{}};
const esc = x => String(x ?? '—');
function addCard(label, value) {{ const d=document.createElement('div'); d.className='card'; d.innerHTML=`<div class="label">${{label}}</div><div class="value">${{value}}</div>`; document.querySelector('#cards').appendChild(d); }}
const is = S.ising || {{}};
addCard('Ground states Ising V2', `${{is.ground_certified ?? 0}}/${{is.runs ?? 0}}`);
addCard('Brackets thermo V2', `${{is.thermo_certified ?? 0}}/${{is.runs ?? 0}}`);
if (ZM.nq20) addCard('V3 NQ=20 speedup', `${{ZM.nq20.speedup_ground ?? '—'}}×`);
if (ZM.nq24) addCard('V3 NQ=24 élagué', `${{((ZM.nq24.pruned_fraction ?? 0)*100).toFixed(4)}}%`);
addCard('Requête médiane index (ms)', esc(M.query_median_ms));
addCard('Violations de bounds', esc(is.bound_viol ?? 0));
function cell(v) {{ const td=document.createElement('td'); td.textContent=esc(v); return td; }}
const ztb=document.querySelector('#zm-table tbody');
Object.entries(ZM).forEach(([k,r])=>{{
  const states = (2 ** r.nq).toLocaleString('en-US');
  const tr=document.createElement('tr');
  [k + ' (' + r.mode + ')', r.nq, states, r.ground_ms, r.brute_ms ?? '—', r.speedup_ground ? r.speedup_ground + '×' : '—', ((r.pruned_fraction ?? 0)*100).toFixed(4)+'%', `${{r.bracket_width}} (≤${{r.eps}})`, r.thermo_ms, `${{((r.peak_ram_bytes ?? 0)/1024).toFixed(1)}} KiB`, (r.ground_certified && r.thermo_certified && r.target_met ? 'PASS' : 'PART')].forEach(v=>tr.appendChild(cell(v)));
  ztb.appendChild(tr);
}});
const tbody=document.querySelector('#ising-table tbody'); I.filter(r=>String(r.label||'').startsWith('scaling')).forEach(r=>{{ const tr=document.createElement('tr'); [r.label,r.nq,r.build_ms,r.brute_ms,r.xp_ms,r.end_to_end_ms,r.chunks_open,r.bracket_width,(r.ground_certified?'yes':'no')].forEach(v=>tr.appendChild(cell(v))); tbody.appendChild(tr); }});
const mt=document.querySelector('#multi-table tbody'); [['Build',M.build_ms,'pay once'],['Query mean',M.query_mean_ms,'per query'],['Query median',M.query_median_ms,'per query'],['Amortized mean',M.amortized_mean_ms,'build/queries + query'],['Brute mean',M.brute_mean_ms,'sample of brute force'],['Break-even queries',M.break_even_queries,'estimate'],['Memory',`${{M.memory_mib ?? '—'}} MiB`,'logical owned bytes'],['Certified',`${{M.certified ?? 0}}/${{M.queries ?? 0}}`,'certified queries']].forEach(row=>{{ const tr=document.createElement('tr'); row.forEach(v=>tr.appendChild(cell(v))); mt.appendChild(tr); }});
function chart(canvasId, series, xLabel, yLabel) {{ const c=document.getElementById(canvasId), dpr=window.devicePixelRatio||1, w=c.clientWidth||520,h=240; c.width=w*dpr;c.height=h*dpr; const x=c.getContext('2d');x.scale(dpr,dpr);x.clearRect(0,0,w,h); const L=48,R=15,T=22,B=35,pw=w-L-R,ph=h-T-B; const pts=series.flatMap(s=>s.points); const xs=pts.map(p=>p[0]),ys=pts.map(p=>p[1]).filter(v=>Number.isFinite(v)&&v>=0); if(!xs.length||!ys.length)return; const xmin=Math.min(...xs),xmax=Math.max(...xs)||xmin+1,ymin=0,ymax=Math.max(...ys)||1; const sx=v=>L+(v-xmin)/(xmax-xmin)*pw,sy=v=>T+ph-(v-ymin)/(ymax-ymin)*ph; x.font='11px system-ui';x.fillStyle='#5b7182';x.strokeStyle='#e6edf2';for(let i=0;i<4;i++){{let yy=T+ph*i/3;x.beginPath();x.moveTo(L,yy);x.lineTo(L+pw,yy);x.stroke();x.fillText((ymax-(ymax-ymin)*i/3).toPrecision(3),3,yy+4);}}x.strokeStyle='#748b9a';x.beginPath();x.moveTo(L,T);x.lineTo(L,T+ph);x.lineTo(L+pw,T+ph);x.stroke();x.fillText(xLabel,L+pw/2-20,h-8);x.save();x.translate(13,T+ph/2);x.rotate(-Math.PI/2);x.fillText(yLabel,0,0);x.restore();series.forEach(s=>{{x.strokeStyle=s.color;x.fillStyle=s.color;x.lineWidth=2;x.beginPath();s.points.forEach((p,i)=>{{if(i)x.lineTo(sx(p[0]),sy(p[1]));else x.moveTo(sx(p[0]),sy(p[1]));}});x.stroke();s.points.forEach(p=>{{x.beginPath();x.arc(sx(p[0]),sy(p[1]),3,0,Math.PI*2);x.fill();}});}}); let ly=14;series.forEach(s=>{{x.fillStyle=s.color;x.fillRect(w-145,ly-8,12,2);x.fillText(s.name,w-128,ly);ly+=14;}}); }}
const scale=I.filter(r=>String(r.label||'').startsWith('scaling')).sort((a,b)=>a.nq-b.nq); chart('time',[{{name:'brute ms',color:'#e76f51',points:scale.map(r=>[r.nq,r.brute_ms])}},{{name:'XPv4 ms',color:'#0077b6',points:scale.map(r=>[r.nq,r.xp_ms])}}],'NQ','ms'); chart('prune',[{{name:'chunks ouverts',color:'#2a9d8f',points:scale.map(r=>[r.nq,r.chunks_open])}},{{name:'largeur bracket',color:'#e9c46a',points:scale.map(r=>[r.nq,r.bracket_width])}}],'NQ','mesure');
window.addEventListener('resize',()=>{{chart('time',[{{name:'brute ms',color:'#e76f51',points:scale.map(r=>[r.nq,r.brute_ms])}},{{name:'XPv4 ms',color:'#0077b6',points:scale.map(r=>[r.nq,r.xp_ms])}}],'NQ','ms');chart('prune',[{{name:'chunks ouverts',color:'#2a9d8f',points:scale.map(r=>[r.nq,r.chunks_open])}},{{name:'largeur bracket',color:'#e9c46a',points:scale.map(r=>[r.nq,r.bracket_width])}}],'NQ','mesure');}});
</script></body></html>'''
    (RESULTS / "dashboard.html").write_text(html_text)
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / ".nojekyll").write_text("\n")
    (DOCS / "index.html").write_text(html_text)
    for name in ("plots.svg", "analysis.html", "summary.json", "ising.jsonl",
                 "multiquery.json", "ising_zeromat.json"):
        src = RESULTS / name
        if src.exists():
            shutil.copy2(src, DOCS / name)
    use_cases = ROOT / "USE_CASES_FR.html"
    if use_cases.exists():
        shutil.copy2(use_cases, DOCS / "USE_CASES_FR.html")
    print("wrote results/dashboard.html and docs/index.html")


if __name__ == "__main__":
    main()
