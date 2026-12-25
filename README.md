# `xpv4-quantum-d128`

**Certified Hypercube Pruning, Reusable C11 Index, Zero-Materialization Ising Branch-and-Bound & `THERMO_CERTIFIED(ε)` Free-Energy Brackets**

[![CI](https://github.com/bahira/xpv4-quantum-d128/actions/workflows/ci.yml/badge.svg)](https://github.com/bahira/xpv4-quantum-d128/actions/workflows/ci.yml)
[![Shift-Left Gate](https://github.com/bahira/xpv4-quantum-d128/actions/workflows/shift-left.yml/badge.svg)](https://github.com/bahira/xpv4-quantum-d128/actions/workflows/shift-left.yml)
[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-Live%20Dashboard-1f6feb?logo=github)](https://bahira.github.io/xpv4-quantum-d128/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25120896.svg)](https://doi.org/10.5281/zenodo.25120896)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**[Live Dashboard](https://bahira.github.io/xpv4-quantum-d128/)** · **[Analysis Audit (`ANALYSIS_FR.md`)](ANALYSIS_FR.md)** · **[Use Cases (`USE_CASES_FR.md`)](USE_CASES_FR.md)** · **[Commercial License](LICENSE-COMMERCIAL.md)**

---

Pure portable C11 (`-lm` only, zero architecture-specific intrinsics, verified on `x86_64` and `aarch64` with ASan/UBSan).

## Four Layers

| Layer | Implementation | Role |
| :--- | :--- | :--- |
| **1. Diagonal `2^20` Hypercube** | [`xp_quantum_d128.c`](xp_quantum_d128.c) | Original page/chunk XPv4 benchmark + analytical `O(NQ)` exact path (`--exact`, zero index) |
| **2. V2 Reusable C11 Index** | [`include/xp_index.h`](include/xp_index.h), [`src/xp_index.c`](src/xp_index.c) | Immutable build-once, query-many index measuring build/query/amortized costs separately |
| **3. V2 Non-Separable Ising** | [`experiments/ising_lab.c`](experiments/ising_lab.c) | Pair couplings `J_ij` (non-factorizable) with admissible interval bounds & thermodynamic brackets |
| **4. V3 Zero-Materialization B&B** | [`experiments/ising_zero_mat.c`](experiments/ising_zero_mat.c) | **`O(NQ)` RAM** DFS ground-state search (`GROUND_CERTIFIED`) + max-heap Edmundson-Madansky **`THERMO_CERTIFIED(ε)`** free-energy refinement |
| **5. `J-52` `SHARP-P` Exact DOS** | [`experiments/sharp_p_dos.c`](experiments/sharp_p_dos.c) | Row-chunked exact integer histogram `g(E)` (`E_q = 4E`, `O(2^nA + E_range)` RAM) → `Z(β)`, `F`, `<E>`, `S`, `Cv`, `Ω_GS` in one pass |

## Measured Results

### V3 Zero-Materialization Ising (`make ising-zeromat`, `-O3 -Wall -Wextra -Werror`)

Measured locally on Linux x86_64 (`SEED=0x243F6A8885A308D3`, `BETA=2`, `HMODE=random`):

| Instance | States | `ground_ms` | `brute_ms` | Ground Speedup | Pruned | Free-Energy Bracket (`ε`) | `thermo_ms` | Peak Heap RAM | Verified |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`NQ=20`** | `1,048,576` | **`0.2289 ms`** | `734.81 ms` | **`3,209.47×`** | **`99.9847%`** (`575` nodes) | **`0.00999`** (`≤ 0.01`) | **`8.26 ms`** | **`90.7 KiB`** | `hit=1`, `bracket_ok=1`, `bound_viol=0` |
| **`NQ=24`** | `16,777,216` | **`0.2332 ms`** | *(unrun)* | — | **`99.9992%`** (`1,427` nodes) | **`0.04998`** (`≤ 0.05`) | **`11.03 ms`** | **`269.5 KiB`** | `ground_certified=1`, `thermo_certified=1`, `target_met=1` |

*Compare `V2` `ising_lab.c` (`NQ=18`, `make ising`):* `xp_ms=19.02 ms` vs `brute_ms=129.89 ms` (`6.83×` query), bracket width **`2.6008`**. V3 tightens the certified bracket by **`>260×`** (`0.00999`) while cutting ground-state RAM from `O(2^NQ)` to `O(NQ)`.

### V2 Reusable Multi-Query Index (`make multiquery`, `64` queries, `2^20` states)

| Build ms | Query Mean | Query Median | Brute Mean | Break-Even Queries | Logical RAM | Certified / Hits |
| ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `179.71 ms` | `0.596 ms` | **`0.560 ms`** | `23.95 ms` | **`7.69`** | `30.63 MiB` | **`64/64`** |

### Diagonal Hypercube (`./xp_quantum_d128 --exact`, `tools/oracle.py`)

For the separable diagonal Hamiltonian $H = \sum_i h_i Z_i$, `--exact` solves `arg=42278`, `E_gs=-20.0896379054`, `F=-20.9715788007`, `<E>=-18.7317523408`, `S=4.47965291982` in closed form (`O(NQ)`, `0.144 ms` under ASan, no index allocation).

## Quickstart

```bash
make check          # oracle, XPv4 baseline, --exact, xp_index, ising_lab, ising_zero_mat (all 4 modes + invalid inputs), sharp_p_dos
make sanitize       # ASan + UBSan (detect_leaks=1, halt_on_error=1) across all 5 binaries
make multiquery     # writes results/multiquery.json
make ising          # writes results/ising_single.json
make ising-zeromat  # writes results/ising_zeromat.json (NQ=20 verified + NQ=24 zero-mat)
make sharp-p        # writes results/sharp_p_dos.json (NHALF=10, 2^20 states, VERIFY=1)
make dashboard      # regenerates results/dashboard.html + docs/index.html (GitHub Pages)
```

## Honest Limits

- **Separable vs coupled models:** The original diagonal `2^20` Hamiltonian is trivially solvable in `O(NQ)` via `--exact`; use `ising_lab.c` / `ising_zero_mat.c` for non-separable pair-coupling benchmarks.
- **Structure-dependent pruning:** On degenerate or flat models (`HMODE=ferro` / `HMODE=zero`, `NQ=20`), `ising_zero_mat` prunes `0.00%–0.10%` of the tree (`~335–342 ms` vs `~710 ms` brute force, `~2.1×` — still exact and certified).
- **Synthetic scope:** Results on synthetic Ising instances do not claim universal optimization speedup or general quantum simulation advantage. Full audit in [`ANALYSIS_FR.md`](ANALYSIS_FR.md).

## DGX Spark CUDA (`HYBRID-C2C-QUANTUM-36` on `GB10 sm_121`)

Zero-dependency Grace↔Blackwell `cudaMallocManaged` hybrid Branch-and-Bound Ising solver (`cuda/hybrid_c2c_quantum.cu`, 1 block/frontier node down to `SWEEP_REM=10`, brute-force exact check on `NQ=16` + benchmarks `NQ=24` and `NQ=28`):

```bash
git pull && bash cuda/dgx_spark_bench.sh
```

CI compiles with real `nvcc` (`nvidia/cuda:12.4.0-devel-ubuntu22.04`) across `sm_80`, `sm_90`, and PTX `compute_90` (`.github/workflows/cuda-compile.yml`).

## Licensing (`MIT`) & Optional Commercial Services

| Option | Use Case | Terms |
| :--- | :--- | :--- |
| **Open Source (`MIT`)** | Research, evaluation, open-source, proprietary, and SaaS | Free and permissive under the **MIT License** — see [`LICENSE`](LICENSE) |
| **Commercial Services (optional)** | Bespoke solver integration, audits, and SLA support | Express Audit `€99` or custom agreement — see [`LICENSE-COMMERCIAL.md`](LICENSE-COMMERCIAL.md) |

Contact: **`romain@levier-ia.fr`** · Portal: **[ko-fi.com/bahira](https://ko-fi.com/bahira)**
