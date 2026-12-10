# XPv4 D=128 on the 20-qubit hypercube lifting

**Ground-state search and Gibbs thermodynamics over 2^20 Pauli-Z sign vectors at
D = 128**, with page + chunk XPv4 pruning and a brute-force FP32 oracle.

Basis state `k in [0, 2^20)` maps to the hypercube vertex `z_i = (-1)^{k_i}` for
`i < 20` (padded with zeros to D = 128), so `K_k` is a `±1` vertex. For a diagonal
Hamiltonian `H = sum_i h_i Z_i` the energy is `E_k = sum_i h_i z_i`, and
maximizing `<Q, K_k>` with `Q_i = -h_i` is minimizing `E_k` (the ground state).
The Gibbs average at inverse temperature `beta` is also computed
(`F`, `<E>`, `S`).

Each block stores the box `[L, U]`, the centroid `mu` and the exact radius `R`,
and is pruned with the exact dual bound

```
UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
```

both provably `>= max_k <Q,K_k>`. The top 8 pages by `UB` seed the initial exact incumbent. The subsequent
page loop is then traversed in index order (it is not a global decreasing-`UB`
scan), and a page/chunk is skipped once `UB <` the best exact score minus a
non-negative margin. For the current hypercube layout, the box bound is the
exact maximum of each block, so the returned ground state matches the brute
force result.

## Measured on this machine (i7-7660U, 2 cores, WSL Ubuntu, gcc 13.3)

`BETA=2 DP=2 DC=1`:

```
Build+index: 1190.3 ms (D=128, n=20 qubits, N=1048576, beta=2.00)
Brute force FP32: 384.8 ms  arg=42278 E_gs=-20.08964 | F=-20.97158 <E>=-18.73175 S=4.47965
XPv4: 2.7 ms | hits=1/1 (arg=42278) | dF=0.314970 dE=0.782572 dS=2.195084 | chunks 7/65536 (0.011%) | bounds 0 viol
exit 0
```

- **Ground state exact**: `hits=1/1`, the XPv4 argmin `42278` equals the
  exhaustive one, `E_gs = -20.08964`.
- **Pruning**: 7 chunk-openings of 65,536 (0.011%), 2.7 ms vs 384.8 ms brute.
- **0 bound violations** over the 4,096 pages and 65,536 chunks.
- **Thermodynamics are approximate**: `dF=0.315`, `dE=0.783`, `dS=2.195`. Pruned
  blocks contribute through their centroid `mu` (a mean-field estimate), so the
  Gibbs sums are not exact. Only the ground state is certified by the XPv4
  pruning path; for this particular diagonal Hamiltonian, an independent
  factorised closed-form oracle computes the thermodynamics exactly (see
  `ANALYSIS_FR.md`).

## Honest limits

- The bounds are exact FP32 real arithmetic over the `±1` vertices (the XPv4
  algebra, not the int8 quantized production kernel).
- The ground-state stop rule is exact given a valid bound; the Gibbs
  reweighting of pruned blocks uses the block centroid, not every state.
- One synthetic instance (random diagonal Hamiltonian from a Gaussian). It is
  not a claim about a specific molecule or hardware device.
- The zero-padding to D = 128 means dimensions 20..127 carry no information;
  they only exercise the fixed D = 128 layout.

## Build and run

Linux or WSL (POSIX):

```bash
make
./xp_quantum_d128              # XPv4 benchmark, BETA=2
BETA=5 ./xp_quantum_d128

# exact fast path for this separable diagonal model:
./xp_quantum_d128 --exact
ALGORITHM=exact ./xp_quantum_d128
```

The exact path computes the ground state and Gibbs thermodynamics in `O(NQ)`
without building the ~180 MiB XPv4 index. On the benchmark machine its formula
phase is about `0.018 ms` and returns the same `arg=42278`, `F`, `<E>` and `S`
as the independent Python oracle. The default XPv4 path remains available for
pruning experiments and non-separable instances.

## V2 experimental engine

V2 extracts a reusable immutable index in [`include/xp_index.h`](include/xp_index.h)
and [`src/xp_index.c`](src/xp_index.c). `xp_index_build` copies an `int8` vector
set once; `xp_index_query` can then be called repeatedly with new finite `float`
queries. The API returns the argmax, pruning counters, query time and a
certification flag. Page/chunk box and ball bounds are outward-rounded, and
negative margins, NaNs and unrepresentable query magnitudes are rejected rather
than silently treated as certified.

The multi-query benchmark keeps the costs separate and writes JSON to
`results/multiquery.json`:

```bash
make multiquery
# build_ms, query_mean_ms, query_median_ms, amortized_mean_ms,
# brute_mean_ms, break_even_queries, memory_bytes, hits, certified
```

A current sandbox run uses 1,048,576 vectors, 64 queries and reports 64/64 exact
hits and certifications. The index construction is paid once; the reported
break-even is only an estimate from the four brute-force reference queries.
The benchmark uses the diagonal hypercube, so it does **not** establish general
performance for arbitrary vector sets or non-separable scores.

The Ising laboratory is the non-factorisable experiment:

```bash
make ising
python3 tools/run_ising_experiments.py       # JSONL + CSV campaign
python3 tools/run_ising_experiments.py --quick
```

It evaluates
`E(z) = sum_i h_i z_i + sum_{i<j} J_ij z_i z_j`, with random fields and pair
couplings. Brute force is retained as an exhaustive oracle for the experimental
sizes; XPv4 uses an admissible interval bound. The output separates `hit`,
`ground_certified`, `F_lo <= F_exact <= F_hi`, `thermo_certified`, bound
violations, construction time and query time. The campaign currently validates
15/15 synthetic runs, including NQ=20, with zero reported bound violations.
This is evidence for this laboratory family, not a proof of universal
scalability or a claim about a quantum device.

Generate the local, dependency-free dashboard after the campaign:

```bash
python3 tools/analyze_results.py
make dashboard
# open results/dashboard.html
```

The dashboard embeds the recorded JSON and distinguishes the analytical exact
path, the XPv4 benchmark and the unproven general capability. `make sanitize`
now covers the production solver, the reusable index contract test and a small
Ising laboratory build. `make check` also runs adversarial API/input tests.

Useful checks:

```bash
make check
make sanitize
python3 tools/oracle.py --check-bounds --full-bounds
python3 tools/run_targeted.py
```

or `./run.sh` / `make run`. Inputs are validated: `BETA` must be finite and
strictly positive; `DP` and `DC` must be finite and non-negative. The full
French audit and reproducible experiment matrix are in
[`ANALYSIS_FR.md`](ANALYSIS_FR.md). The practical use-case catalogue is in
[`USE_CASES_FR.md`](USE_CASES_FR.md) (with a visual version in
[`USE_CASES_FR.html`](USE_CASES_FR.html)); raw JSONL/CSV/SVG artifacts are under
`results/`.

## License

MIT.
