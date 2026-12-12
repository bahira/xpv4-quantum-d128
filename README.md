# XPv4 D=128 on the 20-qubit hypercube lifting

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25120896.svg)](https://doi.org/10.5281/zenodo.25120896)

**Ground-state search and Gibbs thermodynamics over 2^20 Pauli-Z sign vectors at
D = 128**, with page + chunk XPv4 pruning and a brute-force FP32 oracle.

Basis state `k in [0, 2^20)` maps to the hypercube vertex `z_i = (-1)^{k_i}` for
`i < 20` (padded with zeros to D = 128), so `K_k` is a `±1` vertex. For a diagonal
Hamiltonian `H = sum_i h_i Z_i` the energy is `E_k = sum_i h_i z_i`, and
maximizing `<Q, K_k>` with `Q_i = -h_i` is minimizing `E_k` (the ground state).
The Gibbs average at inverse temperature `beta` is also computed
(`F`, `<E>`, `S`).
