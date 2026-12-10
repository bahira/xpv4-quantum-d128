#!/usr/bin/env python3
"""Independent analytic oracle for xp_quantum_d128 (Python stdlib only).

Reproduces the C program's deterministic Gaussian instance from splitmix64,
then computes the EXACT ground state and EXACT Gibbs thermodynamics in closed
form for the diagonal Hamiltonian  H = sum_i h_i Z_i :

    Z(beta)   = sum_k exp(-beta E_k) = prod_i 2 cosh(beta h_i)
    F(beta)   = -log Z / beta
    <E>(beta) = -sum_i h_i tanh(beta h_i)
    S(beta)   = beta (<E> - F)

No 2^20 enumeration is needed: the Hamiltonian is diagonal, so the partition
function factorises. This file also checks the structure of the XPv4 bound
(box bound == exact block maximum, and ball bound >= box bound).

Usage:  python3 tools/oracle.py [--seed N] [--nq N] [--beta B] [--json]
        python3 tools/oracle.py --check-bounds --full-bounds
"""
import argparse
import json
import math
import struct

MASK64 = (1 << 64) - 1
DEFAULT_SEED = 0x243F6A8885A308D3


def f32(x):
    """Round a Python double to IEEE binary32 (the C `float` type)."""
    return struct.unpack("<f", struct.pack("<f", float(x)))[0]


class SplitMix64:
    """Bit-exact clone of xs()/urand()/nrand() in xp_quantum_d128.c."""

    def __init__(self, seed=DEFAULT_SEED):
        self.state = seed & MASK64

    def next_u64(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return (z ^ (z >> 31)) & MASK64

    def urand(self):
        return f32((self.next_u64() >> 40) * (1.0 / 16777216.0))

    def nrand(self):
        u = self.urand()
        if u < 1e-7:
            u = 1e-7
        # Emulate sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()).
        log_u = f32(math.log(u))
        x = f32(f32(-2.0) * log_u)
        a = f32(math.sqrt(x))
        ang = f32(f32(6.283185307) * self.urand())
        b = f32(math.cos(ang))
        return f32(a * b)


def log2cosh(x):
    """log(2 cosh x), overflow-free."""
    ax = abs(x)
    return ax + math.log1p(math.exp(-2.0 * ax))


def entropy_term(x):
    """Stable contribution log(2 cosh x) - x tanh(x)."""
    ax = abs(x)
    y = math.exp(-2.0 * ax)
    return math.log1p(y) + (2.0 * ax * y) / (1.0 + y)


def make_instance(nq=20, seed=DEFAULT_SEED):
    rng = SplitMix64(seed)
    h = [rng.nrand() for _ in range(nq)]
    q = [f32(-x) for x in h]
    # Qn = sqrt(dot128(Q,Q)) with the same sequential FP32 accumulation as C.
    acc = 0.0
    for x in q:
        acc = f32(acc + f32(x * x))
    qn = f32(math.sqrt(acc))
    return h, q, qn


def score(k, q):
    """s = <Q,K_k> = -E_k, with z_i = +1 for bit 0, -1 for bit 1."""
    return sum(q[i] * (1.0 if ((k >> i) & 1) == 0 else -1.0)
               for i in range(len(q)))


def exact_ground(q):
    """Closed-form ground state: z_i = sign(Q_i); ties choose bit 0."""
    arg = 0
    s = 0.0
    for i, qi in enumerate(q):
        if qi < 0:
            arg |= (1 << i)
            s -= qi
        else:
            s += qi
    return arg, -s  # arg, E_gs = -max s


def exact_gibbs(h, beta):
    """Exact F, <E>, S from the factorised partition function (FP64)."""
    if beta == 0:
        logz = len(h) * math.log(2.0)
        e = 0.0
        f = float("nan")  # F diverges at beta = 0
        return {"logZ": logz, "F": f, "E": e, "S": float("nan")}
    logz = sum(log2cosh(beta * hi) for hi in h)
    e = -sum(hi * math.tanh(beta * hi) for hi in h)
    f = -logz / beta
    s = sum(entropy_term(beta * hi) for hi in h)
    return {"logZ": logz, "F": f, "E": e, "S": s}


def fp32_bruteforce_gibbs(q, beta, mx=None):
    """Same brute-force sum as the C oracle, but in closed form (FP64 sums of
    FP32 terms).  Only used as a cross-check of the C FP32 accumulation."""
    nq = len(q)
    if mx is None:
        mx = sum(abs(x) for x in q)
    logz_shift = sum(log2cosh(beta * qi) - beta * abs(qi) for qi in q)
    # sum_k exp(beta (s_k - mx)) = prod_i [ exp(-beta|Q_i|) * 2cosh(beta Q_i) ]
    z = math.exp(logz_shift + nq * 0.0)
    # esum = sum_k (-s_k) exp(beta(s_k-mx)); <s> = sum Q_i tanh(beta Q_i)
    s_mean = sum(qi * math.tanh(beta * qi) for qi in q)
    f = -mx - math.log(z) / beta
    e = -s_mean
    s = sum(entropy_term(beta * qi) for qi in q)
    return {"F": f, "E": e, "S": s, "Z_shift": z, "mx": mx}


def check_bounds(q, nq, page, chunk, samples=2000, seed=1, exhaustive=False):
    """Check box/ball admissibility on sampled or all blocks.

    The C baseline performs a full check. The default Python check samples to
    stay quick for larger exploratory instances; ``exhaustive=True`` is safe
    only when the total block count is manageable.
    """
    import random
    if nq < 1 or nq > 30:
        raise ValueError("nq must be in [1, 30]")
    total_states = 1 << nq
    for size in (chunk, page):
        if size < 1 or size & (size - 1) or total_states % size:
            raise ValueError("page and chunk must be powers of two dividing 2^nq")
    rnd = random.Random(seed)
    out = {"box_vs_max_maxabs": 0.0, "ball_lt_box": 0,
           "viol_box": 0, "viol_ball": 0, "viol_min": 0, "blocks": 0,
           "exhaustive": bool(exhaustive)}
    qn = math.sqrt(sum(float(x) ** 2 for x in q))
    for size in (chunk, page):
        fbits = size.bit_length() - 1
        total_blocks = total_states // size
        if exhaustive:
            block_ids = range(total_blocks)
        else:
            block_ids = (rnd.randrange(total_blocks) for _ in range(min(samples, total_blocks)))
        for g in block_ids:
            base = g * size
            # centroid: free dims average to 0, fixed dims equal their z
            mu = [0.0] * nq
            for i in range(fbits, nq):
                mu[i] = 1.0 if ((g >> (i - fbits)) & 1) == 0 else -1.0
            fixed = sum(q[i] * mu[i] for i in range(fbits, nq))
            box = fixed + sum(abs(q[i]) for i in range(fbits))
            # A hypercube block has one unit of centroid variance per free bit.
            ball = fixed + qn * math.sqrt(float(fbits)) * (1.0 + 1e-6)
            mx = max(score(base + v, q) for v in range(size))
            out["box_vs_max_maxabs"] = max(out["box_vs_max_maxabs"], abs(box - mx))
            out["ball_lt_box"] += (ball < box)
            out["viol_box"] += (mx > box + 1e-3)
            out["viol_ball"] += (mx > ball + 1e-3)
            out["viol_min"] += (mx > min(box, ball) + 1e-3)
            out["blocks"] += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=lambda x: int(x, 0), default=DEFAULT_SEED)
    ap.add_argument("--nq", type=int, default=20)
    ap.add_argument("--beta", type=float, default=2.0)
    ap.add_argument("--page", type=int, default=256)
    ap.add_argument("--chunk", type=int, default=16)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--check-bounds", action="store_true")
    ap.add_argument("--full-bounds", action="store_true",
                    help="check every block (manageable for the default nq=20)")
    ap.add_argument("--samples", type=int, default=2000)
    args = ap.parse_args()
    if args.nq < 1 or args.nq > 30:
        ap.error("--nq must be in [1, 30]")
    if not math.isfinite(args.beta) or args.beta <= 0:
        ap.error("--beta must be finite and > 0")
    if args.samples < 1:
        ap.error("--samples must be positive")
    if args.full_bounds and args.nq > 20:
        ap.error("--full-bounds is limited to nq <= 20")

    h, q, qn = make_instance(args.nq, args.seed)
    arg, egs = exact_ground(q)
    gibbs = exact_gibbs(h, args.beta)
    res = {"seed": args.seed, "nq": args.nq, "beta": args.beta,
           "Qn_f32": qn, "h": h, "Q": q,
           "exact_arg": arg, "exact_E_gs": egs,
           "sum_abs_h": sum(abs(x) for x in h),
           "F_exact": gibbs["F"], "E_exact": gibbs["E"],
           "S_exact": gibbs["S"], "logZ_exact": gibbs["logZ"]}
    if args.check_bounds:
        res["bounds"] = check_bounds(q, args.nq, args.page, args.chunk,
                                      samples=args.samples,
                                      exhaustive=args.full_bounds)
    if args.json:
        print(json.dumps(res))
    else:
        print("instance       : seed=0x%016X nq=%d beta=%.4g" %
              (args.seed, args.nq, args.beta))
        print("h[0..4]        : " + " ".join("% .6f" % x for x in h[:5]))
        print("|Q|_2 (FP32)   : %.8f" % qn)
        print("exact argmax   : %d  (bit pattern %s)" %
              (arg, format(arg, "0%db" % args.nq)[::-1]))
        print("exact E_gs     : %.8f   (-sum |h_i| = %.8f)" %
              (egs, -sum(abs(x) for x in h)))
        print("exact F        : %.8f" % gibbs["F"])
        print("exact <E>      : %.8f" % gibbs["E"])
        print("exact S        : %.8f" % gibbs["S"])
        print("exact log Z    : %.8f" % gibbs["logZ"])
        if args.check_bounds:
            b = res["bounds"]
            print("bound checks   : %s" % json.dumps(b, sort_keys=True))


if __name__ == "__main__":
    main()
