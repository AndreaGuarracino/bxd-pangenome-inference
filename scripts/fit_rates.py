#!/usr/bin/env python3
"""Fit fn, fp_0, fp_1 and their overdispersions from founder controls.

Truth is known by construction: every subchain of the B control is state B.
MAP on the rate scale, priors as explicit log Beta terms, no logit Jacobian.
"""
import argparse
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

EPS = 1e-4
MIN_TRIALS = 50

# founder, evidence, mm10 class, paralogy; paralogy changes fastest
COLS = [f"n{f}_{e}_{m}_para{p}"
        for f in "BD" for e in ("obs", "missing")
        for m in ("local", "elsewhere", "novel") for p in (0, 1)]


def ab_from(mean, rho):
    conc = 1.0 / rho - 1.0
    return mean * conc, (1.0 - mean) * conc


def bb_logpmf(k, n, mean, rho):
    a, b = ab_from(mean, rho)
    return (gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
            + gammaln(k + a) + gammaln(n - k + b) - gammaln(n + a + b)
            + gammaln(a + b) - gammaln(a) - gammaln(b))


def log_beta_prior(x, a, b):
    return (a - 1.0) * np.log(x) + (b - 1.0) * np.log1p(-x)


def load(path):
    """Return per-subchain count arrays, split by paralogy stratum."""
    raw = np.genfromtxt(path, names=True, dtype=None, encoding="utf-8",
                        delimiter="\t", comments=None)
    names = list(raw.dtype.names)
    got = [c for c in COLS if c in names]
    if len(got) != 24:
        raise SystemExit(f"FATAL: {path}: expected 24 evidence columns, got {len(got)}")
    d = {}
    for f in "BD":
        for e in ("obs", "missing"):
            for p in (0, 1):
                d[(f, e, p)] = sum(
                    raw[f"n{f}_{e}_{m}_para{p}"].astype(np.int64)
                    for m in ("local", "elsewhere", "novel"))
    return d


def objective(theta, own, other):
    """theta is logit of fn, rho_fn, fp_0, rho_fp_0, fp_1, rho_fp_1."""
    p = 1.0 / (1.0 + np.exp(-np.asarray(theta)))
    p = np.clip(p, EPS, 1.0 - EPS)
    fn, rfn, fp0, r0, fp1, r1 = p
    ll = 0.0
    for strat, fp, rfp in ((0, fp0, r0), (1, fp1, r1)):
        # own kmers of the true founder: observed out of own trials, mean 1 - fn
        k, n = own[strat]
        m = n > 0
        if m.any():
            ll += bb_logpmf(k[m], n[m], 1.0 - fn, rfn).sum()
        # kmers of the opposite founder: observed out of its trials, mean fp
        k, n = other[strat]
        m = n > 0
        if m.any():
            ll += bb_logpmf(k[m], n[m], fp, rfp).sum()
    ll += log_beta_prior(fn, 1, 99)
    ll += log_beta_prior(fp0, 1, 199)
    ll += log_beta_prior(fp1, 1, 1)
    for r in (rfn, r0, r1):
        ll += log_beta_prior(r, 2, 8)
    return -ll


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--b-control", help="scores of a pseudo-sample whose true state is B")
    ap.add_argument("--d-control", help="scores of a pseudo-sample whose true state is D")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if not a.b_control and not a.d_control:
        raise SystemExit("FATAL: give at least one of --b-control and --d-control")
    B = load(a.b_control) if a.b_control else None
    D = load(a.d_control) if a.d_control else None
    print(f"controls: B={bool(B)} D={bool(D)}")

    own, other = {}, {}
    for s in (0, 1):
        # each control contributes its true founder as own and the opposite as other
        ok, on, xk, xn = [], [], [], []
        if B is not None:
            ok.append(B[("B", "obs", s)]); on.append(B[("B", "missing", s)])
            xk.append(B[("D", "obs", s)]); xn.append(B[("D", "missing", s)])
        if D is not None:
            ok.append(D[("D", "obs", s)]); on.append(D[("D", "missing", s)])
            xk.append(D[("B", "obs", s)]); xn.append(D[("B", "missing", s)])
        k = np.concatenate(ok); own[s] = (k, k + np.concatenate(on))
        k = np.concatenate(xk); other[s] = (k, k + np.concatenate(xn))

    for s in (0, 1):
        print(f"stratum para{s}: own trials {int(own[s][1].sum())} events {int(own[s][0].sum())} | "
              f"opposite trials {int(other[s][1].sum())} events {int(other[s][0].sum())}")

    thin = [s for s in (0, 1) if other[s][1].sum() < MIN_TRIALS]
    if thin:
        print(f"FATAL: stratum {thin} under {MIN_TRIALS} trials, stratified fit abandoned")
        raise SystemExit(1)

    best, bestx = np.inf, None
    grid = (-4.0, -2.0, 0.0)
    for g1 in grid:
        for g2 in grid:
            for g3 in grid:
                x0 = [g1, -1.4, g2, -1.4, g3, -1.4]
                r = minimize(objective, x0, args=(own, other), method="L-BFGS-B",
                             bounds=[(-12, 12)] * 6)
                if r.fun < best:
                    best, bestx = r.fun, r.x
    p = 1.0 / (1.0 + np.exp(-bestx))
    fn, rfn, fp0, r0, fp1, r1 = np.clip(p, EPS, 1.0 - EPS)
    print(f"MAP  fn={fn:.6g} rho_fn={rfn:.6g}  fp_0={fp0:.6g} rho_fp0={r0:.6g}  "
          f"fp_1={fp1:.6g} rho_fp1={r1:.6g}  -logpost={best:.3f}")
    named = (("fn", fn), ("rho_fn", rfn), ("fp_0", fp0), ("rho_fp_0", r0),
             ("fp_1", fp1), ("rho_fp_1", r1))
    for nm, v in named:
        if v <= 2 * EPS or v >= 1 - 2 * EPS:
            print(f"  BOUNDARY: {nm}={v:.6g} is unmeasured, not fitted")
    with open(a.out, "w") as fh:
        fh.write("param\tvalue\n")
        for nm, v in named:
            fh.write(f"{nm}\t{v:.8g}\n")


main()
