#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t020_modular_fractals.py — T-020 Script 2: exact modular fractals (N=256).

Runs run_unified_recurrence(max_n=256, modulus=p) for p in {2,3,5,7}, alpha in {0..4},
with store_layers={63,64} for the requested pairs. T is the STRICTLY INCREASING
cumulative sum T[N] = sum(N_list[0..N]) via itertools.accumulate, with mandatory
anti-regression asserts (CRITICAL — do not relax).
Outputs: salidas/modular_fractals.json.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
SALIDAS = STUDY / "salidas"
PRIMES = [2, 3, 5, 7]
ALPHAS = [0, 1, 2, 3, 4]
N_MAX = 256
STORE = {(2, 0), (2, 1), (2, 4), (3, 0), (3, 1)}


def main() -> None:
    t0 = time.time()
    SALIDAS.mkdir(parents=True, exist_ok=True)

    T: dict = {}
    Nlist: dict = {}
    slices: dict = {}
    for p in PRIMES:
        for alpha in ALPHAS:
            store = {63, 64} if (p, alpha) in STORE else None
            summaries, layers = run_unified_recurrence(
                max_n=N_MAX, gamma=1, beta=0, alpha=alpha, modulus=p, store_layers=store
            )
            nz = [s.nonzero_count for s in summaries]
            Nlist[(p, alpha)] = nz
            T[(p, alpha)] = list(itertools.accumulate(nz))
            if store:
                slices[f"p{p}_alpha{alpha}"] = {
                    "n63": [[i, j, int(v)] for (i, j), v in sorted(layers[63].items())],
                    "n64": [[i, j, int(v)] for (i, j), v in sorted(layers[64].items())],
                }

    # --- Mandatory anti-regression asserts (CRITICAL) ---
    for key, Tl in T.items():
        assert all(Tl[i] >= Tl[i - 1] for i in range(1, len(Tl))), f"T not monotone for {key}"
    assert T[(2, 0)][63] == 4096 and T[(2, 0)][255] == 65536, \
        f"T_(0,2) wrong: [63]={T[(2,0)][63]}, [255]={T[(2,0)][255]}"
    assert T[(3, 0)][80] == 10000 and T[(3, 0)][242] == 100000, \
        f"T_(0,3) wrong: [80]={T[(3,0)][80]}, [242]={T[(3,0)][242]}"
    assert T[(2, 4)] == T[(2, 0)], "T_(4,2) != T_(0,2) (restoration p|alpha failed)"
    assert T[(3, 3)] == T[(3, 0)], "T_(3,3) != T_(0,3) (restoration p|alpha failed)"
    assert T[(3, 1)] == T[(3, 2)] == T[(3, 4)], "T_(1,3)/T_(2,3)/T_(4,3) not equal (mod 3 invariance)"

    # --- Per-pair metrics ---
    out: dict = {"T": {}, "slices": slices}
    for p in PRIMES:
        for alpha in ALPHAS:
            Tl = T[(p, alpha)]
            T256 = Tl[N_MAX]
            T0256 = T[(0, p)][N_MAX] if (0, p) in T else None
            # OLS log-log slope over N in [16,256]
            pts = [(n, Tl[n]) for n in range(16, N_MAX + 1) if Tl[n] > 0]
            lx = [math.log(n) for n, _ in pts]
            ly = [math.log(v) for _, v in pts]
            mx = sum(lx) / len(lx)
            my = sum(ly) / len(ly)
            num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
            den = sum((a - mx) ** 2 for a in lx)
            d_ols = num / den if den else None
            # Exact secant dimension at largest p^k - 1 <= 256
            k = 1
            while p ** (k + 1) - 1 <= N_MAX:
                k += 1
            Nk = p**k - 1
            d_sec = math.log(Tl[Nk]) / math.log(p**k)
            # Incremental dimension at last power step (cancels boundary prefactor)
            Nprev = p ** (k - 1) - 1
            d_step = math.log(Tl[Nk] / Tl[Nprev]) / math.log(p)
            out["T"][f"alpha{alpha}_p{p}"] = {
                "T_256": T256,
                "ratio_T0": (T256 / T0256) if T0256 else None,
                "D_hat_ols": d_ols,
                "D_secant": d_sec,
                "D_step": d_step,
                "N_secant": Nk,
                "T_series": [int(x) for x in Tl],
            }

    out["runtime_s"] = round(time.time() - t0, 3)
    (SALIDAS / "modular_fractals.json").write_text(
        json.dumps(out, ensure_ascii=False), encoding="utf-8"
    )
    print(f"OK script2 en {out['runtime_s']} s -> modular_fractals.json (asserts OK)")


if __name__ == "__main__":
    main()
