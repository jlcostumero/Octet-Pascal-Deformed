#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t020_exploratory_modulation.py — T-020 Script 3: bounded exploratory modulation (n<=80).

Exact int DP with layer-variable alpha(n):
  Exp A (prime layers): alpha(n) = 4 if sympy.isprime(n) else 0.
  Exp B (Möbius layers): alpha(n) = 4 * sympy.mobius(n) for n>=1; alpha(0)=0.
Outputs: salidas/arithmetic_mod_results.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import sympy

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
SALIDAS = STUDY / "salidas"
MAX_N = 80


def dp_exploratory(alpha_fn) -> dict:
    window: dict = {}
    s_seq, c_seq, m_seq = [], [], []
    neg_total = 0
    changes = 0
    prev_sign = 0
    for n in range(MAX_N + 1):
        layer: dict = {}
        if n == 0:
            layer[(0, 0)] = 1
        else:
            a = alpha_fn(n)
            p1 = window.get(n - 1, {})
            p2 = window.get(n - 2, {})
            p3 = window.get(n - 3, {})
            for i in range(n + 1):
                for j in range(n - i + 1):
                    k = n - i - j
                    val = p1.get((i - 1, j), 0) + p1.get((i, j - 1), 0) + p1.get((i, j), 0)
                    if n >= 3 and i > 0 and j > 0 and k > 0:
                        val -= a * p3.get((i - 1, j - 1), 0)
                    layer[(i, j)] = val
        window[n] = layer
        if n - 4 in window:
            del window[n - 4]
        s = sum(layer.values())
        s_seq.append(s)
        neg = sum(1 for v in layer.values() if v < 0)
        m_seq.append(neg)
        neg_total += neg
        if n % 3 == 0:
            m = n // 3
            c_seq.append(layer[(m, m)])
        sign = 1 if s > 0 else (-1 if s < 0 else 0)
        if sign and prev_sign and sign != prev_sign:
            changes += 1
        if sign:
            prev_sign = sign
    return {
        "S": [int(x) for x in s_seq],
        "C": [int(x) for x in c_seq],
        "M": [int(x) for x in m_seq],
        "S_80": int(s_seq[MAX_N]),
        "rate_80": float(abs(s_seq[MAX_N]) ** (1 / MAX_N)),
        "sign_changes": int(changes),
        "negative_nodes_total": int(neg_total),
    }


def main() -> None:
    t0 = time.time()
    SALIDAS.mkdir(parents=True, exist_ok=True)
    out = {
        "expA_prime_layers": dp_exploratory(lambda n: 4 if sympy.isprime(n) else 0),
        "expB_mobius_layers": dp_exploratory(lambda n: 4 * sympy.mobius(n) if n >= 1 else 0),
        "runtime_s": round(time.time() - t0, 3),
    }
    (SALIDAS / "arithmetic_mod_results.json").write_text(
        json.dumps(out, ensure_ascii=False), encoding="utf-8"
    )
    print(f"OK script3 en {out['runtime_s']} s -> arithmetic_mod_results.json")


if __name__ == "__main__":
    main()
