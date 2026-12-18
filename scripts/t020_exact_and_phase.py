#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t020_exact_and_phase.py — T-020 Script 1: exact sequences, phase/nucleation analysis.

Exact int arithmetic via core.recurrence_engine for alpha in {-1..6}, max_n=60.
Fine Fraction nucleation sweep for alpha in {4, 41/10, 9/2, 5, 6}.
Bifurcation/asymptotics (H1/H2): roots of 1-3t+alpha t^3, empirical envelope rate,
Franel ratio c_m and relative variation.
Outputs: salidas/sequences_constant_alpha.json, salidas/oeis_candidates.txt,
         salidas/phase_analysis.json.
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
SALIDAS = STUDY / "salidas"
ALPHAS = [-1, 0, 1, 2, 3, 4, 5, 6]
MAX_N = 60


def main() -> None:
    t0 = time.time()
    SALIDAS.mkdir(parents=True, exist_ok=True)

    # --- 1. Exact sequences (int) ---
    seq_data: dict = {}
    oeis_lines = ["# OEIS candidates — first 20 terms of S_alpha, C_alpha, M_alpha (alpha in {-1..6})"]
    for alpha in ALPHAS:
        summaries, _ = run_unified_recurrence(max_n=MAX_N, gamma=1, beta=0, alpha=alpha)
        s_seq = [int(s.layer_sum) for s in summaries]
        c_seq = [int(s.central_value) for s in summaries if s.central_value is not None]
        p_seq = [int(s.positive_count) for s in summaries]
        m_seq = [int(s.negative_count) for s in summaries]
        nz_seq = [int(s.nonzero_count) for s in summaries]
        seq_data[f"alpha_{alpha}"] = {
            "S": s_seq, "C": c_seq, "P": p_seq, "M": m_seq, "nonzero": nz_seq,
        }
        oeis_lines.append(f"S_alpha({alpha}): " + ",".join(str(x) for x in s_seq[:20]))
        oeis_lines.append(f"C_alpha({alpha}): " + ",".join(str(x) for x in c_seq[:20]))
        oeis_lines.append(f"M_alpha({alpha}): " + ",".join(str(x) for x in m_seq[:20]))
    (SALIDAS / "sequences_constant_alpha.json").write_text(
        json.dumps(seq_data, ensure_ascii=False), encoding="utf-8"
    )
    (SALIDAS / "oeis_candidates.txt").write_text("\n".join(oeis_lines) + "\n", encoding="utf-8")

    # --- 2. Fine Fraction nucleation sweep ---
    phase: dict = {"nucleation_sweep": {}}
    total_neg = {}
    for alpha in (Fraction(4), Fraction(41, 10), Fraction(9, 2), Fraction(5), Fraction(6)):
        summaries, _ = run_unified_recurrence(max_n=MAX_N, gamma=1, beta=0, alpha=alpha)
        first_neg = next((s.n for s in summaries if s.negative_count > 0), None)
        tot = sum(s.negative_count for s in summaries)
        total_neg[float(alpha)] = tot
        phase["nucleation_sweep"][str(float(alpha))] = {
            "first_negative_layer": first_neg,
            "M_alpha": [int(s.negative_count) for s in summaries],
            "total_negative_nodes": int(tot),
        }
    assert total_neg[4.0] == 0, f"alpha=4 has negative nodes: {total_neg[4.0]}"

    # --- 3. Bifurcation and asymptotics (H1/H2) ---
    # Dominant singularity = root of MINIMUM modulus (complex conjugate pair for alpha>4).
    import cmath
    import numpy as np

    def dominant(alpha_val):
        roots = np.roots([float(alpha_val), 0.0, -3.0, 1.0])
        t_min = min(roots, key=abs)
        rate = 1.0 / abs(t_min)
        theta = abs(cmath.phase(t_min)) / math.pi
        return rate, theta

    bif: dict = {}
    for i in range(0, 161):
        a = sp.Rational(i, 20)  # 0 .. 8 step 0.05
        if a == 4:
            a = sp.Integer(4)
        rate, theta = dominant(float(a))
        bif[str(float(a))] = {
            "dominant_rate": rate,
            "theta_over_pi": theta,
        }
    phase["bifurcation"] = bif

    # Mandatory assertions on dominant rate (Bug #1 fix)
    assert abs(dominant(4.0)[0] - 2.0) < 1e-6, f"rate(4) != 2.0: {dominant(4.0)[0]}"
    assert 2.12 < dominant(5.0)[0] < 2.14, f"rate(5) out of range: {dominant(5.0)[0]}"
    assert 2.23 < dominant(6.0)[0] < 2.25, f"rate(6) out of range: {dominant(6.0)[0]}"

    # Empirical envelope rate vs theoretical for alpha in {0,2,3,4,5,6}
    env: dict = {}
    rel_err = {}
    for alpha in (0, 2, 3, 4, 5, 6):
        summaries, _ = run_unified_recurrence(max_n=MAX_N, gamma=1, beta=0, alpha=alpha)
        s_seq = [s.layer_sum for s in summaries]
        emp = max(abs(s_seq[n]) ** (1 / n) for n in range(51, 61))
        theo = dominant(alpha)[0]
        rel = float(abs(emp - theo) / theo * 100)
        rel_err[alpha] = rel
        env[str(alpha)] = {"empirical": float(emp), "theoretical": float(theo), "rel_err_pct": rel}
    phase["envelope_H1"] = env
    assert rel_err[5] < 3.0 and rel_err[6] < 3.0, \
        f"envelope rel_err too large: alpha5={rel_err[5]}, alpha6={rel_err[6]}"

    # Franel ratio c_m = m*C_4(m)/8^m, m=1..20
    _, l4 = run_unified_recurrence(max_n=60, gamma=1, beta=0, alpha=4, store_layers=set(range(61)))
    c_inf = 2 / (math.sqrt(3) * math.pi)
    cm = {}
    for m in range(1, 21):
        cm[str(m)] = m * l4[3 * m][(m, m)] / 8**m
    vals = [cm[str(m)] for m in range(14, 21)]
    mean_v = sum(vals) / len(vals)
    phase["franel_H2"] = {
        "c_m": cm,
        "c_infinity": c_inf,
        "c20_over_cinf": cm["20"] / c_inf,
        "rel_variation_m14_20": (max(vals) - min(vals)) / mean_v,
    }

    phase["runtime_s"] = round(time.time() - t0, 3)
    (SALIDAS / "phase_analysis.json").write_text(
        json.dumps(phase, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"OK script1 en {phase['runtime_s']} s -> sequences_constant_alpha.json, oeis_candidates.txt, phase_analysis.json")


if __name__ == "__main__":
    main()
