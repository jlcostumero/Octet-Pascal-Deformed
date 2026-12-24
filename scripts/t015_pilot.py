#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t015_pilot.py — T-015 fail-fast pilot for OP-2026-01 (< 10 s target).

Computes and stores in salidas/pilot_metrics.json:
  1. H1/H2 pilot (n <= 36, m <= 12): S_alpha(36), C_alpha(12), sign changes,
     first negative level, and c_m = m*C_4(m)/8^m for m=6..12 vs Franel limit
     c_inf = 2/(sqrt(3)*pi).
  2. H3 pilot (N=81 mod p, p in {2,3,5,7}, alpha in {0..4}): T_{alpha,p}(81) and
     log-log slope estimate D_hat over n in [9,81] vs exact theoretical values.
  3. Exploratory DP (n <= 36) with layer-variable alpha(n): Exp A (prime layers)
     and Exp B (Möbius layers), exact int arithmetic.
  4. Diagnostic figure publication/figures/pilot_overview.png + .svg (2 panels).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
SALIDAS = STUDY / "salidas"
FIGS = STUDY / "publication" / "figures"


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in range(2, int(n**0.5) + 1):
        if n % d == 0:
            return False
    return True


def mobius(n: int) -> int:
    if n == 1:
        return 1
    m, res = n, 1
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            res = -res
        p += 1
    if m > 1:
        res = -res
    return res


def sign_changes(seq) -> int:
    return sum(1 for a, b in zip(seq, seq[1:]) if (a > 0) != (b > 0) and a != 0 and b != 0)


def first_negative(summaries) -> int | None:
    for s in summaries:
        if s.negative_count > 0:
            return s.n
    return None


def main() -> None:
    t0 = time.time()
    SALIDAS.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    metrics: dict = {}

    # --- 1. H1/H2 pilot ---
    h12: dict = {}
    for alpha in (0, 3, 4, 5, 6):
        summaries, _ = run_unified_recurrence(max_n=36, gamma=1, beta=0, alpha=alpha)
        s_seq = [s.layer_sum for s in summaries]
        c_seq = [s.central_value for s in summaries if s.central_value is not None]
        h12[f"alpha_{alpha}"] = {
            "S_alpha_36": s_seq[36],
            "C_alpha_12": c_seq[12] if len(c_seq) > 12 else None,
            "sign_changes_S": sign_changes(s_seq),
            "sign_changes_C": sign_changes(c_seq),
            "first_negative_n": first_negative(summaries),
        }
    # Franel ratio c_m = m*C_4(m)/8^m for m=6..12
    _, l4 = run_unified_recurrence(max_n=42, gamma=1, beta=0, alpha=4, store_layers=set(range(43)))
    c_inf = 2 / (math.sqrt(3) * math.pi)
    franel = {}
    for m in range(6, 13):
        cm = m * l4[3 * m][(m, m)] / 8**m
        franel[str(m)] = {"c_m": cm, "ratio_to_limit": cm / c_inf}
    h12["franel_c_m"] = franel
    h12["c_infinity"] = c_inf
    metrics["H1_H2"] = h12

    # --- 2. H3 pilot: N=81 mod p ---
    h3: dict = {}
    theory = {
        (0, 2): 2.0,
        (1, 2): math.log2(5),
        (0, 3): math.log3(10) if hasattr(math, "log3") else math.log(10) / math.log(3),
        (1, 3): math.log(15) / math.log(3),
        (2, 3): math.log(15) / math.log(3),
        (0, 5): math.log(35) / math.log(5),
        (0, 7): math.log(84) / math.log(7),
    }
    for p in (2, 3, 5, 7):
        for alpha in (0, 1, 2, 3, 4):
            summaries, _ = run_unified_recurrence(max_n=81, gamma=1, beta=0, alpha=alpha, modulus=p)
            T = [s.nonzero_count for s in summaries]
            # log-log slope over n in [9,81]
            pts = [(n, T[n]) for n in range(9, 82) if T[n] > 0]
            if len(pts) >= 2:
                lx = [math.log(n) for n, _ in pts]
                ly = [math.log(v) for _, v in pts]
                mean_x = sum(lx) / len(lx)
                mean_y = sum(ly) / len(ly)
                num = sum((a - mean_x) * (b - mean_y) for a, b in zip(lx, ly))
                den = sum((a - mean_x) ** 2 for a in lx)
                d_hat = num / den if den else None
            else:
                d_hat = None
            key = f"alpha{alpha}_p{p}"
            h3[key] = {
                "T_81": T[81],
                "D_hat": d_hat,
                "D_theory": theory.get((alpha, p)),
            }
    metrics["H3"] = h3

    # --- 3. Exploratory DP (layer-variable alpha), exact int ---
    def exploratory(alpha_fn) -> dict:
        window: dict = {}
        s_seq = []
        neg_total = 0
        changes = 0
        prev_sign = 0
        for n in range(37):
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
                        val = 0
                        val += p1.get((i - 1, j), 0) + p1.get((i, j - 1), 0) + p1.get((i, j), 0)
                        if n >= 2:
                            val += p2.get((i - 1, j - 1), 0) + p2.get((i - 1, j), 0) + p2.get((i, j - 1), 0)
                        if n >= 3 and i > 0 and j > 0 and k > 0:
                            val -= a * p3.get((i - 1, j - 1), 0)
                        layer[(i, j)] = val
            window[n] = layer
            if n - 4 in window:
                del window[n - 4]
            s = sum(layer.values())
            s_seq.append(s)
            neg_total += sum(1 for v in layer.values() if v < 0)
            sign = 1 if s > 0 else (-1 if s < 0 else 0)
            if sign and prev_sign and sign != prev_sign:
                changes += 1
            if sign:
                prev_sign = sign
        return {"S_36": s_seq[36], "sign_changes": changes, "negative_nodes_total": neg_total}

    metrics["exploratory"] = {
        "expA_prime_layers": exploratory(lambda n: 4 if is_prime(n) else 0),
        "expB_mobius_layers": exploratory(lambda n: 4 * mobius(n)),
    }

    metrics["runtime_s"] = round(time.time() - t0, 3)
    (SALIDAS / "pilot_metrics.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # --- 4. Diagnostic figure ---
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    colors = {0: "#1f77b4", 3: "#2ca02c", 4: "#d62728", 5: "#9467bd", 6: "#8c564b"}
    # Panel A: log10(|S_alpha(n)|+1) vs n
    for alpha in (0, 3, 4, 5, 6):
        summaries, _ = run_unified_recurrence(max_n=36, gamma=1, beta=0, alpha=alpha)
        s_seq = [s.layer_sum for s in summaries]
        xs = list(range(37))
        ys = [math.log10(abs(v) + 1) for v in s_seq]
        axes[0].plot(xs, ys, label=f"α={alpha}", color=colors[alpha], lw=1.4)
        for s in summaries:
            if s.negative_count > 0:
                axes[0].plot(s.n, math.log10(abs(s.layer_sum) + 1), "x",
                             color=colors[alpha], ms=6, mew=1.5)
    axes[0].set_xlabel("n (layer)")
    axes[0].set_ylabel("log10(|S_α(n)|+1)")
    axes[0].set_title("Panel A: layer sums and sign changes")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    # Panel B: log10 T vs log10 N for p=2,3
    for p, alphas in ((2, (0, 1)), (3, (0, 1))):
        for alpha in alphas:
            summaries, _ = run_unified_recurrence(max_n=81, gamma=1, beta=0, alpha=alpha, modulus=p)
            T = [s.nonzero_count for s in summaries]
            xs = [n for n in range(4, 82) if T[n] > 0]
            ys = [math.log10(T[n]) for n in xs]
            axes[1].plot([math.log10(n) for n in xs], ys,
                         label=f"p={p}, α={alpha}", lw=1.4)
    # Theoretical slopes
    for slope, lbl, col in ((2, "log2 4", "#1f77b4"), (math.log2(5), "log2 5", "#d62728"),
                            (math.log(10) / math.log(3), "log3 10", "#2ca02c"),
                            (math.log(15) / math.log(3), "log3 15", "#9467bd")):
        axes[1].plot([math.log10(4), math.log10(81)],
                     [math.log10(4) * slope, math.log10(81) * slope],
                     "--", color=col, lw=1.0, label=lbl)
    axes[1].set_xlabel("log10 N")
    axes[1].set_ylabel("log10 T_{α,p}(N)")
    axes[1].set_title("Panel B: modular support scaling")
    axes[1].legend(fontsize=7)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGS / "pilot_overview.png", dpi=200)
    fig.savefig(FIGS / "pilot_overview.svg")
    plt.close(fig)

    print(f"OK pilot en {metrics['runtime_s']} s -> {SALIDAS/'pilot_metrics.json'}")
    print(f"Figura -> {FIGS/'pilot_overview.png'} y .svg")


if __name__ == "__main__":
    main()
