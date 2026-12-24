#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t020_build_figures_and_macros.py — T-020 Script 4: 4 publication figures + SSOT macros.

Builds fig1..fig4 (.pdf vector + .png 300 dpi), publication/summary_metrics.json and
runs engine/build_math_macros.py --prefix Val to produce publication/metrics_macros.tex.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
SALIDAS = STUDY / "salidas"
PUB = STUDY / "publication"
FIGS = PUB / "figures"

COLORS = {0: "#1f77b4", 2: "#2ca02c", 3: "#ff7f0e", 4: "#d62728", 5: "#9467bd", 6: "#8c564b"}


def p_index(p: int) -> int:
    return (2, 3, 5, 7).index(p)


def save(fig, name):
    fig.savefig(FIGS / f"{name}.pdf")
    fig.savefig(FIGS / f"{name}.png", dpi=300)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    FIGS.mkdir(parents=True, exist_ok=True)

    seq = json.loads((SALIDAS / "sequences_constant_alpha.json").read_text())
    phase = json.loads((SALIDAS / "phase_analysis.json").read_text())
    mod = json.loads((SALIDAS / "modular_fractals.json").read_text())
    expl = json.loads((SALIDAS / "arithmetic_mod_results.json").read_text())
    luc = json.loads((SALIDAS / "lucas_and_nucleation_upgrade.json").read_text())

    # ---------------- Fig 1: phase transition ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for alpha in (0, 2, 3, 4, 5, 6):
        d = seq[f"alpha_{alpha}"]
        s = d["S"]
        xs = list(range(len(s)))
        ys = [math.log10(abs(v) + 1) for v in s]
        axes[0].plot(xs, ys, label=f"α={alpha}", color=COLORS[alpha], lw=1.4)
        for n in range(1, len(s)):
            if (s[n] > 0) != (s[n - 1] > 0) and s[n] != 0 and s[n - 1] != 0:
                axes[0].plot(n, ys[n], "x", color=COLORS[alpha], ms=7, mew=1.6)
    axes[0].set_xlabel("n")
    axes[0].set_ylabel("log10(|S_α(n)|+1)")
    axes[0].set_title("(a) Layer sums; x = sign change")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    bif = phase["bifurcation"]
    a_vals = sorted(float(k) for k in bif)
    rates = [bif[str(a)]["dominant_rate"] for a in a_vals]
    thetas = [bif[str(a)]["theta_over_pi"] for a in a_vals]
    ax2 = axes[1]
    ax2.plot(a_vals, rates, color="#d62728", lw=1.6, label="1/|t_min(α)|")
    ax2.set_xlabel("α")
    ax2.set_ylabel("dominant rate", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    ax3 = ax2.twinx()
    ax3.plot(a_vals, thetas, color="#1f77b4", lw=1.6, ls="--", label="θ(α)/π")
    ax3.set_ylabel("θ/π", color="#1f77b4")
    ax3.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.axvline(4.0, color="k", ls=":", lw=1.2)
    ax2.set_title("(b) Bifurcation; vertical line α_c=4")
    ax2.grid(alpha=0.3)
    save(fig, "fig1_phase_transition")

    # ---------------- Fig 2: critical Franel + nucleation ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    cm = phase["franel_H2"]["c_m"]
    ms = [int(k) for k in cm]
    ys = [cm[str(m)] for m in ms]
    c_inf = phase["franel_H2"]["c_infinity"]
    axes[0].plot(ms, ys, "o-", color="#d62728", lw=1.4, ms=4, label="c_m = m·C_4(m)/8^m")
    axes[0].axhline(c_inf, color="k", ls="--", lw=1.2, label=f"c_∞ = 2/(√3π) ≈ {c_inf:.4f}")
    axes[0].set_xlabel("m")
    axes[0].set_ylabel("c_m")
    axes[0].set_ylim(0.22, 0.39)
    axes[0].set_title("(a) Franel ratio convergence (linear)")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    for alpha in (4.1, 4.5, 5, 6):
        d = phase["nucleation_sweep"][str(float(alpha))]
        m = d["M_alpha"]
        axes[1].plot(range(len(m)), m, label=f"α={alpha}", lw=1.4)
    axes[1].set_xlabel("n")
    axes[1].set_ylabel("M_α(n) negative nodes")
    axes[1].set_title("(b) Negative-node nucleation")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    save(fig, "fig2_critical_franel_nucleation")

    # ---------------- Fig 3: modular fractals ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for p, alphas in ((2, (0, 1)), (3, (0, 1))):
        for alpha in alphas:
            key = f"alpha{alpha}_p{p}"
            Tl = mod["T"][key]["T_series"]
            xs = [n for n in range(4, 257)]
            ys = [math.log10(Tl[n]) for n in xs]
            axes[0].plot([math.log10(n) for n in xs], ys, label=f"p={p}, α={alpha}", lw=1.4)
    for slope, lbl, col in ((2, "log2 4", "#1f77b4"), (math.log2(5), "log2 5", "#d62728"),
                            (math.log(10) / math.log(3), "log3 10", "#2ca02c"),
                            (math.log(15) / math.log(3), "log3 15", "#9467bd")):
        axes[0].plot([math.log10(4), math.log10(256)],
                     [math.log10(4) * slope, math.log10(256) * slope],
                     "--", color=col, lw=1.0, label=lbl)
    axes[0].set_xlabel("log10 N")
    axes[0].set_ylabel("log10 T_{α,p}(N)")
    axes[0].set_title("(a) Cumulative support scaling")
    axes[0].legend(fontsize=7)
    axes[0].grid(alpha=0.3)
    # grouped bar of D_hat_ols + exact Lucas dimensions D=log_p K
    groups = []
    labels = []
    for p in (2, 3, 5, 7):
        vals = [mod["T"][f"alpha{a}_p{p}"]["D_hat_ols"] for a in range(5)]
        groups.append(vals)
        labels.append(f"p={p}")
    x = np.arange(5)
    w = 0.18
    for i, (p, vals) in enumerate(zip((2, 3, 5, 7), groups)):
        axes[1].bar(x + (i - 1.5) * w, vals, w, label=f"p={p}")
    # exact Lucas dimensions as diamonds
    luc = json.loads((SALIDAS / "lucas_and_nucleation_upgrade.json").read_text())
    for p, col in ((2, "#1f77b4"), (3, "#2ca02c"), (5, "#d62728"), (7, "#9467bd")):
        dx = [x[a] + (p_index(p) - 1.5) * w for a in range(min(5, p))]
        dy = [luc["parte_a"]["D_exact"][f"p{p}_alpha{a}"] for a in range(min(5, p))]
        axes[1].plot(dx, dy, "D", color=col, ms=6, label=f"D_exact p={p}")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([f"α={a}" for a in range(5)])
    axes[1].set_ylabel("dimension")
    axes[1].set_ylim(0.0, 3.05)
    axes[1].set_title("(b) D_hat_ols bars + exact Lucas D diamonds")
    axes[1].legend(fontsize=7, loc="upper left", ncol=4)
    axes[1].grid(alpha=0.3, axis="y")
    save(fig, "fig3_modular_fractals")

    # ---------------- Fig 4: slices + nucleation scaling (2x2) ----------------
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    sl = mod["slices"]
    def tri_map(ax, cells, title):
        for i, j, v in cells:
            ax.plot(i, j, "o", ms=2, color="#d62728" if v else "#dddddd")
        ax.set_title(title, fontsize=9)
        ax.set_xlim(-1, 64)
        ax.set_ylim(-1, 64)
        ax.set_aspect("equal")
        ax.set_xlabel("i")
        ax.set_ylabel("j")
    tri_map(axes[0][0], sl["p2_alpha0"]["n63"], "n=63 mod 2, α=0")
    tri_map(axes[0][1], sl["p2_alpha1"]["n63"], "n=63 mod 2, α=1")
    tri_map(axes[1][0], sl["p2_alpha4"]["n63"], "n=63 mod 2, α=4 (restoration)")
    # panel d: nucleation scaling n_neg * sqrt(alpha-4) vs alpha-4 (log x)
    nuc = json.loads((SALIDAS / "lucas_and_nucleation_upgrade.json").read_text())["parte_b_nucleation"]
    xs = [r["eps"] for r in nuc if r["n_neg"]]
    ys = [r["scaled_product"] for r in nuc if r["n_neg"]]
    axes[1][1].plot(xs, ys, "o-", color="#d62728", lw=1.4, ms=5)
    axes[1][1].axhline(math.pi * math.sqrt(3), color="k", ls="--", lw=1.0,
                       label=r"$\pi\sqrt{3} \approx 5.4414$")
    axes[1][1].set_xscale("log")
    axes[1][1].set_xlabel("α - 4 (log)")
    axes[1][1].set_ylabel("n_neg · √(α-4)")
    axes[1][1].set_title("(d) Nucleation scaling α→4+")
    axes[1][1].legend(fontsize=8)
    axes[1][1].grid(alpha=0.3, which="both")
    save(fig, "fig4_slices_and_nucleation")
    # remove old exploratory figure
    for ext in (".pdf", ".png"):
        old = FIGS / f"fig4_slices_and_exploratory{ext}"
        if old.exists():
            old.unlink()

    # ---------------- summary_metrics.json + macros ----------------
    summary = {
        "H1_envelope_rel_err_pct": {f"alpha{a}": round(phase["envelope_H1"][str(a)]["rel_err_pct"], 4)
                                    for a in (0, 2, 3, 4, 5, 6)},
        "H2_franel": {
            "c20_over_cinf": round(phase["franel_H2"]["c20_over_cinf"], 4),
            "rel_variation_m14_20": round(phase["franel_H2"]["rel_variation_m14_20"], 4),
        },
        "H2_nucleation_nneg": {f"alpha{a}": phase["nucleation_sweep"][str(a)]["first_negative_layer"]
                               for a in (4.0, 4.1, 4.5, 5.0, 6.0)},
        "H3_dimensions": {k: {"D_hat_ols": round(v["D_hat_ols"], 4),
                              "D_secant": round(v["D_secant"], 4),
                              "D_step": round(v["D_step"], 4)}
                          for k, v in mod["T"].items()},
        "exploratory": {
            "expA_S80": expl["expA_prime_layers"]["S_80"],
            "expA_S80_sci": f"{expl['expA_prime_layers']['S_80']:.3e}",
            "expB_S80": expl["expB_mobius_layers"]["S_80"],
            "expB_S80_sci": f"{expl['expB_mobius_layers']['S_80']:.3e}",
            "expA_rate80": round(expl["expA_prime_layers"]["rate_80"], 4),
            "expB_rate80": round(expl["expB_mobius_layers"]["rate_80"], 4),
            "expA_sign_changes": expl["expA_prime_layers"]["sign_changes"],
            "expB_sign_changes": expl["expB_mobius_layers"]["sign_changes"],
        },
        "lucas_K": {k: v for k, v in luc["parte_a"]["K"].items()},
        "lucas_D_exact": {k: round(v, 4) for k, v in luc["parte_a"]["D_exact"].items()},
        "nucleation_scaling": [
            {"alpha": r["alpha_str"], "eps": round(r["eps"], 4), "n_neg": r["n_neg"],
             "scaled": round(r["scaled_product"], 4) if r["scaled_product"] else None}
            for r in luc["parte_b_nucleation"]
        ],
        "digit_dp_k12": {k: round(v, 4) for k, v in luc["parte_a"]["digit_dp_k12"].items()},
    }
    (PUB / "summary_metrics.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    r = subprocess.run(
        [sys.executable, str(REPO_ROOT / "engine" / "build_math_macros.py"),
         "--input", str(PUB / "summary_metrics.json"),
         "--output", str(PUB / "metrics_macros.tex"),
         "--prefix", "Val"],
        capture_output=True, text=True,
    )
    print(r.stdout.strip())
    if r.returncode != 0:
        print(r.stderr)
        raise SystemExit(r.returncode)

    summary["runtime_s"] = round(time.time() - t0, 3)
    print(f"OK script4 en {summary['runtime_s']} s -> 4 figuras + summary_metrics.json + metrics_macros.tex")


if __name__ == "__main__":
    main()
