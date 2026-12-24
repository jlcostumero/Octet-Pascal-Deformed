#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
scripts/t010_oeis_audit.py — T-010 Parte A: auditoría OEIS de secuencias candidatas de OP-2026-01.

Genera con aritmética exacta (core.recurrence_engine) y consulta oeis.org vía VPN
(core.oeis_checker, proxy http://127.0.0.1:8888):
  - Sumas de capa S_alpha(n), alpha in {-1..6}, max_n=25 (10 términos enviados).
  - Diagonal central C_alpha(m) = V_alpha(m,m,m), max_n=42 (m=0..14; 8 términos).
  - Soporte modular N_{alpha,p}(n) (7 pares (p,alpha)), max_n=25 (10 términos).
  - Conteo de nodos negativos M_alpha(n), alpha in {5,6}, max_n=25 (10 términos).

Tolerancia: wrapper `retry` (backoff 1.5 s, hasta 4 intentos) solo para excepciones
reales de red/HTTP/JSON; si se agotan los reintentos el registro se marca `ERROR`
(NUNCA `NOT_FOUND`, para no contaminar H4). Pausa de 0.8 s entre peticiones.

Salidas: kb/oeis_audit.json y kb/oeis_audit.md.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from core.recurrence_engine import run_unified_recurrence, extract_sequences  # noqa: E402
from core.oeis_checker import query_oeis  # noqa: E402

STUDY = REPO_ROOT / "studies" / "OP-2026-01_deformed_pascal"
KB = STUDY / "kb"
ALPHAS = [-1, 0, 1, 2, 3, 4, 5, 6]
MODULAR_PAIRS = [(2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (5, 1), (5, 4)]
PAUSE = 0.8
RETRY_BACKOFF = 1.5
RETRY_ATTEMPTS = 4


def oeis_lookup(name: str, params: dict, terms: list, n_terms: int) -> dict:
    """Consulta OEIS (con pausa y reintentos) y devuelve registro limpio."""
    time.sleep(PAUSE)
    last_exc = None
    for attempt in range(1, RETRY_ATTEMPTS + 1):
        try:
            res = query_oeis(terms, max_terms=n_terms)
            top = [
                {"id": m["id"], "name": m["name"], "data": m["data"][:120]}
                for m in res.get("matches", [])
            ]
            return {
                "name": name,
                "params": params,
                "terms_first_15": [int(t) for t in terms[:15]],
                "query_sent": res["query"],
                "count": res["count"],
                "top_matches": top,
            }
        except Exception as exc:  # red/HTTP/JSON reales -> reintentar
            last_exc = exc
            if attempt < RETRY_ATTEMPTS:
                time.sleep(RETRY_BACKOFF)
    return {
        "name": name,
        "params": params,
        "terms_first_15": [int(t) for t in terms[:15]],
        "query_sent": None,
        "count": None,
        "error": f"{type(last_exc).__name__}: {last_exc}",
        "top_matches": [],
    }


def main() -> None:
    KB.mkdir(parents=True, exist_ok=True)
    records = []

    # --- 1. Sumas de capa S_alpha(n), max_n=25, 10 términos ---
    for alpha in ALPHAS:
        summaries, _ = run_unified_recurrence(max_n=25, gamma=1, beta=0, alpha=alpha)
        s_seq, _ = extract_sequences(summaries)
        records.append(
            oeis_lookup("S_alpha(n) layer_sum", {"alpha": alpha, "max_n": 25}, s_seq, 10)
        )

    # --- 2. Diagonal central C_alpha(m) = V(m,m,m), max_n=42, 8 términos ---
    for alpha in ALPHAS:
        summaries, _ = run_unified_recurrence(max_n=42, gamma=1, beta=0, alpha=alpha)
        _, c_seq = extract_sequences(summaries)
        terms = c_seq[:8]
        rec = oeis_lookup("C_alpha(m) central_diagonal", {"alpha": alpha, "max_n": 42}, terms, 8)
        # alpha=4: probar también sin el término inicial 1 si no hubo coincidencia
        if alpha == 4 and rec.get("count") == 0:
            time.sleep(PAUSE)
            try:
                alt = query_oeis(terms[1:], max_terms=8)
                rec["alt_query_no_initial"] = {
                    "query_sent": alt["query"],
                    "count": alt["count"],
                    "top_matches": [
                        {"id": m["id"], "name": m["name"], "data": m["data"][:120]}
                        for m in alt.get("matches", [])
                    ],
                }
            except Exception as exc:
                rec["alt_query_no_initial"] = {"error": f"{type(exc).__name__}: {exc}"}
        records.append(rec)

    # --- 3. Soporte modular N_{alpha,p}(n) mod p, max_n=25, 10 términos ---
    # Extrae nonzero_count (soporte modular real), NO layer_sum.
    for p, alpha in MODULAR_PAIRS:
        summaries, _ = run_unified_recurrence(
            max_n=25, gamma=1, beta=0, alpha=alpha, modulus=p
        )
        nz = [s.nonzero_count for s in summaries]
        # Aserciones de seguridad (valores exactos verificados con el motor)
        if (p, alpha) == (2, 0):
            assert nz[:8] == [1, 3, 3, 9, 3, 9, 9, 27], f"N_(0,2) inesperada: {nz[:8]}"
        if (p, alpha) == (3, 0):
            assert nz[:6] == [1, 3, 6, 3, 9, 18], f"N_(0,3) inesperada: {nz[:6]}"
        records.append(
            oeis_lookup(
                "N_(alpha,p)(n) modular_support",
                {"alpha": alpha, "p": p, "max_n": 25},
                nz,
                10,
            )
        )

    # --- 4. Conteo de nodos negativos M_alpha(n), alpha in {5,6}, max_n=25, 10 términos ---
    for alpha in (5, 6):
        summaries, _ = run_unified_recurrence(max_n=25, gamma=1, beta=0, alpha=alpha)
        neg = [s.negative_count for s in summaries]
        records.append(
            oeis_lookup(
                "M_alpha(n) negative_node_count",
                {"alpha": alpha, "max_n": 25},
                neg,
                10,
            )
        )

    # --- Guardar JSON ---
    out_json = KB / "oeis_audit.json"
    out_json.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")

    # --- Guardar Markdown (tabla) ---
    lines = [
        "# OEIS Audit — OP-2026-01 (T-010 Parte A)",
        "",
        "Secuencias generadas con aritmética exacta (`core/recurrence_engine.py`) y",
        "consultadas en oeis.org vía VPN `127.0.0.1:8888` (`core/oeis_checker.py`).",
        "",
        "| Secuencia | Primeros 8-10 términos | Estado OEIS | Título OEIS |",
        "|---|---|---|---|",
    ]
    for rec in records:
        label = f"{rec['name']} {rec['params']}"
        terms10 = ",".join(str(t) for t in rec["terms_first_15"][:10])
        if rec.get("error"):
            status = "ERROR"
            title = rec["error"][:80]
        elif rec["count"] > 0 and rec["top_matches"]:
            best = rec["top_matches"][0]
            status = f"MATCH {best['id']}"
            title = best["name"]
        else:
            status = "NOT_FOUND"
            title = "—"
        lines.append(f"| {label} | {terms10} | {status} | {title} |")
    (KB / "oeis_audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    n_match = sum(1 for r in records if r.get("count", 0) and r["count"] > 0)
    n_err = sum(1 for r in records if r.get("error"))
    print(f"OK: {len(records)} secuencias auditadas; {n_match} con coincidencia OEIS; {n_err} ERROR.")
    print(f"Escritos: {out_json} y {KB / 'oeis_audit.md'}")


if __name__ == "__main__":
    main()
