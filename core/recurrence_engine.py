#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
core/recurrence_engine.py — Exact Unified SSOT Recurrence Engine for the 3D Octet Truss.

Implements exact arbitrary-precision sliding-window dynamic programming for the
unified 3-parameter elementary-symmetric generating function:

    G_{gamma, beta, alpha}(x, y, z) = 1 / (1 - gamma * e_1 - beta * e_2 + alpha * e_3)

where:
    e_1 = x + y + z          (tetrahedral edges / 1-step forward)
    e_2 = xy + yz + zx       (dual Fluorite upward-tetrahedron channel / 2-step)
    e_3 = xyz                (octahedral void interference / 3-step)

Special cases:
    - SPEC_00 (OP-2026-01): gamma = 1, beta = 0, alpha free (critical alpha_c = 4).
    - SPEC_01 (OP-2026-02): gamma = 1, beta free, alpha = 0 (critical beta_c = -3/4;
      exact integer scaling gamma = 2, beta = -3 multiplies layer n by 2^n).

All calculations use Python arbitrary-precision `int` (or `fractions.Fraction`),
or exact modular reduction `mod p` when `modulus` is specified. Never uses float64/int64.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Optional, Tuple, Union

Scalar = Union[int, Fraction]


@dataclass
class LayerSummary:
    """Summary observables for a single layer n = i + j + k."""
    n: int
    layer_sum: Scalar
    central_value: Optional[Scalar]  # V(m, m, m) when n = 3m, else None
    nonzero_count: int
    positive_count: int
    negative_count: int


def run_unified_recurrence(
    max_n: int,
    gamma: Scalar = 1,
    beta: Scalar = 0,
    alpha: Scalar = 0,
    modulus: Optional[int] = None,
    store_layers: Optional[set[int]] = None,
) -> Tuple[List[LayerSummary], Dict[int, Dict[Tuple[int, int], Scalar]]]:
    """
    Compute exact layer-by-layer values of the unified Octet Truss recurrence
    using an O(n^2) sliding window over layers n-3, n-2, n-1, n.

    Recurrence for (i, j, k) >= 0 with n = i + j + k > 0:
        V(i,j,k) = gamma * [V(i-1,j,k) + V(i,j-1,k) + V(i,j,k-1)]
                 + beta  * [V(i-1,j-1,k) + V(i-1,j,k-1) + V(i,j-1,k-1)]
                 - alpha *  V(i-1,j-1,k-1)

    with V(0, 0, 0) = 1.

    Parameters
    ----------
    max_n : int
        Maximum layer n = i + j + k to compute (inclusive).
    gamma, beta, alpha : int or Fraction
        Exact recurrence weights.
    modulus : int, optional
        If provided (e.g. prime p), all arithmetic is performed modulo `modulus`.
    store_layers : set[int], optional
        Specific layer indices n whose full 2D triangular tables {(i, j): V(i, j, n-i-j)}
        will be returned.

    Returns
    -------
    summaries : list[LayerSummary]
        Observables for n = 0, 1, ..., max_n.
    saved_layers : dict[int, dict[tuple[int, int], Scalar]]
        Requested full layers keyed by n.
    """
    if max_n < 0:
        raise ValueError("max_n must be >= 0")
    if modulus is not None and modulus <= 1:
        raise ValueError("modulus must be an integer >= 2")

    # Sliding window: window[n] maps (i, j) -> V(i, j, n - i - j) for i, j >= 0, i + j <= n
    window: Dict[int, Dict[Tuple[int, int], Scalar]] = {}
    summaries: List[LayerSummary] = []
    saved_layers: Dict[int, Dict[Tuple[int, int], Scalar]] = {}

    zero: Scalar = Fraction(0) if (
        isinstance(gamma, Fraction) or isinstance(beta, Fraction) or isinstance(alpha, Fraction)
    ) else 0
    one: Scalar = Fraction(1) if isinstance(zero, Fraction) else 1
    if modulus is not None:
        one = 1 % modulus

    for n in range(max_n + 1):
        layer: Dict[Tuple[int, int], Scalar] = {}
        if n == 0:
            layer[(0, 0)] = one
        else:
            prev1 = window.get(n - 1, {})
            prev2 = window.get(n - 2, {})
            prev3 = window.get(n - 3, {})

            use_beta = (beta != 0)
            use_alpha = (alpha != 0)

            for i in range(n + 1):
                for j in range(n - i + 1):
                    k = n - i - j
                    val: Scalar = zero

                    if gamma != 0:
                        s1 = (
                            (prev1[(i - 1, j)] if i > 0 else zero)
                            + (prev1[(i, j - 1)] if j > 0 else zero)
                            + (prev1[(i, j)] if k > 0 else zero)
                        )
                        val = val + gamma * s1

                    if use_beta and n >= 2:
                        s2 = (
                            (prev2[(i - 1, j - 1)] if (i > 0 and j > 0) else zero)
                            + (prev2[(i - 1, j)] if (i > 0 and k > 0) else zero)
                            + (prev2[(i, j - 1)] if (j > 0 and k > 0) else zero)
                        )
                        val = val + beta * s2

                    if use_alpha and n >= 3 and i > 0 and j > 0 and k > 0:
                        val = val - alpha * prev3[(i - 1, j - 1)]

                    if modulus is not None:
                        val = int(val) % modulus

                    layer[(i, j)] = val

        window[n] = layer
        # Drop layers older than n - 3 to keep O(n^2) memory
        if (n - 4) in window:
            del window[n - 4]

        if store_layers and n in store_layers:
            saved_layers[n] = dict(layer)

        # Compute summary observables
        layer_sum: Scalar = zero
        nz = 0
        pos = 0
        neg = 0
        for v in layer.values():
            layer_sum = layer_sum + v
            if v != 0:
                nz += 1
                if v > 0:
                    pos += 1
                else:
                    neg += 1
        if modulus is not None:
            layer_sum = int(layer_sum) % modulus

        central_val: Optional[Scalar] = None
        if n % 3 == 0:
            m = n // 3
            central_val = layer[(m, m)]

        summaries.append(
            LayerSummary(
                n=n,
                layer_sum=layer_sum,
                central_value=central_val,
                nonzero_count=nz,
                positive_count=pos,
                negative_count=neg,
            )
        )

    return summaries, saved_layers


def extract_sequences(summaries: List[LayerSummary]) -> Tuple[List[Scalar], List[Scalar]]:
    """Return (S(n), C(m)) lists from a LayerSummary sequence."""
    s_seq = [s.layer_sum for s in summaries]
    c_seq = [s.central_value for s in summaries if s.central_value is not None]
    return s_seq, c_seq
