#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
core/oeis_checker.py — OEIS Sequence Formatter & VPN-Aware Lookup Utility.

Queries the official OEIS JSON endpoint through the local VPN proxy (127.0.0.1:8888)
to check whether an exact integer sequence already exists in OEIS.
"""
from __future__ import annotations

import json
import urllib.parse
import urllib.request
from typing import Any, Dict, List, Optional, Sequence


DEFAULT_PROXY = "http://127.0.0.1:8888"


def format_oeis_terms(seq: Sequence[int], max_terms: int = 12) -> str:
    """Format the first `max_terms` integers as a comma-separated OEIS query string."""
    return ",".join(str(int(x)) for x in seq[:max_terms])


def query_oeis(
    seq: Sequence[int],
    max_terms: int = 10,
    proxy_url: Optional[str] = DEFAULT_PROXY,
    timeout: int = 15,
) -> Dict[str, Any]:
    """
    Query oeis.org JSON API for an integer sequence via VPN proxy.

    Returns a dictionary with keys: `query`, `count`, `matches` (list of {number, name, data}).
    """
    q_str = format_oeis_terms(seq, max_terms=max_terms)
    url = f"https://oeis.org/search?q={urllib.parse.quote(q_str)}&fmt=json"

    handlers = []
    if proxy_url:
        handlers.append(urllib.request.ProxyHandler({"http": proxy_url, "https": proxy_url}))
    opener = urllib.request.build_opener(*handlers)
    req = urllib.request.Request(url, headers={"User-Agent": "Octet-Pascal-Research/1.0"})

    with opener.open(req, timeout=timeout) as resp:
        payload = json.loads(resp.read().decode("utf-8"))

    results = [] if payload is None else (payload if isinstance(payload, list) else (payload.get("results") or []))
    matches: List[Dict[str, Any]] = []
    for item in results[:5]:
        matches.append(
            {
                "id": f"A{int(item['number']):06d}",
                "name": item.get("name", ""),
                "data": item.get("data", ""),
            }
        )
    return {
        "query": q_str,
        "count": len(results),
        "matches": matches,
    }
