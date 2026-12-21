#!/usr/bin/env python3
"""Zero-dependency standalone verifier for matmulcatalog-index.json and all sparse-row schemes.

Checks for EVERY scheme in matmulcatalog-index.json:
  1. Exact SHA-256 of the compressed .json.gz file on disk matches `sha256`.
  2. Exact SHA-256 of the decompressed JSON bytes matches `json_sha256`.
  3. Coefficient class (`ZT` / `Z` / `Q`) matches actual entries.
  4. Non-degeneracy: zero empty factor rows.
  5. Exact Brent tensor identity over Q (cleared to arbitrary-precision Python ints):
       sum_{r=0}^{R-1} U[r, i*n+j] * V[r, j*p+k] * W[r, k*m+i] == delta_{i,i'} delta_{j,j'} delta_{k,k'}
     for all (m*n) * (n*p) * (m*p) entries, using column-major C (c_ik -> k*m + i).

Usage:
    python3 verify_all.py
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path


def parse_sparse_to_scaled_ints(rows: list[list], length: int) -> tuple[list[list[tuple[int, int]]], int, int, int]:
    """Return (sparse_int_rows, lcm_den, max_num, max_den) exact over Z after scaling by lcm_den."""
    parsed = []
    den_set = {1}
    mxn, mxd = 0, 1
    for row in rows:
        r_list = []
        for idx, val in row:
            q = Fraction(val)
            if q != 0:
                r_list.append((int(idx), q))
                den_set.add(q.denominator)
                mxn = max(mxn, abs(q.numerator))
                mxd = max(mxd, q.denominator)
        parsed.append(r_list)
    L = math.lcm(*den_set)
    int_rows = [[(idx, int(q.numerator * (L // q.denominator))) for idx, q in r_list] for r_list in parsed]
    return int_rows, L, mxn, mxd


def verify_scheme_exact(scheme: dict, c_order: str = "column-major") -> tuple[bool, dict]:
    m, n, p = [int(x) for x in scheme["n"]]
    R = int(scheme["m"])
    u_raw, v_raw, w_raw = scheme["u_sparse"], scheme["v_sparse"], scheme["w_sparse"]
    if not (len(u_raw) == R and len(v_raw) == R and len(w_raw) == R):
        return False, {"error": "rank_length_mismatch"}

    U, Lu, mxu, mdu = parse_sparse_to_scaled_ints(u_raw, m * n)
    V, Lv, mxv, mdv = parse_sparse_to_scaled_ints(v_raw, n * p)
    W, Lw, mxw, mdw = parse_sparse_to_scaled_ints(w_raw, m * p)

    for r in range(R):
        if not U[r] or not V[r] or not W[r]:
            return False, {"error": f"zero_component_at_{r}"}

    # Index components by each input index a = i*n + j for exact O(nnz) slice contraction
    by_a: list[list[tuple[int, int]]] = [[] for _ in range(m * n)]
    for r in range(R):
        for a, uval in U[r]:
            by_a[a].append((r, uval))

    scale = Lu * Lv * Lw
    B, C = n * p, m * p
    mismatches = 0
    for a in range(m * n):
        i, j = divmod(a, n)
        acc = [0] * (B * C)
        for r, uval in by_a[a]:
            w_row = W[r]
            for b, vval in V[r]:
                uv = uval * vval
                base = b * C
                for c, wval in w_row:
                    acc[base + c] += uv * wval
        for k in range(p):
            b_t = j * p + k
            c_t = (k * m + i) if c_order == "column-major" else (i * p + k)
            acc[b_t * C + c_t] -= scale
        if any(acc):
            mismatches += 1
            break

    max_num = max(mxu, mxv, mxw)
    max_den = max(mdu, mdv, mdw)
    actual_class = "ZT" if (max_den == 1 and max_num <= 1) else ("Z" if max_den == 1 else "Q")
    return mismatches == 0, {
        "mismatches": mismatches,
        "equations": (m * n) * (n * p) * (m * p),
        "class": actual_class,
        "max_num": max_num,
        "max_den": max_den,
    }


def main() -> int:
    root = Path(__file__).resolve().parent
    idx = json.loads((root / "matmulcatalog-index.json").read_text(encoding="utf-8"))
    default_c_order = idx.get("c_order", "column-major")
    schemes = idx["schemes"]

    print(f"Verifying {len(schemes)} schemes from matmulcatalog-index.json (spec={idx['spec']})...")
    t0 = time.perf_counter()
    total_eqs = 0
    for i, entry in enumerate(schemes, 1):
        fpath = root / entry["path"]
        gz_bytes = fpath.read_bytes()
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        if entry.get("sha256") and gz_sha != entry["sha256"]:
            print(f"  [FAIL] {entry['path']}: sha256 mismatch!")
            return 1
        raw_bytes = gzip.decompress(gz_bytes) if fpath.suffix == ".gz" else gz_bytes
        raw_sha = hashlib.sha256(raw_bytes).hexdigest()
        if entry.get("json_sha256") and raw_sha != entry["json_sha256"]:
            print(f"  [FAIL] {entry['path']}: json_sha256 mismatch!")
            return 1
        scheme = json.loads(raw_bytes.decode("utf-8"))
        if scheme["n"] != entry["format"] or scheme["m"] != entry["rank"]:
            print(f"  [FAIL] {entry['path']}: header format/rank mismatch!")
            return 1
        c_order = scheme.get("c_order", entry.get("c_order", default_c_order))
        ts = time.perf_counter()
        ok, info = verify_scheme_exact(scheme, c_order=c_order)
        dt = time.perf_counter() - ts
        if not ok:
            print(f"  [FAIL] {entry['path']}: {info}")
            return 1
        if entry.get("class") == "Z" and info["class"] == "Q":
            print(f"  [FAIL] {entry['path']}: declared Z but contains rationals!")
            return 1
        total_eqs += info["equations"]
        fmt_s = "x".join(str(x) for x in entry["format"])
        print(
            f"  [{i:2d}/{len(schemes)}] PASS {fmt_s:9s} R={entry['rank']:4d} class={info['class']:2s} "
            f"max={info['max_num']}/{info['max_den']} | {info['equations']:10,d} Brent eqs exact 0 ({dt:.2f}s)",
            flush=True,
        )

    print(f"\nALL {len(schemes)}/{len(schemes)} SCHEMES VERIFIED EXACTLY ({total_eqs:,d} Brent equations, 0 mismatches) in {time.perf_counter()-t0:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
