#!/usr/bin/env python3
"""Zero-dependency converter from this repository's sparse MatMulCatalog Layout 2 JSON
(`u_sparse`/`v_sparse`/`w_sparse`, column-major C) to Perminov's dense JSON encoding
(`u`/`v`/`w`, column-major C).

Note on indexing conventions:
  Both formats use the EXACT SAME 0-based index mapping:
    - n = [n1, n2, n3], m = rank
    - A (u): row-major    a_{i,j} -> i * n2 + j
    - B (v): row-major    b_{j,k} -> j * n3 + k
    - C (w): column-major c_{i,k} -> k * n1 + i  (Perminov's convention)
  The only difference is expanding sparse `[flat_index, coeff]` lists into dense zero-filled rows.

Examples:
    # Convert a single scheme to Perminov dense JSON:
    python3 to_perminov_dense.py schemes/4x12x28_m890_Z.json.gz -o 4x12x28_m890_Z_dense.json --verify

    # Convert all 38 schemes into a local directory:
    python3 to_perminov_dense.py --all --out-dir perminov_dense_json --verify
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any


def expand_sparse_rows(sparse_rows: list[list[Any]], width: int) -> list[list[int | str]]:
    out = []
    for row in sparse_rows:
        dense: list[int | str] = [0] * width
        for idx, val in row:
            dense[int(idx)] = val
        out.append(dense)
    return out


def verify_dense_perminov(obj: dict[str, Any]) -> bool:
    """Verify exact Brent tensor identity on dense Perminov JSON (column-major C)."""
    m, n, p = [int(x) for x in obj["n"]]
    R = int(obj["m"])
    A, B, C = m * n, n * p, m * p

    def to_sp_int(rows):
        dens = {1}
        parsed = []
        for row in rows:
            sp = []
            for idx, v in enumerate(row):
                if v == 0 or v == "0":
                    continue
                q = Fraction(v)
                if q != 0:
                    sp.append((idx, q))
                    dens.add(q.denominator)
            parsed.append(sp)
        L = math.lcm(*dens)
        return [[(idx, int(q.numerator * (L // q.denominator))) for idx, q in sp] for sp in parsed], L

    Us, Lu = to_sp_int(obj["u"])
    Vs, Lv = to_sp_int(obj["v"])
    Ws, Lw = to_sp_int(obj["w"])
    by_a: list[list[tuple[int, int]]] = [[] for _ in range(A)]
    for r in range(R):
        for a, uval in Us[r]:
            by_a[a].append((r, uval))
    scale = Lu * Lv * Lw
    for a in range(A):
        i, j = divmod(a, n)
        acc = [0] * (B * C)
        for r, uval in by_a[a]:
            wr = Ws[r]
            for b, vval in Vs[r]:
                uv = uval * vval
                base = b * C
                for c, wval in wr:
                    acc[base + c] += uv * wval
        for k in range(p):
            # Perminov column-major C: c_{i,k} -> k * m + i
            acc[(j * p + k) * C + (k * m + i)] -= scale
        if any(acc):
            return False
    return True


def convert_file(src: Path, dest: Path, verify: bool = False) -> None:
    raw = gzip.decompress(src.read_bytes()) if src.suffix == ".gz" else src.read_bytes()
    d = json.loads(raw.decode("utf-8"))
    m, n, p = [int(x) for x in d["n"]]
    R = int(d["m"])
    assert d.get("c_order", "column-major") == "column-major", f"Unexpected c_order in {src}"

    dense_obj = {
        "n": [m, n, p],
        "m": R,
        "u": expand_sparse_rows(d["u_sparse"], m * n),
        "v": expand_sparse_rows(d["v_sparse"], n * p),
        "w": expand_sparse_rows(d["w_sparse"], m * p),
    }
    if verify:
        if not verify_dense_perminov(dense_obj):
            raise RuntimeError(f"Dense Perminov verification FAILED on {src}!")

    dest.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(dense_obj, separators=(",", ":")).encode("utf-8")
    if dest.suffix == ".gz":
        dest.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    else:
        dest.write_bytes(payload)


def main() -> int:
    ap = argparse.ArgumentParser(description="Convert sparse Layout 2 schemes to Perminov dense JSON.")
    ap.add_argument("input", nargs="?", type=Path, help="Single input .json.gz scheme file.")
    ap.add_argument("-o", "--output", type=Path, help="Output path for single-file conversion.")
    ap.add_argument("--all", action="store_true", help="Convert all 38 schemes listed in matmulcatalog-index.json.")
    ap.add_argument("--out-dir", type=Path, default=Path("perminov_dense"), help="Output directory when using --all.")
    ap.add_argument("--gzip", action="store_true", help="Gzip-compress output files when using --all.")
    ap.add_argument("--verify", action="store_true", help="Verify exact Brent equations on the expanded dense output.")
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    if args.all:
        idx = json.loads((root / "matmulcatalog-index.json").read_text(encoding="utf-8"))
        for i, entry in enumerate(idx["schemes"], 1):
            src = root / entry["path"]
            stem = src.name.replace(".json.gz", "").replace(".json", "")
            dest = args.out_dir / f"{stem}.json{'.gz' if args.gzip else ''}"
            convert_file(src, dest, verify=args.verify)
            print(f"  [{i:2d}/{len(idx['schemes'])}] {src.name} -> {dest}", flush=True)
        print(f"Converted {len(idx['schemes'])} schemes to Perminov dense JSON in {args.out_dir}.")
        return 0

    if not args.input:
        ap.error("Provide an input file or pass --all.")
    dest = args.output or Path(args.input.name.replace(".json.gz", "_dense.json"))
    convert_file(args.input, dest, verify=args.verify)
    print(f"Converted {args.input} -> {dest}{' (verified exact)' if args.verify else ''}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
