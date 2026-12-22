#!/usr/bin/env python3
"""Zero-dependency exact rational reproduction script for all 38 records in recipes.json.

Reconstructs any (or all 38) explicit fast matrix multiplication decompositions from
scratch in exact `fractions.Fraction` arithmetic via multi-bud serendipitous products
using published base schemes from `dronperminov/FastMatrixMultiplication` (commit 8e63d70).

Zero third-party dependencies (standard library Python 3 only).

Examples:
    # Reproduce a single record using a local clone of Perminov's repository:
    python3 synthesize.py --perminov-dir /path/to/FastMatrixMultiplication --shape 4x12x28 --verify

    # Automatically fetch only the required base JSON files from GitHub (commit 8e63d70)
    # and reproduce + verify a shape (or all 38 shapes):
    python3 synthesize.py --fetch-bases --shape 4x12x28 --verify
    python3 synthesize.py --fetch-bases --verify --out-dir reproduced_perminov --out-format perminov
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sys
import time
import urllib.request
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Any

PERMINOV_RAW_BASE = "https://raw.githubusercontent.com/dronperminov/FastMatrixMultiplication"


def load_perminov_exact(path: Path) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]]:
    """Load a Perminov-encoded dense JSON scheme into exact Fractions with row-major C internally."""
    d = json.loads(path.read_text(encoding="utf-8"))
    m, n, p = [int(x) for x in d["n"]]
    R = int(d["m"])
    U = [[Fraction(x) for x in row] for row in d["u"]]
    V = [[Fraction(x) for x in row] for row in d["v"]]
    # Perminov stores w in column-major C order: c_ik -> k*m + i. Convert to internal row-major i*p + k.
    W = []
    for r in range(R):
        row = [Fraction(0)] * (m * p)
        w_r = d["w"][r]
        for k in range(p):
            for i in range(m):
                row[i * p + k] = Fraction(w_r[k * m + i])
        W.append(row)
    return U, V, W, (m, n, p)


def naive_scheme_exact(m: int, n: int, p: int) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]]:
    """Schoolbook exact bilinear scheme for <m, n, p> of rank m*n*p."""
    U, V, W = [], [], []
    for i in range(m):
        for j in range(n):
            for k in range(p):
                u = [Fraction(0)] * (m * n)
                u[i * n + j] = Fraction(1)
                v = [Fraction(0)] * (n * p)
                v[j * p + k] = Fraction(1)
                w = [Fraction(0)] * (m * p)
                w[i * p + k] = Fraction(1)
                U.append(u)
                V.append(v)
                W.append(w)
    return U, V, W, (m, n, p)


def permute_exact(
    U: list[list[Fraction]],
    V: list[list[Fraction]],
    W: list[list[Fraction]],
    dims: tuple[int, int, int],
    target_dims: tuple[int, int, int],
) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]]]:
    """Apply exact S_3 tensor symmetry (cyclic trace permutations + matrix transposition) to match target_dims."""
    m, n, p = dims
    R = len(U)

    def tr(M: list[list[Fraction]], a: int, b: int) -> list[list[Fraction]]:
        out = []
        for r in range(R):
            row = [Fraction(0)] * (a * b)
            mr = M[r]
            for i in range(a):
                for j in range(b):
                    row[j * a + i] = mr[i * b + j]
            out.append(row)
        return out

    def cyc(u, v, w, a, b, c):
        return v, tr(w, a, c), tr(u, a, b), (b, c, a)

    def transp(u, v, w, a, b, c):
        return tr(v, b, c), tr(u, a, b), tr(w, a, c), (c, b, a)

    cands = [(U, V, W, (m, n, p))]
    u1, v1, w1, d1 = cyc(U, V, W, m, n, p)
    cands.append((u1, v1, w1, d1))
    u2, v2, w2, d2 = cyc(u1, v1, w1, *d1)
    cands.append((u2, v2, w2, d2))
    for u, v, w, d in list(cands):
        cands.append(transp(u, v, w, *d))
    for u, v, w, d in cands:
        if d == target_dims:
            return u, v, w
    raise ValueError(f"Cannot permute {dims} to {target_dims}")


def kron_sparse(vec1: list[Fraction], r1: int, c1: int, vec2: list[Fraction], r2: int, c2: int) -> list[tuple[int, Fraction]]:
    """Exact sparse Kronecker product of two flattened row-major matrices."""
    nz1 = [(idx // c1, idx % c1, v) for idx, v in enumerate(vec1) if v != 0]
    nz2 = [(idx // c2, idx % c2, v) for idx, v in enumerate(vec2) if v != 0]
    C = c1 * c2
    out = []
    for i1, j1, v1 in nz1:
        r_base = i1 * r2
        c_base = j1 * c2
        for i2, j2, v2 in nz2:
            out.append(((r_base + i2) * C + (c_base + j2), v1 * v2))
    return out


def sparse_to_dense(pairs: list[tuple[int, Fraction]], length: int) -> list[Fraction]:
    row = [Fraction(0)] * length
    for idx, val in pairs:
        row[idx] += val
    return row


def resolve_base_file(relpath: str, base_dir: Path, commit: str, fetch: bool) -> Path:
    dest = base_dir / relpath
    if dest.exists():
        return dest
    if not fetch:
        raise FileNotFoundError(
            f"Missing base scheme {dest}. Pass --perminov-dir pointing to a clone of "
            f"dronperminov/FastMatrixMultiplication (commit {commit}) or pass --fetch-bases."
        )
    url = f"{PERMINOV_RAW_BASE}/{commit}/{relpath}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "fmm-records-2026-synthesizer"})
    dest.write_bytes(urllib.request.urlopen(req, timeout=20).read())
    return dest


def load_base_for_dims(
    relpath: str,
    target_dims: tuple[int, int, int],
    base_dir: Path,
    commit: str,
    fetch: bool,
) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]]:
    if relpath == "naive":
        return naive_scheme_exact(*target_dims)
    fp = resolve_base_file(relpath, base_dir, commit, fetch)
    U, V, W, d = load_perminov_exact(fp)
    if d != target_dims:
        U, V, W = permute_exact(U, V, W, d, target_dims)
    return U, V, W, target_dims


def multi_bud_serendipitous_product(
    s1: tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]],
    s2: tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]],
    s3_lookup: dict[tuple[int, int], tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]]],
) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], tuple[int, int, int]]:
    """Exact multi-bud serendipitous product S1 ⊗_S S2 across all three axes (U, V, W).

    Algorithm:
      1. Across each axis ax in {0 (U), 1 (V), 2 (W)}, group rank-1 components of S1 whose
         factor rows on axis `ax` are collinear (row_i = lambda_i * row_{i0}, lambda_i != 0).
      2. For each collinear group of size sz >= 2 where a lower-rank substitution scheme
         S3 exists for the expanded block shape ((m2, n2, sz*p2) for U, (sz*m2, n2, p2) for V,
         or (m2, sz*n2, p2) for W), score by savings-per-bud (sz*R2 - R3)/sz.
      3. Greedily select a maximal set of mutually disjoint bud groups (no component index
         of S1 is used more than once).
      4. Emit standard Kronecker products for all ungrouped components of S1, and emit exact
         coupled block-substituted products for each selected bud group.
      5. Permute the result into canonical sorted format (m <= n <= p) and drop any exact zeros.
    """
    U1, V1, W1, (m1, n1, p1) = s1
    U2, V2, W2, (m2, n2, p2) = s2
    R1, R2 = len(U1), len(U2)
    M, N, P = m1 * m2, n1 * n2, p1 * p2

    cand_groups = []
    for ax, mat in ((0, U1), (1, V1), (2, W1)):
        buckets: dict[tuple[Fraction, ...], list[tuple[int, Fraction]]] = defaultdict(list)
        for idx, row in enumerate(mat):
            nz = next((x for x in row if x != 0), None)
            if nz is None:
                continue
            buckets[tuple(x / nz for x in row)].append((idx, nz))
        for grp in buckets.values():
            if len(grp) < 2:
                continue
            for sz in range(2, min(len(grp), 6) + 1):
                s3 = s3_lookup.get((ax, sz))
                if s3 is None:
                    continue
                r3 = len(s3[0])
                sav = sz * R2 - r3
                if sav > 0:
                    cand_groups.append((sav / sz, sav, ax, grp[:sz], s3))

    cand_groups.sort(key=lambda x: (-x[0], -x[1]))
    used: set[int] = set()
    chosen = []
    for _, _, ax, grp, s3 in cand_groups:
        idxs = [g[0] for g in grp]
        if any(i in used for i in idxs):
            continue
        used.update(idxs)
        base_nz = grp[0][1]
        norm_grp = [(i, nz / base_nz) for i, nz in grp]
        chosen.append((ax, norm_grp, s3))

    U_out, V_out, W_out = [], [], []
    # Standard Kronecker components for ungrouped terms of S1
    for i1 in range(R1):
        if i1 in used:
            continue
        for i2 in range(R2):
            U_out.append(sparse_to_dense(kron_sparse(U1[i1], m1, n1, U2[i2], m2, n2), M * N))
            V_out.append(sparse_to_dense(kron_sparse(V1[i1], n1, p1, V2[i2], n2, p2), N * P))
            W_out.append(sparse_to_dense(kron_sparse(W1[i1], m1, p1, W2[i2], m2, p2), M * P))

    # Multi-bud substituted components
    for ax, grp, s3 in chosen:
        U3, V3, W3, (m3, n3, p3) = s3
        i0 = grp[0][0]
        for i3 in range(len(U3)):
            if ax == 0:
                u_new = sparse_to_dense(kron_sparse(U1[i0], m1, n1, U3[i3], m2, n2), M * N)
                v_acc = [Fraction(0)] * (N * P)
                w_acc = [Fraction(0)] * (M * P)
                for t, (idx1, sc) in enumerate(grp):
                    v3_b = [V3[i3][r * p3 + (t * p2 + c)] for r in range(n2) for c in range(p2)]
                    w3_b = [W3[i3][r * p3 + (t * p2 + c)] for r in range(m2) for c in range(p2)]
                    for q, val in kron_sparse(V1[idx1], n1, p1, v3_b, n2, p2):
                        v_acc[q] += sc * val
                    for q, val in kron_sparse(W1[idx1], m1, p1, w3_b, m2, p2):
                        w_acc[q] += val
                U_out.append(u_new)
                V_out.append(v_acc)
                W_out.append(w_acc)
            elif ax == 1:
                u_acc = [Fraction(0)] * (M * N)
                v_new = sparse_to_dense(kron_sparse(V1[i0], n1, p1, V3[i3], n2, p2), N * P)
                w_acc = [Fraction(0)] * (M * P)
                for t, (idx1, sc) in enumerate(grp):
                    u3_b = [U3[i3][(t * m2 + r) * n2 + c] for r in range(m2) for c in range(n2)]
                    w3_b = [W3[i3][(t * m2 + r) * p2 + c] for r in range(m2) for c in range(p2)]
                    for q, val in kron_sparse(U1[idx1], m1, n1, u3_b, m2, n2):
                        u_acc[q] += sc * val
                    for q, val in kron_sparse(W1[idx1], m1, p1, w3_b, m2, p2):
                        w_acc[q] += val
                U_out.append(u_acc)
                V_out.append(v_new)
                W_out.append(w_acc)
            else:
                u_acc = [Fraction(0)] * (M * N)
                v_acc = [Fraction(0)] * (N * P)
                w_new = sparse_to_dense(kron_sparse(W1[i0], m1, p1, W3[i3], m2, p2), M * P)
                for t, (idx1, sc) in enumerate(grp):
                    u3_b = [U3[i3][r * n3 + (t * n2 + c)] for r in range(m2) for c in range(n2)]
                    v3_b = [V3[i3][(t * n2 + r) * p2 + c] for r in range(n2) for c in range(p2)]
                    for q, val in kron_sparse(U1[idx1], m1, n1, u3_b, m2, n2):
                        u_acc[q] += sc * val
                    for q, val in kron_sparse(V1[idx1], n1, p1, v3_b, n2, p2):
                        v_acc[q] += val
                U_out.append(u_acc)
                V_out.append(v_acc)
                W_out.append(w_new)

    canon = tuple(sorted((M, N, P)))
    if (M, N, P) != canon:
        U_out, V_out, W_out = permute_exact(U_out, V_out, W_out, (M, N, P), canon)

    alive = [
        r for r in range(len(U_out))
        if any(x != 0 for x in U_out[r]) and any(x != 0 for x in V_out[r]) and any(x != 0 for x in W_out[r])
    ]
    return [U_out[r] for r in alive], [V_out[r] for r in alive], [W_out[r] for r in alive], canon


def verify_exact_cleared(U: list[list[Fraction]], V: list[list[Fraction]], W: list[list[Fraction]], dims: tuple[int, int, int]) -> bool:
    """Zero-dependency exact arbitrary-precision Brent tensor verification (row-major C)."""
    m, n, p = dims
    R = len(U)
    A, B, C = m * n, n * p, m * p

    def to_sparse_int(rows):
        dens = {1}
        parsed = []
        for row in rows:
            sp = [(i, x) for i, x in enumerate(row) if x != 0]
            for _, x in sp:
                dens.add(x.denominator)
            parsed.append(sp)
        L = math.lcm(*dens)
        return [[(i, int(x.numerator * (L // x.denominator))) for i, x in sp] for sp in parsed], L

    Us, Lu = to_sparse_int(U)
    Vs, Lv = to_sparse_int(V)
    Ws, Lw = to_sparse_int(W)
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
            acc[(j * p + k) * C + (i * p + k)] -= scale
        if any(acc):
            return False
    return True


def fmt_coeff(q: Fraction) -> int | str:
    return int(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def export_scheme(U, V, W, dims: tuple[int, int, int], out_path: Path, fmt: str) -> None:
    """Export scheme in either dense Perminov JSON (`u/v/w`, column-major C) or sparse MatMulCatalog Layout 2."""
    m, n, p = dims
    R = len(U)
    # Convert internal row-major W (i*p + k) -> Perminov column-major C (k*m + i)
    if fmt == "perminov":
        w_col = []
        for r in range(R):
            row = [0] * (m * p)
            wr = W[r]
            for k in range(p):
                for i in range(m):
                    row[k * m + i] = fmt_coeff(wr[i * p + k])
            w_col.append(row)
        obj = {
            "n": [m, n, p],
            "m": R,
            "u": [[fmt_coeff(x) for x in row] for row in U],
            "v": [[fmt_coeff(x) for x in row] for row in V],
            "w": w_col,
        }
    else:
        w_sp = []
        for r in range(R):
            wr = W[r]
            col_entries = []
            for k in range(p):
                for i in range(m):
                    q = wr[i * p + k]
                    if q != 0:
                        col_entries.append([k * m + i, fmt_coeff(q)])
            w_sp.append(col_entries)
        obj = {
            "n": [m, n, p],
            "m": R,
            "c_order": "column-major",
            "commutative": False,
            "u_sparse": [[[idx, fmt_coeff(q)] for idx, q in enumerate(row) if q != 0] for row in U],
            "v_sparse": [[[idx, fmt_coeff(q)] for idx, q in enumerate(row) if q != 0] for row in V],
            "w_sparse": w_sp,
        }

    raw = json.dumps(obj, separators=(",", ":")).encode("utf-8")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.suffix == ".gz":
        out_path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    else:
        out_path.write_bytes(raw)


def main() -> int:
    ap = argparse.ArgumentParser(description="Reproduce all 38 exact FMM records from recipes.json.")
    ap.add_argument("--perminov-dir", type=Path, default=None, help="Path to local dronperminov/FastMatrixMultiplication clone.")
    ap.add_argument("--fetch-bases", action="store_true", help="Auto-fetch required base schemes from GitHub commit 8e63d70 into ./_bases_cache.")
    ap.add_argument("--shape", default=None, help="Reproduce only a single shape, e.g. 4x12x28.")
    ap.add_argument("--verify", action="store_true", help="Run exact zero-dependency Brent tensor check on every reproduced scheme.")
    ap.add_argument("--out-dir", type=Path, default=None, help="Optional directory to write reproduced scheme files.")
    ap.add_argument("--out-format", choices=["perminov", "sparse"], default="perminov", help="Output JSON format when --out-dir is set.")
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    data = json.loads((root / "recipes.json").read_text(encoding="utf-8"))
    commit = data["perminov_commit"]
    base_dir = args.perminov_dir if args.perminov_dir is not None else (root / "_bases_cache")

    recipes = data["recipes"]
    if args.shape:
        recipes = [r for r in recipes if r["shape"] == args.shape]
        if not recipes:
            print(f"No recipe found for shape {args.shape}", file=sys.stderr)
            return 2

    ax_to_idx = {"U": 0, "V": 1, "W": 2}
    print(f"Reproducing {len(recipes)} exact multi-bud serendipitous scheme(s) from commit {commit}...", flush=True)
    t_all = time.perf_counter()

    for i, rec in enumerate(recipes, 1):
        t0 = time.perf_counter()
        s1_path = resolve_base_file(rec["s1_relpath"], base_dir, commit, args.fetch_bases)
        s1 = load_perminov_exact(s1_path)
        s2_dims = tuple(rec["s2_dims"])
        s2 = load_base_for_dims(rec["s2_relpath"], s2_dims, base_dir, commit, args.fetch_bases)

        s3_lookup: dict[tuple[int, int], Any] = {}
        for sub in rec["s3_substitutions"]:
            ax = ax_to_idx[sub["axis"]]
            sz = int(sub["bud_size"])
            if (ax, sz) not in s3_lookup:
                s3_lookup[(ax, sz)] = load_base_for_dims(
                    sub["s3_relpath"], tuple(sub["s3_dims"]), base_dir, commit, args.fetch_bases
                )

        U, V, W, canon = multi_bud_serendipitous_product(s1, s2, s3_lookup)
        assert list(canon) == rec["format"], f"Shape mismatch: {canon} vs {rec['format']}"
        assert len(U) == rec["rank"], f"Rank mismatch on {rec['shape']}: got {len(U)}, expected {rec['rank']}"

        ok_str = ""
        if args.verify:
            ok = verify_exact_cleared(U, V, W, canon)
            if not ok:
                print(f"  [FAIL] {rec['shape']} R={len(U)} failed exact Brent check!", file=sys.stderr)
                return 1
            ok_str = " | EXACT_BRENT=PASS"

        if args.out_dir is not None:
            ext = ".json" if args.out_format == "perminov" else ".json.gz"
            out_file = args.out_dir / f"{rec['shape']}_m{len(U)}_{rec['class']}{ext}"
            export_scheme(U, V, W, canon, out_file, args.out_format)

        dt = time.perf_counter() - t0
        print(
            f"  [{i:2d}/{len(recipes)}] REPRODUCED {rec['shape']:9s} R={len(U):4d} ({rec['class']}) "
            f"via {rec['bud_groups']:2d} buds{ok_str} ({dt:.2f}s)",
            flush=True,
        )

    print(f"\nALL {len(recipes)}/{len(recipes)} SCHEMES REPRODUCED EXACTLY in {time.perf_counter() - t_all:.2f}s.", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
