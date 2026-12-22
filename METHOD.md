# Methodology, Encoding Specification & Reproducibility Note

This technical note documents (1) the exact algebraic construction (**multi-bud serendipitous products**) used to obtain all 38 matrix multiplication rank records in this repository, (2) the exact JSON encoding and its relationship to Perminov's convention, and (3) how to reproduce and verify every decomposition from published base schemes using zero third-party dependencies.

---

## 1. Mathematical Construction: Multi-Bud Serendipitous Products

A non-commutative bilinear matrix multiplication scheme of rank $R$ for format $\langle m, n, p \rangle$ over $\mathbb{Q}$ (or $\mathbb{Z}$) consists of factor matrices $U \in \mathbb{Q}^{R \times mn}$, $V \in \mathbb{Q}^{R \times np}$, and $W \in \mathbb{Q}^{R \times mp}$ satisfying the Brent tensor identity:
$$\sum_{r=0}^{R-1} U_{r,\, (i,j)} \, V_{r,\, (j',k')} \, W_{r,\, (i'',k'')} = \delta_{i,i''}\,\delta_{j,j'}\,\delta_{k',k''}$$
for all $0 \le i, i'' < m$, $0 \le j, j' < n$, and $0 \le k', k'' < p$.

### Standard Kronecker Product vs. Multi-Bud Substitution

Given two exact base schemes:
- $S_1 = (U^{(1)}, V^{(1)}, W^{(1)})$ for $\langle m_1, n_1, p_1 : R_1 \rangle$, and
- $S_2 = (U^{(2)}, V^{(2)}, W^{(2)})$ for $\langle m_2, n_2, p_2 : R_2 \rangle$,

their standard Kronecker product $S_1 \otimes S_2$ computes $\langle m_1 m_2, n_1 n_2, p_1 p_2 \rangle$ in $R_1 R_2$ multiplications.

Now suppose $S_1$ contains a **collinear bud group** of size $k \ge 2$ on one tensor axis—for instance, on the $U$-axis, $k$ distinct component indices $I = \{i_0, i_1, \dots, i_{k-1}\} \subset \{0, \dots, R_1 - 1\}$ whose $U^{(1)}$-rows are proportional:
$$U^{(1)}_{i_t} = \lambda_t \, U^{(1)}_{i_0}, \qquad \lambda_t \in \mathbb{Q}^\times \quad (t = 0, \dots, k-1, \;\; \lambda_0 = 1).$$

In the naive Kronecker product $S_1 \otimes S_2$, the $k$ outer terms in $I$ contribute $k R_2$ rank-1 terms whose $A$-factors all share the exact same outer factor $U^{(1)}_{i_0}$:
$$\sum_{t=0}^{k-1} \sum_{r_2=0}^{R_2-1} \bigl(U^{(1)}_{i_0} \otimes U^{(2)}_{r_2}\bigr) \otimes \bigl(\lambda_t V^{(1)}_{i_t} \otimes V^{(2)}_{r_2}\bigr) \otimes \bigl(W^{(1)}_{i_t} \otimes W^{(2)}_{r_2}\bigr).$$
Because $U^{(1)}_{i_0}$ factors out cleanly, the remaining $k$ independent $\langle m_2, n_2, p_2 \rangle$ sub-problems share the same left operand $m_2 \times n_2$ block and can be fused into **one** rectangular $\langle m_2, n_2, k p_2 \rangle$ matrix product! Substituting any exact base scheme $S_3 = (U^{(3)}, V^{(3)}, W^{(3)})$ of rank $R_3 < k R_2$ for $\langle m_2, n_2, k p_2 \rangle$ replaces those $k R_2$ terms by $R_3$ exact rank-1 terms:
$$u^{\text{new}}_{r_3} = U^{(1)}_{i_0} \otimes U^{(3)}_{r_3}, \quad
v^{\text{new}}_{r_3} = \sum_{t=0}^{k-1} \lambda_t \bigl(V^{(1)}_{i_t} \otimes V^{(3)}_{r_3,\, t}\bigr), \quad
w^{\text{new}}_{r_3} = \sum_{t=0}^{k-1} \bigl(W^{(1)}_{i_t} \otimes W^{(3)}_{r_3,\, t}\bigr),$$
where $V^{(3)}_{r_3,\, t}$ and $W^{(3)}_{r_3,\, t}$ denote the $t$-th $n_2 \times p_2$ and $m_2 \times p_2$ slices of $V^{(3)}_{r_3}$ and $W^{(3)}_{r_3}$, saving $k R_2 - R_3$ multiplications with **exact algebraic equality**.

By $S_3$ cyclic symmetry of the matrix multiplication tensor, identical exact substitutions apply to collinear bud groups on:
- the **$V$-axis** using $S_3$ of shape $\langle k m_2, n_2, p_2 : R_3 \rangle$, and
- the **$W$-axis** using $S_3$ of shape $\langle m_2, k n_2, p_2 : R_3 \rangle$.

### Simultaneous Multi-Axis Disjoint Packing

Because collinear bud groups on distinct subsets of $\{0, \dots, R_1 - 1\}$ act on disjoint summands of the bilinear tensor, **multiple bud groups across all three axes $(U, V, W)$ can be substituted simultaneously** provided their component index sets $I_1, I_2, \dots, I_G \subset \{0, \dots, R_1 - 1\}$ are pairwise disjoint. The resulting exact rank is:
$$R \;=\; R_1 R_2 \;-\; \sum_{g=1}^{G} \bigl(|I_g| R_2 - R_{3,g}\bigr).$$

In our search, we:
1. Indexed all published base decompositions (including high-bud `serendipitous_base` schemes) from [`dronperminov/FastMatrixMultiplication`](https://github.com/dronperminov/FastMatrixMultiplication) (commit `8e63d70`).
2. Enumerated candidate pairs $(S_1, S_2)$ across all $S_3 \times \mathbb{Z}_2$ dimension orientations producing sorted canonical formats $\langle m, n, p \rangle$ with $\max(m, n, p) \le 32$.
3. For each $(S_1, S_2)$, enumerated all collinear bud groups of size $2 \le k \le 6$ across all three axes $(U, V, W)$, scored each candidate substitution by savings per bud $(k R_2 - R_3)/k$, and selected a maximal disjoint set of substitutions greedily (respecting ring filters `ZT` $\to$ `Z` $\to$ `Q` to prefer pure-integer solutions whenever they match the lowest achievable rank).
4. Filtered strictly against the **unified 6-registry + complete $32 \times 32 \times 32$ constructive DP-closure floor** (combining University of Lille `fmm.univ-lille.fr`, MatMulCatalog `solven.eu/matmulcatalog`, Perminov, Zortex 438-format corpus, Aviv Orly, and Cloudroom, closed under all block sums, Kronecker products, and projections up to $32^3$).
5. Executed every surviving construction purely in Python `fractions.Fraction` arithmetic (zero floating-point operations at any stage).

---

## 2. JSON Encoding & Relationship to Perminov's Format

All 38 scheme files in `schemes/{n}x{m}x{p}_m{rank}_{class}.json.gz` use the **exact same algebraic and 0-based index conventions as Perminov (`dronperminov/FastMatrixMultiplication`)**:

| Field / Matrix | Convention | Index Formula (0-based) |
| :--- | :--- | :--- |
| Format | `"n": [n1, n2, n3]` | $A$ is $n_1 \times n_2$, $B$ is $n_2 \times n_3$, $C$ is $n_1 \times n_3$ |
| Rank | `"m": R` | $R$ bilinear products ($0 \le r < R$) |
| Left operand $A$ (`u`) | **Row-major** | $a_{i,j} \mapsto i \cdot n_2 + j$ |
| Right operand $B$ (`v`) | **Row-major** | $b_{j,k} \mapsto j \cdot n_3 + k$ |
| Output $C$ (`w`) | **Column-major** (`c_order: "column-major"`) | $c_{i,k} \mapsto k \cdot n_1 + i$ *(Perminov's convention)* |

The **only structural difference** from Perminov's original dense files (`"u"`, `"v"`, `"w"`) is **sparse row storage** (**MatMulCatalog Layout 2, `sparse-rows`**) to keep the $\le 32$ schemes compact (`4.97 MB` total):
- `"u_sparse"`, `"v_sparse"`, `"w_sparse"` are lists of $R$ rows, where each row lists only its non-zero entries as `[flat_index, coefficient]` pairs.
- Coefficients are exact JSON integers (`int`) for `Z`, or exact reduced fraction strings (`"a/b"`) for `Q`.

To expand any scheme (or all 38 schemes) into **exact Perminov dense JSON** (`"n"`, `"m"`, `"u"`, `"v"`, `"w"`):
```bash
python3 to_perminov_dense.py schemes/4x12x28_m890_Z.json.gz -o 4x12x28_m890_Z_dense.json --verify
# Or expand all 38 schemes at once:
python3 to_perminov_dense.py --all --out-dir perminov_dense --verify
```

---

## 3. Complete Reproducibility & Independent Verification

Every single record can be both **verified** directly from `schemes/*.json.gz` and **reproduced from scratch** from `recipes.json` + Perminov's base schemes with **zero third-party dependencies** (stock Python 3 only):

```bash
# 1. Verify SHA-256 checksums and all 252,692,412 Brent equations on the published schemes:
python3 verify_all.py

# 2. Reproduce any (or all 38) schemes from scratch from Perminov commit 8e63d70:
python3 synthesize.py --perminov-dir /path/to/FastMatrixMultiplication --verify
# Or auto-fetch only the required upstream base files into ./_bases_cache/:
python3 synthesize.py --fetch-bases --shape 4x12x28 --verify
```

Before publication, every decomposition additionally passed:
1. Zero-dependency pure-Python exact contraction (`verify_all.py`: `252,692,412` scalar Brent equations, `0` mismatches).
2. Independent SymPy exact algebraic verification (`DomainMatrix` over `ZZ` / symbolic identity `C_alg(A,B) - A*B == 0`).
3. A 6-check adversarial invariance and non-degeneracy audit (zero-component check, collinear-pair collapse check, random unimodular $GL(m,\mathbb{Z}) \times GL(n,\mathbb{Z}) \times GL(p,\mathbb{Z})$ gauge invariance, cyclic permutation invariance, transpose invariance, and rank permutation/scaling invariance).

---

## 4. Acknowledgments & Citation

All base decompositions $S_1, S_2, S_3$ are credited to [`dronperminov/FastMatrixMultiplication`](https://github.com/dronperminov/FastMatrixMultiplication) (commit `8e63d70`) and the upstream authors curated therein. Exact upstream file paths for every record are itemized in `recipes.json` and `matmulcatalog-index.json`.

```bibtex
@misc{Zelaya:2026aa,
  author       = {Rio Zelaya},
  title        = {Explicit Fast Matrix Multiplication Rank Records (2026)},
  year         = {2026},
  howpublished = {\url{https://github.com/riorio3/fmm-records-2026}},
  note         = {38 verified exact Z/Q non-commutative decompositions via multi-bud serendipitous products; CC-BY-4.0}
}
```
