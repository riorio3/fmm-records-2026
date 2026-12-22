# Explicit Fast Matrix Multiplication Rank Records (2026)

This repository publishes **38 explicit, exact non-commutative bilinear matrix multiplication schemes** (`20` over pure integers $\mathbb{Z}$ and `18` over exact rationals $\mathbb{Q}$) improving the state-of-the-art tensor rank upper bounds in the `<= 32` rectangular frontier.

Every scheme strictly beats the unified 6-registry floor as of December 20–21, 2026 (University of Lille `fmm.univ-lille.fr`, MatMulCatalog `solven.eu/matmulcatalog`, Perminov `FastMatrixMultiplication`, Zortex 438-format corpus, Aviv Orly, and Cloudroom) **closed under all block sums, Kronecker products, and projections up to `32×32×32`**.

## Summary
- **Primary certified rank records:** **38** (`20` pure integer `Z`, `18` exact rational `Q`)
- **Direct multiplications saved vs. unified 6-registry `32³` DP floor:** **`-404`**
- **Direct multiplications saved vs. live University of Lille (`fmm.univ-lille.fr`):** **`-1084`**
- **Formats beating Zortex Dec 2026 certified bounds:** **10**
- **Total catalog shapes improved (with constructive block-sum closure up to `32³`):** **76** (`38` secondary shapes, **`-737`** cumulative multiplications saved)
- **Bundle size:** `4.97 MB` compressed (`schemes/{n}x{m}x{p}_m{rank}_{class}.json.gz`)
- **Format & Index:** MatMulCatalog `matmulcatalog-index/1`, Layout 2 (`sparse-rows`), `c_order: "column-major"` (Perminov/MatMulCatalog native convention)
- **License:** `CC-BY-4.0`

## Method, Encoding & Reproducibility
- **Technical Write-Up:** See [`METHOD.md`](METHOD.md) for the full algebraic formulation of **multi-bud serendipitous products** across all three tensor axes $(U, V, W)$, exact prior-art baseline details, and encoding specification.
- **Perminov Encoding Compatibility:** Every file uses **Perminov's exact 0-based index convention** (`n = [n1, n2, n3]`, `m = rank`, `A` row-major, `B` row-major, `C` column-major `k*n1 + i`), stored compactly as MatMulCatalog Layout 2 sparse rows (`u_sparse`, `v_sparse`, `w_sparse` of `[flat_index, coefficient]` pairs). To expand any or all schemes to **exact Perminov dense JSON (`u`/`v`/`w`)**:
  ```bash
  python3 to_perminov_dense.py schemes/4x12x28_m890_Z.json.gz -o 4x12x28_m890_Z_dense.json --verify
  # Or convert all 38 schemes at once:
  python3 to_perminov_dense.py --all --out-dir perminov_dense --verify
  ```
- **Reproduce From Scratch (Zero Third-Party Dependencies):** All 38 base-scheme recipes (pinned to [`dronperminov/FastMatrixMultiplication`](https://github.com/dronperminov/FastMatrixMultiplication) commit `8e63d70`) are recorded in [`recipes.json`](recipes.json) and reproduced in exact `fractions.Fraction` arithmetic by [`synthesize.py`](synthesize.py):
  ```bash
  # Using a local clone of Perminov's repository:
  python3 synthesize.py --perminov-dir /path/to/FastMatrixMultiplication --verify
  # Or auto-fetch only the required base JSON files from GitHub (commit 8e63d70):
  python3 synthesize.py --fetch-bases --shape 4x12x28 --verify
  ```

## Independent Verification (Zero Third-Party Dependencies)
```bash
python3 verify_all.py
```

## Certified Records

| Format `<n,m,p>` | New Rank `R` | Class (`max \|a\|/b`) | $\omega_{\text{eff}}$ | 6-Reg DP | Saved | Live Lille | Saved vs Lille | Zortex Dec 2026 | File |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `<7x14x32>` | **1955** | `Z` (`10/1`) | `2.823907` | `2008` | **`-53`** | `2017` | **`-62`** | — | [`7x14x32_m1955_Z.json.gz`](schemes/7x14x32_m1955_Z.json.gz) |
| `<4x26x27>` | **1754** | `Q` (`22/2`) | `2.822207` | `1792` | **`-38`** | `1828` | **`-74`** | `1811` (`-57`) | [`4x26x27_m1754_Q.json.gz`](schemes/4x26x27_m1754_Q.json.gz) |
| `<4x22x27>` | **1503** | `Q` (`197/10`) | `2.823255` | `1537` | **`-34`** | `1556` | **`-53`** | `1549` (`-46`) | [`4x22x27_m1503_Q.json.gz`](schemes/4x22x27_m1503_Q.json.gz) |
| `<7x14x27>` | **1671** | `Q` (`85/3`) | `2.825033` | `1697` | **`-26`** | `1697` | **`-26`** | — | [`7x14x27_m1671_Q.json.gz`](schemes/7x14x27_m1671_Q.json.gz) |
| `<7x16x32>` | **2208** | `Q` (`6/2`) | `2.822442` | `2233` | **`-25`** | `2266` | **`-58`** | — | [`7x16x32_m2208_Q.json.gz`](schemes/7x16x32_m2208_Q.json.gz) |
| `<4x21x26>` | **1385** | `Z` (`12/1`) | `2.822293` | `1409` | **`-24`** | `1428` | **`-43`** | `1422` (`-37`) | [`4x21x26_m1385_Z.json.gz`](schemes/4x21x26_m1385_Z.json.gz) |
| `<7x16x27>` | **1890** | `Q` (`11/2`) | `2.824064` | `1912` | **`-22`** | `1935` | **`-45`** | — | [`7x16x27_m1890_Q.json.gz`](schemes/7x16x27_m1890_Q.json.gz) |
| `<7x16x28>` | **1955** | `Z` (`10/1`) | `2.823907` | `1976` | **`-21`** | `1990` | **`-35`** | — | [`7x16x28_m1955_Z.json.gz`](schemes/7x16x28_m1955_Z.json.gz) |
| `<3x21x32>` | **1466** | `Z` (`10/1`) | `2.874392` | `1478` | **`-12`** | `1493` | **`-27`** | `1488` (`-22`) | [`3x21x32_m1466_Z.json.gz`](schemes/3x21x32_m1466_Z.json.gz) |
| `<4x24x26>` | **1560** | `Q` (`6/2`) | `2.819748` | `1572` | **`-12`** | `1599` | **`-39`** | — | [`4x24x26_m1560_Q.json.gz`](schemes/4x24x26_m1560_Q.json.gz) |
| `<4x22x30>` | **1668** | `Q` (`42/4`) | `2.825163` | `1680` | **`-12`** | `1695` | **`-27`** | — | [`4x22x30_m1668_Q.json.gz`](schemes/4x22x30_m1668_Q.json.gz) |
| `<6x21x27>` | **2070** | `Z` (`2/1`) | `2.816721` | `2080` | **`-10`** | `2080` | **`-10`** | — | [`6x21x27_m2070_Z.json.gz`](schemes/6x21x27_m2070_Z.json.gz) |
| `<8x14x32>` | **2175** | `Z` (`10/1`) | `2.816922` | `2185` | **`-10`** | `2208` | **`-33`** | — | [`8x14x32_m2175_Z.json.gz`](schemes/8x14x32_m2175_Z.json.gz) |
| `<4x21x32>` | **1692** | `Z` (`17/1`) | `2.824144` | `1700` | **`-8`** | `1751` | **`-59`** | `1734` (`-42`) | [`4x21x32_m1692_Z.json.gz`](schemes/4x21x32_m1692_Z.json.gz) |
| `<4x25x30>` | **1868** | `Q` (`36/4`) | `2.822487` | `1876` | **`-8`** | `1879` | **`-11`** | — | [`4x25x30_m1868_Q.json.gz`](schemes/4x25x30_m1868_Q.json.gz) |
| `<4x26x32>` | **2064** | `Q` (`30/2`) | `2.823285` | `2072` | **`-8`** | `2134` | **`-70`** | `2109` (`-45`) | [`4x26x32_m2064_Q.json.gz`](schemes/4x26x32_m2064_Q.json.gz) |
| `<4x30x30>` | **2201** | `Q` (`180/4`) | `2.819743` | `2209` | **`-8`** | `2209` | **`-8`** | — | [`4x30x30_m2201_Q.json.gz`](schemes/4x30x30_m2201_Q.json.gz) |
| `<3x27x32>` | **1872** | `Q` (`11/2`) | `2.875796` | `1879` | **`-7`** | `1887` | **`-15`** | — | [`3x27x32_m1872_Q.json.gz`](schemes/3x27x32_m1872_Q.json.gz) |
| `<3x18x28>` | **1112** | `Z` (`2/1`) | `2.874089` | `1118` | **`-6`** | `1122` | **`-10`** | — | [`3x18x28_m1112_Z.json.gz`](schemes/3x18x28_m1112_Z.json.gz) |
| `<3x24x28>` | **1466** | `Z` (`10/1`) | `2.874392` | `1472` | **`-6`** | `1472` | **`-6`** | — | [`3x24x28_m1466_Z.json.gz`](schemes/3x24x28_m1466_Z.json.gz) |
| `<4x26x30>` | **1947** | `Q` (`34/2`) | `2.824173` | `1953` | **`-6`** | `1982` | **`-35`** | `1964` (`-17`) | [`4x26x30_m1947_Q.json.gz`](schemes/4x26x30_m1947_Q.json.gz) |
| `<4x21x22>` | **1180** | `Z` (`12/1`) | `2.821086` | `1185` | **`-5`** | `1212` | **`-32`** | `1209` (`-29`) | [`4x21x22_m1180_Z.json.gz`](schemes/4x21x22_m1180_Z.json.gz) |
| `<4x18x28>` | **1292** | `Q` (`66/4`) | `2.824577` | `1297` | **`-5`** | `1316` | **`-24`** | — | [`4x18x28_m1292_Q.json.gz`](schemes/4x18x28_m1292_Q.json.gz) |
| `<4x22x24>` | **1337** | `Q` (`7/2`) | `2.820829` | `1342` | **`-5`** | `1357` | **`-20`** | — | [`4x22x24_m1337_Q.json.gz`](schemes/4x22x24_m1337_Q.json.gz) |
| `<4x26x28>` | **1820** | `Z` (`60/1`) | `2.823231` | `1825` | **`-5`** | `1868` | **`-48`** | `1866` (`-46`) | [`4x26x28_m1820_Z.json.gz`](schemes/4x26x28_m1820_Z.json.gz) |
| `<7x16x18>` | **1286** | `Z` (`6/1`) | `2.822742` | `1290` | **`-4`** | `1299` | **`-13`** | — | [`7x16x18_m1286_Z.json.gz`](schemes/7x16x18_m1286_Z.json.gz) |
| `<4x12x28>` | **890** | `Z` (`16/1`) | `2.828338` | `893` | **`-3`** | `900` | **`-10`** | `895` (`-5`) | [`4x12x28_m890_Z.json.gz`](schemes/4x12x28_m890_Z.json.gz) |
| `<4x15x28>` | **1094** | `Z` (`6/1`) | `2.826722` | `1097` | **`-3`** | `1100` | **`-6`** | — | [`4x15x28_m1094_Z.json.gz`](schemes/4x15x28_m1094_Z.json.gz) |
| `<4x21x28>` | **1495** | `Z` (`2/1`) | `2.824885` | `1498` | **`-3`** | `1518` | **`-23`** | — | [`4x21x28_m1495_Z.json.gz`](schemes/4x21x28_m1495_Z.json.gz) |
| `<4x15x24>` | **936** | `Q` (`60/4`) | `2.822294` | `938` | **`-2`** | `940` | **`-4`** | — | [`4x15x24_m936_Q.json.gz`](schemes/4x15x24_m936_Q.json.gz) |
| `<4x13x27>` | **940** | `Z` (`4/1`) | `2.833919` | `942` | **`-2`** | `943` | **`-3`** | — | [`4x13x27_m940_Z.json.gz`](schemes/4x13x27_m940_Z.json.gz) |
| `<4x21x24>` | **1273** | `Z` (`10/1`) | `2.818736` | `1275` | **`-2`** | `1294` | **`-21`** | — | [`4x21x24_m1273_Z.json.gz`](schemes/4x21x24_m1273_Z.json.gz) |
| `<4x18x32>` | **1472** | `Z` (`92/1`) | `2.826401` | `1474` | **`-2`** | `1498` | **`-26`** | — | [`4x18x32_m1472_Z.json.gz`](schemes/4x18x32_m1472_Z.json.gz) |
| `<4x21x30>` | **1598** | `Q` (`36/4`) | `2.825521` | `1600` | **`-2`** | `1624` | **`-26`** | — | [`4x21x30_m1598_Q.json.gz`](schemes/4x21x30_m1598_Q.json.gz) |
| `<4x27x28>` | **1884** | `Q` (`16/2`) | `2.822874` | `1886` | **`-2`** | `1926` | **`-42`** | — | [`4x27x28_m1884_Q.json.gz`](schemes/4x27x28_m1884_Q.json.gz) |
| `<4x14x27>` | **1002** | `Q` (`203/10`) | `2.831406` | `1003` | **`-1`** | `1009` | **`-7`** | — | [`4x14x27_m1002_Q.json.gz`](schemes/4x14x27_m1002_Q.json.gz) |
| `<4x20x21>` | **1080** | `Z` (`12/1`) | `2.821519` | `1081` | **`-1`** | `1096` | **`-16`** | — | [`4x20x21_m1080_Z.json.gz`](schemes/4x20x21_m1080_Z.json.gz) |
| `<10x13x27>` | **2137** | `Z` (`3/1`) | `2.817644` | `2138` | **`-1`** | `2154` | **`-17`** | — | [`10x13x27_m2137_Z.json.gz`](schemes/10x13x27_m2137_Z.json.gz) |

## Secondary Constructive Closure Improvements (38 Additional Formats)

| Format `<n,m,p>` | Prev 6-Reg DP | New Bound | Saved |
| :--- | :---: | :---: | :---: |
| `<26x27x30>` | `10229` | **10191** | **`-38`** |
| `<26x27x31>` | `10620` | **10582** | **`-38`** |
| `<22x27x27>` | `8541` | **8507** | **`-34`** |
| `<21x26x26>` | `7648` | **7619** | **`-29`** |
| `<26x30x31>` | `12166` | **12138** | **`-28`** |
| `<22x26x27>` | `8187` | **8162** | **`-25`** |
| `<26x32x32>` | `13520` | **13507** | **`-13`** |
| `<24x26x30>` | `9416` | **9404** | **`-12`** |
| `<24x26x31>` | `9858` | **9850** | **`-8`** |
| `<25x30x30>` | `11477` | **11469** | **`-8`** |
| `<25x30x31>` | `11933` | **11925** | **`-8`** |
| `<26x31x32>` | `13065` | **13057** | **`-8`** |
| `<26x30x30>` | `11706` | **11700** | **`-6`** |
| `<3x18x31>` | `1238` | **1232** | **`-6`** |
| `<21x22x26>` | `6239` | **6234** | **`-5`** |
| `<21x22x27>` | `6518` | **6513** | **`-5`** |
| `<21x26x27>` | `7958` | **7953** | **`-5`** |
| `<21x26x28>` | `8233` | **8228** | **`-5`** |
| `<21x26x31>` | `9040` | **9035** | **`-5`** |
| `<21x27x31>` | `9401` | **9396** | **`-5`** |
| `<22x24x28>` | `7636` | **7631** | **`-5`** |
| `<22x24x29>` | `7992` | **7987** | **`-5`** |
| `<26x28x32>` | `11448` | **11443** | **`-5`** |
| `<4x22x29>` | `1648` | **1643** | **`-5`** |
| `<7x14x29>` | `1823` | **1820** | **`-3`** |
| `<18x22x28>` | `6111` | **6109** | **`-2`** |
| `<21x24x28>` | `7493` | **7491** | **`-2`** |
| `<26x29x32>` | `12053` | **12051** | **`-2`** |
| `<27x28x32>` | `11703` | **11701** | **`-2`** |
| `<27x32x32>` | `13843` | **13841** | **`-2`** |

## Citation
> Rio Zelaya, Explicit Fast Matrix Multiplication Rank Records (2026), https://github.com/riorio3/fmm-records-2026
