# Two New Record Linear Codes over GF(4) of Dimension 10: `[211, 10, 140]_4` and `[210, 10, 139]_4`

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Explicit $10 \times n$ generator matrices, compact algebraic trace specifications, and standalone exhaustive verifiers for **two new linear error-correcting codes** over $\mathbb{F}_4 = \mathbb{F}_2[w]/(w^2 + w + 1)$—**`[211, 10, 140]_4`** and **`[210, 10, 139]_4`**—each strictly improving the live lower bound in **Markus Grassl's `codetables.de`** (checked `2026-12-12`) by **`+1`**.

Both record codes are constructed by extending a **4-divisible Hermitian self-orthogonal 5-block Projective Irreducible Quasi-Twisted (PIQT)** parent base **`[205, 10, 136]_4`** (prime block length $m = 41$, included for full mathematical reproducibility; ties `codetables.de` and is **not** claimed as a new record) with 5 and 6 projective columns chosen via exact circular-FFT cross-correlation over $\mathbb{P}(\mathbb{F}_4^{10})$.

Every claimed minimum Hamming distance $d$ and exact nonzero minimum-weight multiplicity $A_d$ (divisible by $q - 1 = 3$) is **100% exhaustively verified** across **all** $4^{10} - 1 = 1{,}048{,}575$ nonzero codewords ($349{,}525$ projective codewords). Neither code is claimed to be globally optimal; both remain strictly below the upper bound $150$ listed in `codetables.de`.

## 1. Two New Live `codetables.de` Record Linear Codes (Checked `2026-12-12`)

| Field | Parameters $[n, k]_q$ | `codetables.de` (`lo..hi`, 2026-12-12) | Prior `codetables.de` Construction | **Our Verified $d$** | Improvement | Exact Nonzero $A_d$ | Codewords Verified | Artifact |
| :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| $\mathbb{F}_4$ | **`[211, 10]_4`** | `139..150` | Punctured `[255, 10, 176]_4` BCH code | **`140`** | **`+1`** | `2,352` | `1,048,575` (all) | [`codes/gf4_n211_k10_d140.json`](codes/gf4_n211_k10_d140.json) |
| $\mathbb{F}_4$ | **`[210, 10]_4`** | `138..150` | Punctured `[255, 10, 176]_4` BCH code | **`139`** | **`+1`** | `1,140` | `1,048,575` (all) | [`codes/gf4_n210_k10_d139.json`](codes/gf4_n210_k10_d139.json) |

*(Transparency note: **`[211, 10, 140]_4`** is the single newly discovered primitive record code; **`[210, 10, 139]_4`** is its direct 1-coordinate puncturing—dropping the last extension column $e_6 = 46{,}857$—matching standard `codetables.de` propagation rules. Both are independently verified across all $1{,}048{,}575$ nonzero codewords.)*

## 2. Parent Algebraic Base (Not a New Record — Included for Reproducibility)

| Field | Parameters $[n, k]_q$ | `codetables.de` (`lo..hi`, 2026-12-12) | **Verified $d$** | Exact Nonzero $A_d$ | Structural Properties | Artifact |
| :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| $\mathbb{F}_4$ | **`[205, 10]_4`** | `136..146` | **`136`** *(tie)* | `2,706` | Pure 5-block PIQT ($m = 41$), **Hermitian self-orthogonal** ($G G^\dagger = 0$), **4-divisible** ($A_{137} = A_{138} = A_{139} = 0$) | [`codes/gf4_n205_k10_d136_parent.json`](codes/gf4_n205_k10_d136_parent.json) |

## 3. Algebraic Construction & Exact 4-Divisibility Mechanism

1. **Field Encoding:** $\mathbb{F}_4 = \mathbb{F}_2[w]/(w^2 + w + 1)$ with integer encoding $0 \leftrightarrow 0$, $1 \leftrightarrow 1$, $2 \leftrightarrow w$, $3 \leftrightarrow w + 1$, and Hermitian conjugation $\bar{x} = x^2$ swapping $2 \leftrightarrow 3$.
2. **Maximum-Length $\mathbb{F}_4$ LFSR Sequence:** Let $(a_t)_{t \ge 0}$ be the degree-10 linear recurrence over $\mathbb{F}_4$ seeded with $(0,0,0,0,0,0,0,0,0,1)$ and primitive polynomial
   $$f(X) = X^{10} + w X^9 + (w + 1) X^8 + w X^7 + (w + 1) \in \mathbb{F}_4[X],$$
   i.e., feedback coefficients $c = (3, 0, 0, 0, 0, 0, 0, 2, 3, 2)$ in integer encoding. Its first projective return occurs at exactly $P = (4^{10} - 1)/3 = 349{,}525$ (with scalar multiplier $w + 1$, encoded as $3$).
3. **Prime-$m$ Hermitian Self-Orthogonal 4-Divisible PIQT Base ($m = 41$):**
   Since $m = 41$ is prime, $41 \mid (2^{10} + 1) = 1025$, and $41$ divides neither proper subfield projective order $(4^2 - 1)/3 = 5$ nor $(4^5 - 1)/3 = 341$, the projective period factors cleanly as $P = 41 \cdot N$ with $N = 8{,}525$. Every single 41-column cyclic block $\{(s + j N) \bmod P : 0 \le j < 41\}$ satisfies $G_{\text{blk}} G_{\text{blk}}^\dagger = 0$ over $\mathbb{F}_4$ and has every single orbit weight in $\{20, 24, 28, 32, 36\} \subset 4\mathbb{Z}$. Consequently, **every** $p$-block PIQT code formed from $m = 41$ blocks is both Hermitian self-orthogonal and **4-divisible**. Choosing the 5 shifts
   $$S = (0,\; 6501,\; 5689,\; 6331,\; 4831)$$
   (found via exact soft-min FFT coordinate descent over all $N = 8{,}525$ shifts) yields `[205, 10, 136]_4` with only $22$ minimum-weight orbits ($902$ projective / $2{,}706$ nonzero codewords at weight $136$) and an exact **3-weight spectral gap** $A_{137} = A_{138} = A_{139} = 0$ before the next nonzero weight $A_{140} = 30{,}873$ ($10{,}291$ projective).
4. **Exact Circular-FFT Projective Column Extension:**
   Because $A_{137} = A_{138} = A_{139} = 0$ in `[205, 10, 136]_4`, lifting minimum distance from $136$ to $139$ (at $n = 210$) or $140$ (at $n = 211$) requires covering **only** the $902$ projective weight-136 codewords (every higher-weight base codeword already has weight $\ge 140$). Appending the 6 pairwise projectively distinct columns at LFSR positions
   $$E = (54290,\; 31834,\; 1970,\; 314935,\; 37901,\; 46857)$$
   (selected via exact length-$P$ circular FFT cross-correlation and 1-opt refinement over all $349{,}525$ projective columns) lifts every weight-136 codeword by at least $+3$ across the first 5 columns (**`[210, 10, 139]_4`**, exact $A_{139} = 1,140$) and by at least $+4$ across all 6 columns (**`[211, 10, 140]_4`**, exact $A_{140} = 2,352$). All 211 columns are pairwise projectively distinct and full rank $k = 10$.

## 4. Independent Verification (Python, C++20, SageMath, & Magma)

### Zero-Dependency Pure Python Exhaustive Verifier (`< 2s`)
```bash
sha256sum -c SHA256SUMS
python3 verify_codes_gf4.py
```
`verify_codes_gf4.py` uses only the Python standard library to verify:
- exact first projective LFSR return $P = 349{,}525$;
- exact match of `codes/*.json`, `codes/*_G.txt`, and `codes/index.json` SHA-256 digests;
- full rank $k = 10$ over $\mathbb{F}_4$, all 211 columns pairwise projectively distinct, and $G_{205} G_{205}^\dagger = 0$;
- exact invertible $10 \times 10$ Hankel trace-shift bijection + 512 random direct $u \cdot G$ cross-checks;
- exact exhaustive minimum distance $d$ and nonzero multiplicity $A_d$ across **all** $349{,}525$ projective ($1{,}048{,}575$ nonzero) codewords, plus a negative mutation control.

### Standalone Zero-Shortcut C++20 Direct `u * G` Odometer Verifier
```bash
g++ -O3 -std=c++20 verify_codes_gf4.cpp -o verify_codes_gf4 && ./verify_codes_gf4
```
Directly multiplies all $349{,}525$ projective messages $u \in \mathbb{F}_4^{10}$ against the explicit generator matrices loaded from `codes/*_G.txt` using bit-sliced $\mathbb{F}_4$ arithmetic with zero LFSR or orbit shortcuts.

### Native SageMath & Magma Scripts
- **SageMath:** [`verify_sage.sage`](verify_sage.sage) (`sage verify_sage.sage`)
- **Magma:** [`verify_magma.m`](verify_magma.m) (`magma verify_magma.m`)

## 5. References

- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de` (checked `2026-12-12`; prior `[205, 10, 136]_4` entry credited to Daskalov and prior `[210, 10, 138]_4` / `[211, 10, 139]_4` entries constructed by puncturing the `[255, 10, 176]_4` BCH code).
- N. Aydin, I. Siap, and D. K. Ray-Chaudhuri, *The structure of 1-generator quasi-twisted codes and new linear codes*, Designs, Codes and Cryptography **24**(3), 313–326 (2001).
- E. Z. Chen, *Online Database of Quasi-Twisted Codes*, `http://www.tec.hkr.se/~chen/research/codes/`.
- VerifyHash, *Three New Record Linear Codes over GF(8) and GF(9): `[86, 8, 63]_8`, `[107, 8, 80]_8`, and `[110, 8, 84]_9`*, `doi:10.5281/zenodo.25116500` (2026).
- VerifyHash, *Five New Record Linear Codes over GF(5) of Dimension 9: `[57, 9, 36]_5` and Derived `[54, 9, 33]_5`, `[55, 9, 34]_5`, `[56, 9, 35]_5`, `[58, 9, 36]_5`*, `doi:10.5281/zenodo.25123506` (2026).

## Citation

If you use these generator matrices or incorporate them into code tables, please cite this release using [`CITATION.cff`](CITATION.cff).
