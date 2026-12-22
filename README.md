# Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24869719.svg)](https://doi.org/10.5281/zenodo.24869719)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

---

## Overview

This repository accompanies the manuscript *"Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+: Fusing SwiftEC with <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartics"*. It provides self-contained **Magma** verification and constant-time benchmarking suites demonstrating that the steganographically optimal curve family

<p align="center">
  <i>E</i> / <b>F</b><sub><i>p</i></sub> : &nbsp; <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 &nbsp;&nbsp;(<i>j</i> = 0, &nbsp; <i>p</i> &equiv; 1 mod 3)
</p>

admits a direct, **isogeny-free** algebraic fusion between **SwiftEC** (Shallue&ndash;van de Woestijne surface encoding) and the canonical <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartic model

<p align="center">
  <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> : &nbsp; <i>Y</i><sup>2</sup><i>Z</i><sup>2</sup> = &minus;(1/3)<i>X</i><sup>4</sup> &minus; 2<i>X</i><sup>2</sup><i>Z</i><sup>2</sup> + <i>Z</i><sup>4</sup>
</p>

for both standalone inversion-free Hash-to-Curve (<b>G</b><sub>1</sub>) and fused constant-time Hash-and-Sign / VRF / OPRF evaluation (<i>P</i> = [sk]<i>H</i>(<i>m</i>)):

1. **Zero-Isogeny Birational Equivalence (Theorem 1):** Reuses the exact constant <i>c</i> = &radic;(&minus;3) &isin; <b>F</b><sub><i>p</i></sub> already precomputed for SwiftEC to map <i>E</i> directly onto <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>, bypassing the degree-2 isogeny bridge required by RFC 9380 SSWU.
2. **Inversion-Free Projective Fusion (Proposition 1):** Lifts projective SwiftEC outputs (<i>N</i>, <i>D</i>, <i>W</i>) directly into homogeneous <b>P</b><sup>2</sup> Jacobi coordinates in **3M + 3S + 1C** (0<b>I</b>), and projects the cleared <b>G</b><sub>1</sub> point straight back to Jacobian Weierstrass coordinates in **2M + 1S + 1C** (0<b>I</b>) ready for Miller-loop pairing evaluation.
3. **Zero-Constant <b>P</b><sup>2</sup> Arithmetic (Propositions 2 &amp; 3):** Specializing to <i>a</i><sub>1</sub> = &minus;1 and clearing the rational denominator 3 of <i>d</i> = &minus;1/3 eliminates all curve-constant multiplications (<b>0C</b>) from both dedicated doubling (**2M + 5S + 0C**) and unified addition (**10M + 5S + 0C**).
4. **Ultra-Sparse NAF Fast Cofactor Clearing:** Both **BLS12-479+** and **BLS12-539+** admit weight-6 signed NAF representations for |1 &minus; <i>z</i>|, reducing constant-time Fast Cofactor Clearing to **80** (resp. **90**) doublings and strictly **5** unified additions.
5. **Fused Hash-and-Sign via Universal <i>w'</i>-Ladders &amp; Collapsed Recovery (Propositions 4 &amp; 5):** Because <i>d</i> = &minus;1/3 = (1/<i>c</i>)<sup>2</sup> is always a square in <b>F</b><sub><i>p</i></sub> for <i>p</i> &equiv; 1 (mod 3) (across both <i>p</i> &equiv; 7 and <i>p</i> &equiv; 1 mod 12), keeping the cleared <b>G</b><sub>1</sub> point on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> unlocks a universal **5M + 6S**/bit two-coordinate differential <i>w'</i>-ladder on **both** BLS12-479+ and BLS12-539+, paired with a collapsed zero-square-root doubling-and-return exit (<i>R</i> &#8614; &psi;<sup>&minus;1</sup>([2]<i>R</i>)) supporting both 1-inversion affine and strictly **0-inversion** end-to-end Jacobian outputs.

---

## Supported Curves &amp; Sparse NAF Chains

Both curves share the base Weierstrass equation <i>E</i> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 with full <b>F</b><sub><i>p</i></sub>-rational 2-torsion (4 | <i>h</i>) and sparse seeds <i>z</i>:

| Parameter | BLS12-479+ (~160-bit security) | BLS12-539+ (~192-bit security) |
| :--- | :--- | :--- |
| **Base Field Prime (<i>p</i>)** | 479-bit, <i>p</i> &equiv; 7 (mod 12), <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 1 | 539-bit, <i>p</i> &equiv; 1 (mod 12), <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 4 |
| **Subgroup Order (<i>q</i>)** | 321-bit prime | 361-bit prime |
| **Seed (<i>z</i>)** | `0x10000000000000000106B` (HW = 7) | `0x400000000000000000032F1` (HW = 9) |
| **FCC Scalar (&#124;1 &minus; <i>z</i>&#124; = <i>z</i> &minus; 1)** | 2<sup>80</sup> + 2<sup>12</sup> + 2<sup>6</sup> + 2<sup>5</sup> + 2<sup>3</sup> + 2<sup>1</sup> | 2<sup>90</sup> + 2<sup>14</sup> &minus; 2<sup>12</sup> + 2<sup>10</sup> &minus; 2<sup>8</sup> &minus; 2<sup>4</sup> |
| **FCC Chain Cost** | 80 Doublings + 5 Unified Additions | 90 Doublings + 5 Unified Additions |
| **RFC 9380 Baseline <i>Z</i><sub>SSWU</sub>** | &minus;9 (on <i>E</i><sub>isog</sub> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> &minus; 15<i>x</i> + 22) | 5 (on <i>E</i><sub>isog</sub> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> &minus; 15<i>x</i> + 22) |

---

## Core Algebraic Formulas

### Direct Birational Map (<i>E</i> &harr; <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>)

With <i>c</i> = &radic;(&minus;3) &isin; <b>F</b><sub><i>p</i></sub>, the mutually inverse maps sending <i>O</i><sub>E</sub> &rarr; (0, 1) and (&minus;1, 0) &rarr; (0, &minus;1) are:

<ul>
  <li><b>Forward (<i>E</i> &rarr; <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>):</b> &nbsp; <i>x</i><sub>J</sub> = <i>c</i>(<i>x</i> + 1) / <i>y</i>, &nbsp;&nbsp; <i>y</i><sub>J</sub> = ((<i>x</i> + 1)<sup>2</sup> &minus; 3) / (<i>x</i><sup>2</sup> &minus; <i>x</i> + 1)</li>
  <li><b>Inverse (<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> &rarr; <i>E</i>):</b> &nbsp; <i>x</i> = (<i>x</i><sub>J</sub><sup>2</sup> &minus; 3(1 + <i>y</i><sub>J</sub>)) / (2<i>x</i><sub>J</sub><sup>2</sup>), &nbsp;&nbsp; <i>y</i> = 3<i>c</i>(<i>x</i><sub>J</sub><sup>2</sup> &minus; 1 &minus; <i>y</i><sub>J</sub>) / (2<i>x</i><sub>J</sub><sup>3</sup>)</li>
</ul>

### Inversion-Free Projective Fusion

- **SwiftEC &rarr; <b>P</b><sup>2</sup> Jacobi Lift (3M + 3S + 1C):** Given projective SwiftEC output (<i>N</i>, <i>D</i>, <i>W</i>) representing (<i>N</i>/<i>D</i>, <i>W</i>/<i>D</i><sup>2</sup>) with <i>U</i> = <i>N</i> + <i>D</i> and <i>P</i> = <i>U</i>&middot;<i>D</i>:
  <br><code>X_J = (c * P) * W</code>, &nbsp; <code>Y_J = P * (U<sup>2</sup> &minus; 3*D<sup>2</sup>)</code>, &nbsp; <code>Z_J = W<sup>2</sup></code>
- **<b>P</b><sup>2</sup> Jacobi &rarr; Jacobian Weierstrass Return (2M + 1S + 1C):** With precomputed <i>c</i><sub>12</sub> = 12<i>c</i>, <i>S</i><sub><i>X</i></sub> = <i>X</i><sub>J</sub><sup>2</sup>, and <i>A</i> = <i>Z</i><sub>J</sub>(<i>Z</i><sub>J</sub> + <i>Y</i><sub>J</sub>):
  <br><code>X_W = 2*(S_X &minus; 3*A)</code>, &nbsp; <code>Y_W = c_12 * Z_J * (S_X &minus; A)</code>, &nbsp; <code>Z_W = 2*X_J</code>

### Universal <i>w'</i>-Ladder &amp; Collapsed Doubling-and-Return Exit (<i>R</i> &#8614; &psi;<sup>&minus;1</sup>([2]<i>R</i>))

Setting <i>s</i> = 1/<i>c</i> = &minus;<i>c</i>/3 (so <i>s</i><sup>2</sup> = &minus;1/3 = <i>d</i>) and <i>w'</i> = <i>s</i>&middot;<i>x</i><sub>J</sub><sup>2</sup> = <i>W</i>/<i>Z</i> yields a universal **5M + 6S**/bit differential Montgomery ladder on **both** curves (or **6M + 6S**/bit with projective <i>W'</i><sub>0</sub> / <i>Z'</i><sub>0</sub> and zero inversions), strictly exception-free on the odd prime-order subgroup <b>G</b><sub>1</sub>:

- **Differential Addition (3M + 2S):** <code>M1 = (W1 + Z1)*(W2 &minus; Z2)</code>, <code>M2 = (W1 &minus; Z1)*(W2 + Z2)</code>, <code>W3 = (M2 &minus; M1)<sup>2</sup></code>, <code>Z3 = wp0 * (M2 + M1)<sup>2</sup></code>
- **Differential Doubling (2M + 4S):** <code>U = W1<sup>2</sup></code>, <code>V = Z1<sup>2</sup></code>, <code>R = (W1 + Z1)<sup>2</sup> &minus; U &minus; V</code>, <code>W3 = 2*R*(U + V &minus; c*R)</code>, <code>Z3 = (V &minus; U)<sup>2</sup></code>
- **Collapsed Doubling-and-Return Exit (<i>R</i> &#8614; &psi;<sup>&minus;1</sup>([2]<i>R</i>)):** Running the ladder on the halved scalar <i>k'</i> = sk&middot;2<sup>&minus;1</sup> mod <i>q</i> and fusing the final doubling on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> directly into &psi;<sup>&minus;1</sup> eliminates the &plusmn;&radic;<i>w</i><sub><i>k</i></sub> ambiguity identically and recovers [sk]<i>Q</i> = &psi;<sup>&minus;1</sup>([2]<i>R</i><sub><i>k</i></sub>) &isin; <i>E</i>(<b>F</b><sub><i>p</i></sub>) with zero square roots via <i>x</i><sub>E</sub> = (2<i>w'</i> + <i>c</i>((<i>w'</i>)<sup>2</sup> + 1)) / (4<i>w'</i>) and <i>y</i><sub>E</sub> = <i>c</i>&middot;<i>t</i>&middot;(1 &minus; (<i>w'</i>)<sup>2</sup>) / (8(<i>w'</i>)<sup>2</sup>), outputting either exact affine coordinates (1 field inversion) or Jacobian Weierstrass coordinates (0 field inversions).

> **Note on Completeness:** Because <i>p</i> &equiv; 1 (mod 3), the parameter <i>d</i> = &minus;1/3 = (1/<i>c</i>)<sup>2</sup> is a quadratic residue in <b>F</b><sub><i>p</i></sub>. During sparse NAF FCC, the addition law on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> is **unified** (branchless on <i>P</i> = <i>Q</i> and identity), with exceptional poles occurring only when 3<i>Z</i><sub>1</sub><sup>2</sup><i>Z</i><sub>2</sub><sup>2</sup> + <i>X</i><sub>1</sub><sup>2</sup><i>X</i><sub>2</sub><sup>2</sup> = 0 (probability <i>O</i>(1/<i>p</i>) for hashed inputs). Once FCC lands in <b>G</b><sub>1</sub> (odd prime order <i>q</i>), the <i>w'</i>-ladder is **strictly exception-free** on both curves. Deployments on BLS12-479+ requiring unconditional algebraic completeness over all cofactor inputs can alternatively use the 2-isogenous model <i>J</i><sub>&minus;3,&nbsp;3</sub> where <i>d</i> = 3 is a non-square.

---

## Algebraic Complexity (Compiled C/Rust Projection, <b>S</b> = 0.75<b>M</b>)

### Standalone Fast Cofactor Clearing ([|1 &minus; <i>z</i>|]<i>P</i>)

| Coordinate Model | Exception Safety | BLS12-479+ (80D + 5A) | BLS12-539+ (90D + 5A) |
| :--- | :--- | ---: | ---: |
| **RCB Weierstrass (<i>a</i> = 0)** | Complete (branchless) | 540<b>M</b> + 160<b>S</b> (660<b>M</b>) | 600<b>M</b> + 180<b>S</b> (735<b>M</b>) |
| **Jacobian Weierstrass (<i>a</i> = 0)** | Incomplete | 215<b>M</b> + 425<b>S</b> (534<b>M</b>) | 235<b>M</b> + 475<b>S</b> (591<b>M</b>) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> (<b>P</b><sup>2</sup>, Ours)** | Unified (<b>0C</b>) | 210<b>M</b> + 425<b>S</b> (**529M**) | 230<b>M</b> + 475<b>S</b> (**586M**) |

Our homogeneous <b>P</b><sup>2</sup> model reduces FCC algebraic cost by **20%** (**1.25&times;**) relative to complete RCB Weierstrass while even outperforming incomplete <i>a</i> = 0 Jacobian arithmetic.

### Fused Post-Map Arithmetic (Lift + NAF FCC + Secret Scalar Multiplication [sk]<i>Q</i>)

Counting lift, sparse NAF FCC, and per-bit ladder arithmetic at <b>S</b> = 0.75<b>M</b> (excluding the single pre-ladder inversion and exit recovery):

- **Complete RCB (<i>a</i> = 0, 18M + 2S/bit):** 6,921<b>M</b> (BLS12-479+) / 7,776<b>M</b> (BLS12-539+).
- **2-Isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w</i>-ladder (6M + 6S/bit):** 3,925<b>M</b> (BLS12-479+).
- **Fused <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i>-ladder (5M + 6S/bit, Ours):** **3,585M** (BLS12-479+) / **4,022M** (BLS12-539+) &mdash; a **1.93&times;** speedup on **both** curves (**1.77&times;** in strictly 0-inversion projective mode), outperforming even 2-isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> on BLS12-479+ by **8.7%**.

---

## Empirical Benchmarks (Magma V2.29-6)

Executed locally in **Magma V2.29-6** on a MacBook Pro (`MacBookPro13,3`, 2.7 GHz Quad-Core Intel Core i7), with **50/50 live-point algebraic verification assertions passing** on both curves in both suites.

### 1. Standalone Hash-to-Curve (`bls12_swiftec_jacobi_h2c_benchmark.m`, 1,000,000 Iterations)

| Hash-to-Curve Pipeline (<b>G</b><sub>1</sub>) | Map (Cycles) | FCC (Cycles) | Total (Cycles) | Speedup vs. RFC 9380 |
| :--- | ---: | ---: | ---: | ---: |
| **BLS12-479+** (479-bit <i>p</i>, ~160-bit security, <i>Z</i><sub>SSWU</sub> = &minus;9) | | | | |
| RFC 9380 (2&times;SSWU + <i>J</i><sub>&minus;3,&nbsp;3</sub> + 2-Isog) | 1,992,762 | 1,776,762 | 3,769,524 | 1.00&times; |
| Direct SwiftEC + RCB Weierstrass | 1,036,557 | 1,665,333 | 2,701,890 | 1.40&times; |
| **Fused SwiftEC + <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> (Ours)** | 1,054,053 | 1,759,023 | **2,813,076** | **1.34&times;** |
| **BLS12-539+** (539-bit <i>p</i>, ~192-bit security, <i>Z</i><sub>SSWU</sub> = 5) | | | | |
| RFC 9380 (2&times;SSWU + <i>J</i><sub>&minus;3,&nbsp;3</sub> + 2-Isog) | 2,331,936 | 2,013,444 | 4,345,380 | 1.00&times; |
| Direct SwiftEC + RCB Weierstrass | 1,283,958 | 1,969,002 | 3,252,960 | 1.34&times; |
| **Fused SwiftEC + <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> (Ours)** | 1,302,696 | 2,034,207 | **3,336,903** | **1.30&times;** |

### 2. Fused Hash-and-Sign / OPRF <i>P</i> = [sk]<i>H</i>(<i>m</i>) (`bls12_swiftec_jacobi_h2c_ladder_benchmark.m`, 1,000,000 Map/FCC &amp; 100,000 Ladder Iterations)

All timings are in **M cyc** (10<sup>6</sup> CPU cycles), with small-constant multiplications (2, 3, 6, 8) aligned strictly as additions across every kernel. Here **Map** is the shared projective SwiftEC stage, and **FCC** includes the fused projective lift onto the target model. Magma's compiled non-CT built-in `[sk]Q` baseline runs in **8.06M cyc** (BLS12-479+) and **9.95M cyc** (BLS12-539+).

| Pipeline (<i>P</i> = [sk]<i>H</i>(<i>m</i>)) | Map | FCC | Ladder | Post-Map (vs. RCB) | End-to-End (vs. RCB) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **BLS12-479+** (479-bit <i>p</i> &equiv; 7 mod 12, (3/<i>p</i>) = &minus;1, 81-bit FCC + 321-bit sk) | | | | | |
| Complete RCB (<i>a</i> = 0, Aff) | 1.08 | 1.65 | 16.74 | 18.39 (1.00&times;) | 19.47 (1.00&times;) |
| <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w</i> (6<b>M</b> + 6<b>S</b>, Aff) | 1.08 | 1.64 | 11.35 | 12.98 (1.42&times;) | 14.06 (1.38&times;) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Aff, 2 inv)** | **1.08** | **1.71** | **10.49** | **12.20 (1.51&times;)** | **13.28 (1.47&times;)** |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Jac, 1 inv)** | **1.08** | **1.71** | **10.50** | **12.21 (1.51&times;)** | **13.28 (1.47&times;)** |
| <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Jac, 0 inv) | 1.08 | 1.71 | 10.89 | 12.60 (1.46&times;) | 13.68 (1.42&times;) |
| **BLS12-539+** (539-bit <i>p</i> &equiv; 1 mod 12, (3/<i>p</i>) = +1, 91-bit FCC + 361-bit sk) | | | | | |
| Complete RCB (<i>a</i> = 0, Aff) | 1.22 | 2.05 | 22.34 | 24.40 (1.00&times;) | 25.62 (1.00&times;) |
| <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w</i> (6<b>M</b> + 6<b>S</b>, Aff) | 1.22 | 2.07 | 14.65 | 16.72 (1.46&times;) | 17.94 (1.43&times;) |
| <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w'</i> (5<b>M</b> + 6<b>S</b>, Aff) | 1.22 | 2.07 | 13.32 | 15.38 (1.59&times;) | 16.60 (1.54&times;) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Aff, 2 inv)** | **1.22** | **2.10** | **12.90** | **14.99 (1.63&times;)** | **16.21 (1.58&times;)** |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Jac, 1 inv)** | **1.22** | **2.10** | **12.86** | **14.95 (1.63&times;)** | **16.17 (1.58&times;)** |
| <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Jac, 0 inv) | 1.22 | 2.10 | 13.59 | 15.69 (1.56&times;) | 16.91 (1.51&times;) |

### Key Takeaways

- **Standalone Hash-to-Curve vs. RFC 9380:** Eliminating the second square root, point addition, and 2-isogeny accelerates the map stage by **1.89&times;** (BLS12-479+) and **1.79&times;** (BLS12-539+), yielding net end-to-end speedups of **1.34&times;** and **1.30&times;** (with the fused lift costing &lt; 0.65% of total runtime). In compiled C/Rust (<b>S</b> &approx; 0.75<b>M</b>), the 20% FCC reduction over complete RCB expands the standalone speedup to **~1.13&times;** over SwiftEC+RCB and **~1.50&times;&ndash;1.53&times;** over standard RFC 9380 with complete Weierstrass FCC.
- **Fused Hash-and-Sign Breakthrough:** When Hash-to-Curve is followed by secret scalar multiplication [sk]<i>H</i>(<i>m</i>), the fused <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i>-ladder delivers **1.47&times;&ndash;1.58&times;** end-to-end speedups over SwiftEC+RCB (**1.51&times;&ndash;1.63&times;** post-map; **1.60&times;&ndash;1.73&times;** in the ladder alone), comes within **1.30&times;** of Magma's compiled non-CT built-in `[sk]Q`, and beats the 2-isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w</i>-ladder on BLS12-479+ by **7.5%** in scalar multiplication (**5.6%** end-to-end).
- **Strictly 0-Inversion End-to-End Option:** Eliminating *every* modular inversion from (<i>u</i>, <i>t</i>) to Jacobian [sk]<i>H</i>(<i>m</i>) (`Jac, 0 inv`) incurs only a **3.0%&ndash;4.5%** end-to-end premium over the 1-inversion normalized variant while still outperforming RCB by **1.42&times;&ndash;1.51&times;** (and outperforming Fermat-based normalization by ~120&ndash;135<b>M</b> in pure-field C/Rust).
- **Role of Fast Constant-Time Legendre Symbols:** Replacing `JacobiSymbol` (modeling constant-time Bernstein&ndash;Yang `safegcd`) with pure-<b>F</b><sub><i>p</i></sub> Euler exponentiations raises SwiftEC total H2C cost to **4,336,065 cycles** (BLS12-479+) and **5,225,391 cycles** (BLS12-539+), confirming that fast constant-time Jacobi symbols are essential for SwiftEC to beat 2&times;SSWU in practice.

---

## Repository Contents &amp; Reproduction

- `bls12_swiftec_jacobi_h2c_benchmark.m` &mdash; Standalone Hash-to-Curve verification (50 live-point assertions per curve covering Theorem 1, Propositions 1&ndash;3, RCB vs. <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> equality, and [<i>q</i>]<i>P</i> = <i>O</i>) and 1,000,000-iteration cycle benchmarks (Table 2).
- `bls12_swiftec_jacobi_h2c_ladder_benchmark.m` &mdash; End-to-end <i>P</i> = [sk]<i>H</i>(<i>m</i>) verification (50 live-point assertions per curve covering Propositions 4&ndash;5, affine and 0-inversion Jacobian exits, RCB, and <i>J</i><sub>&minus;3,&nbsp;3</sub>) and stage-by-stage cycle benchmarks (Table 3).

### Running the Suites

```bash
magma bls12_swiftec_jacobi_h2c_benchmark.m
magma bls12_swiftec_jacobi_h2c_ladder_benchmark.m
```

> **Configuration:** Both scripts are compatible with **Magma V2.29-6** and **V2.30-1**. In `bls12_swiftec_jacobi_h2c_benchmark.m`, adjust `ITERS` (`10000` for quick checks; `1000000` for paper tables). In `bls12_swiftec_jacobi_h2c_ladder_benchmark.m`, adjust `N_BENCH_SHORT` and `N_BENCH_LADDER` (`500` runs in ~40 s on the Magma Calculator; `1000000` / `100000` reproduces Table 3 in ~3.1 hours locally).

---

## Companion Research

This work completes the arithmetic stack for the even-cofactor BLS12-479+ and BLS12-539+ family introduced in:

1. **Steganographic Point Obfuscation via Explicit Inverse Isogenies for <i>j</i> &isin; {0, 1728}**  
   Preprint: [DOI: 10.5281/zenodo.23301009](https://doi.org/10.5281/zenodo.23301009) &middot; Code Archive: [DOI: 10.5281/zenodo.23017613](https://doi.org/10.5281/zenodo.23017613)
2. **Optimizing Elligator Squared for BLS Curves: A Jacobi Quartic Approach**  
   Preprint: [DOI: 10.5281/zenodo.23536593](https://doi.org/10.5281/zenodo.23536593) &middot; Code Archive: [DOI: 10.5281/zenodo.23537348](https://doi.org/10.5281/zenodo.23537348)
3. **SPA-Resistant Constant-Time <b>G</b><sub>1</sub> Arithmetic on Even-Cofactor BLS12 Curves via Differential Jacobi Quartic Ladders**  
   Preprint: [DOI: 10.5281/zenodo.25387624](https://doi.org/10.5281/zenodo.25387624) &middot; Code Archive: [DOI: 10.5281/zenodo.25388673](https://doi.org/10.5281/zenodo.25388673)

---

### 📚 Academic Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24869308.svg)](https://doi.org/10.5281/zenodo.24869308)

If you utilize these scripts or the BLS12-479+ / BLS12-539+ curve parameters in your research, please cite the associated paper:

```bibtex
@misc{chmora2026swiftec_jacobi,
 author       = {Chmora, Andrey},
  title        = {Inversion-Free Indifferentiable Hash-to-Curve on
                   BLS12-479+ and BLS12-539+: Fusing SwiftEC with
                   $a_1=-1$ Extended Jacobi Quartics
                  },
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24869308},
  url          = {https://doi.org/10.5281/zenodo.24869308}
}
```
