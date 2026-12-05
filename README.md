# Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24869719.svg)](https://doi.org/10.5281/zenodo.24869719)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) 

---

## Overview

This repository accompanies the technical note *"Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+: Fusing SwiftEC with <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartics"*. It provides a self-contained **Magma** verification and constant-time benchmarking suite demonstrating that the steganographically optimal curve family

<p align="center">
  <i>E</i> / <b>F</b><sub><i>p</i></sub> : &nbsp; <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 &nbsp;&nbsp;(<i>j</i> = 0, &nbsp; <i>p</i> &equiv; 1 mod 3)
</p>

admits a direct, **isogeny-free** algebraic fusion between **SwiftEC** (Shallue&ndash;van de Woestijne surface encoding) and the canonical <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartic model

<p align="center">
  <i>J</i><sub>&minus;1, &minus;1/3</sub> : &nbsp; <i>Y</i><sup>2</sup><i>Z</i><sup>2</sup> = &minus;(1/3)<i>X</i><sup>4</sup> &minus; 2<i>X</i><sup>2</sup><i>Z</i><sup>2</sup> + <i>Z</i><sup>4</sup>
</p>

without executing a **single modular inversion** across the entire Hash-to-Curve (<b>G</b><sub>1</sub>) pipeline:

1. **Zero-Isogeny Birational Equivalence (Theorem 1):** Reuses the exact constant <i>c</i> = &radic;(&minus;3) &isin; <b>F</b><sub><i>p</i></sub> already precomputed for SwiftEC to map <i>E</i> directly onto <i>J</i><sub>&minus;1, &minus;1/3</sub>, bypassing the degree-2 isogeny bridge required by RFC 9380 SSWU.
2. **Inversion-Free Projective Fusion (Proposition 1):** Lifts projective SwiftEC outputs (<i>N</i>, <i>D</i>, <i>W</i>) directly into homogeneous <b>P</b><sup>2</sup> Jacobi coordinates in **3M + 3S + 1C** (0<b>I</b>), and projects the cleared <b>G</b><sub>1</sub> point straight back to Jacobian Weierstrass coordinates in **2M + 1S + 1C** (0<b>I</b>) ready for Miller-loop pairing evaluation.
3. **Zero-Constant <b>P</b><sup>2</sup> Arithmetic (Propositions 2 &amp; 3):** Specializing to <i>a</i><sub>1</sub> = &minus;1 and clearing the rational denominator 3 of <i>d</i> = &minus;1/3 eliminates all curve-constant multiplications (<b>0C</b>) from both dedicated doubling (**2M + 5S + 0C**) and unified addition (**10M + 5S + 0C**).
4. **Ultra-Sparse NAF Fast Cofactor Clearing:** Both **BLS12-479+** and **BLS12-539+** admit weight-6 signed NAF representations for |1 &minus; <i>z</i>|, reducing constant-time Fast Cofactor Clearing to **80** (resp. **90**) doublings and strictly **5** unified additions.

---

## Supported Curves &amp; Sparse NAF Chains

Both curves share the base Weierstrass equation <i>E</i> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 with full <b>F</b><sub><i>p</i></sub>-rational 2-torsion (4 | <i>h</i>) and sparse seeds <i>z</i>:

| Parameter | BLS12-479+ (~160-bit security) | BLS12-539+ (~192-bit security) |
| :--- | :--- | :--- |
| **Base Field Prime (<i>p</i>)** | 479-bit, <i>p</i> &equiv; 3 (mod 4), <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 1 | 539-bit, <i>p</i> &equiv; 1 (mod 4), <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 4 |
| **Subgroup Order (<i>q</i>)** | 321-bit prime | 361-bit prime |
| **Seed (<i>z</i>)** | `0x10000000000000000106B` (HW = 7) | `0x400000000000000000032F1` (HW = 9) |
| **FCC Scalar (&#124;1 &minus; <i>z</i>&#124; = <i>z</i> &minus; 1)** | 2<sup>80</sup> + 2<sup>12</sup> + 2<sup>6</sup> + 2<sup>5</sup> + 2<sup>3</sup> + 2<sup>1</sup> | 2<sup>90</sup> + 2<sup>14</sup> &minus; 2<sup>12</sup> + 2<sup>10</sup> &minus; 2<sup>8</sup> &minus; 2<sup>4</sup> || **FCC Chain Cost** | 80 Doublings + 5 Unified Additions | 90 Doublings + 5 Unified Additions |
| **RFC 9380 Baseline <i>Z</i><sub>SSWU</sub>** | &minus;9 (on <i>E</i><sub>isog</sub> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> &minus; 15<i>x</i> + 22) | 5 (on <i>E</i><sub>isog</sub> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> &minus; 15<i>x</i> + 22) |

---

## Core Algebraic Formulas

### Direct Birational Map (<i>E</i> &harr; <i>J</i><sub>&minus;1, &minus;1/3</sub>)

With <i>c</i> = &radic;(&minus;3) &isin; <b>F</b><sub><i>p</i></sub>, the mutually inverse maps sending <i>O</i><sub><i>E</i></sub> &rarr; (0, 1) and (&minus;1, 0) &rarr; (0, &minus;1) are:

<ul>
  <li><b>Forward (<i>E</i> &rarr; <i>J</i><sub>&minus;1, &minus;1/3</sub>):</b> &nbsp; <i>x</i><sub><i>J</i></sub> = <i>c</i>(<i>x</i> + 1) / <i>y</i>, &nbsp;&nbsp; <i>y</i><sub><i>J</i></sub> = ((<i>x</i> + 1)<sup>2</sup> &minus; 3) / (<i>x</i><sup>2</sup> &minus; <i>x</i> + 1)</li>
  <li><b>Inverse (<i>J</i><sub>&minus;1, &minus;1/3</sub> &rarr; <i>E</i>):</b> &nbsp; <i>x</i> = (<i>x</i><sub><i>J</i></sub><sup>2</sup> &minus; 3(1 + <i>y</i><sub><i>J</i></sub>)) / (2<i>x</i><sub><i>J</i></sub><sup>2</sup>), &nbsp;&nbsp; <i>y</i> = 3<i>c</i>(<i>x</i><sub><i>J</i></sub><sup>2</sup> &minus; 1 &minus; <i>y</i><sub><i>J</i></sub>) / (2<i>x</i><sub><i>J</i></sub><sup>3</sup>)</li>
</ul>

### Inversion-Free Projective Fusion

* **SwiftEC &rarr; <b>P</b><sup>2</sup> Jacobi Lift (3M + 3S + 1C):** Given projective SwiftEC output (<i>N</i>, <i>D</i>, <i>W</i>) representing (<i>N</i>/<i>D</i>, <i>W</i>/<i>D</i><sup>2</sup>) with <i>U</i> = <i>N</i> + <i>D</i> and <i>P</i> = <i>U</i>&middot;<i>D</i>:
  <br><code>X_J = (c * P) * W</code>, &nbsp; <code>Y_J = P * (U<sup>2</sup> &minus; 3*D<sup>2</sup>)</code>, &nbsp; <code>Z_J = W<sup>2</sup></code>
* **<b>P</b><sup>2</sup> Jacobi &rarr; Jacobian Weierstrass Return (2M + 1S + 1C):** With precomputed <i>c</i><sub>12</sub> = 12<i>c</i>, <i>S</i><sub><i>X</i></sub> = <i>X</i><sub><i>J</i></sub><sup>2</sup>, and <i>A</i> = <i>Z</i><sub><i>J</i></sub>(<i>Z</i><sub><i>J</i></sub> + <i>Y</i><sub><i>J</i></sub>):
  <br><code>X_W = 2*(S_X &minus; 3*A)</code>, &nbsp; <code>Y_W = c_12 * Z_J * (S_X &minus; A)</code>, &nbsp; <code>Z_W = 2*X_J</code>

> **Note on Completeness:** Because <i>p</i> &equiv; 1 (mod 3), the parameter <i>d</i> = &minus;1/3 = (1/<i>c</i>)<sup>2</sup> is a quadratic residue in <b>F</b><sub><i>p</i></sub>. The addition law on <i>J</i><sub>&minus;1, &minus;1/3</sub> is **unified** (branchless on <i>P</i> = <i>Q</i> and identity), with exceptional poles occurring only when 3<i>Z</i><sub>1</sub><sup>2</sup><i>Z</i><sub>2</sub><sup>2</sup> + <i>X</i><sub>1</sub><sup>2</sup><i>X</i><sub>2</sub><sup>2</sup> = 0 (probability <i>O</i>(1/<i>p</i>) for hashed inputs). Deployments on BLS12-479+ requiring unconditional algebraic completeness can step through the 2-isogeny onto <i>J</i><sub>&minus;3, 3</sub> where <i>d</i> = 3 is a non-square.

---

## Algebraic Complexity of Fast Cofactor Clearing

Exact field-operation counts for inversion-free Fast Cofactor Clearing ([|1 &minus; <i>z</i>|]<i>P</i>) and equivalent multiplications assuming <b>S</b> = 0.75<b>M</b> (compiled C/Rust):

| Coordinate Model | Exception Safety | BLS12-479+ (80D + 5A) | BLS12-539+ (90D + 5A) |
| :--- | :--- | ---: | ---: |
| **RCB Weierstrass (<i>a</i> = 0)** | Complete (branchless) | 540<b>M</b> + 160<b>S</b> (660<b>M</b>) | 600<b>M</b> + 180<b>S</b> (735<b>M</b>) |
| **Jacobian Weierstrass (<i>a</i> = 0)** | Incomplete | 215<b>M</b> + 425<b>S</b> (534<b>M</b>) | 235<b>M</b> + 475<b>S</b> (591<b>M</b>) |
| **<i>J</i><sub>&minus;1, &minus;1/3</sub> (<b>P</b><sup>2</sup>, Ours)** | Unified (<b>0C</b>) | 210<b>M</b> + 425<b>S</b> (**529M**) | 230<b>M</b> + 475<b>S</b> (**586M**) |

Our homogeneous <b>P</b><sup>2</sup> model reduces FCC algebraic cost by **20%** (**1.25&times;**) relative to complete RCB Weierstrass while even outperforming incomplete <i>a</i> = 0 Jacobian arithmetic.

---
## Empirical Benchmarks (Magma V2.29-6, 1,000,000 Iterations)

Executed locally in **Magma V2.29-6** on a MacBook Pro (`MacBookPro13,3`, 2.7 GHz Quad-Core Intel Core i7) over **1,000,000 iterations** per stage, with **50/50 live-point algebraic verification assertions passing** on both curves (`bls12_swiftec_jacobi_h2c_benchmark.m`):

| Hash-to-Curve Pipeline (<b>G</b><sub>1</sub>) | Map (Cycles) | FCC (Cycles) | Total (Cycles) | Speedup vs. RFC 9380 |
| :--- | ---: | ---: | ---: | ---: |
| **BLS12-479+** (479-bit <i>p</i>, ~160-bit security, <i>Z</i><sub>SSWU</sub> = &minus;9) | | | | |
| RFC 9380 (2&times;SSWU + <i>J</i><sub>&minus;3, 3</sub> + 2-Isog) | 1,992,762 | 1,776,762 | 3,769,524 | 1.00&times; |
| Direct SwiftEC + RCB Weierstrass | 1,036,557 | 1,665,333 | 2,701,890 | 1.40&times; |
| **Fused SwiftEC + <i>J</i><sub>&minus;1, &minus;1/3</sub> (Ours)** | 1,054,053 | 1,759,023 | **2,813,076** | **1.34&times;** |
| **BLS12-539+** (539-bit <i>p</i>, ~192-bit security, <i>Z</i><sub>SSWU</sub> = 5) | | | | |
| RFC 9380 (2&times;SSWU + <i>J</i><sub>&minus;3, 3</sub> + 2-Isog) | 2,331,936 | 2,013,444 | 4,345,380 | 1.00&times; |
| Direct SwiftEC + RCB Weierstrass | 1,283,958 | 1,969,002 | 3,252,960 | 1.34&times; |
| **Fused SwiftEC + <i>J</i><sub>&minus;1, &minus;1/3</sub> (Ours)** | 1,302,696 | 2,034,207 | **3,336,903** | **1.30&times;** |

### Key Takeaways

* **End-to-End Speedup over RFC 9380:** Eliminating the second square root, point addition, and 2-isogeny accelerates the map stage by **1.89&times;** (BLS12-479+) and **1.79&times;** (BLS12-539+), yielding net end-to-end speedups of **1.34&times;** and **1.30&times;**. The fused projective lift costs only **17,496&ndash;18,738 cycles** (&lt; 0.65% of total runtime).
* **Interpreter Squaring Dispatch vs. Compiled C/Rust:** In Magma V2.29-6, generic `x^2` exponentiation dispatch incurs overhead exceeding direct multiplication (<b>S</b> &ge; <b>M</b>). Since <i>J</i><sub>&minus;1, &minus;1/3</sub> FCC executes 425&ndash;475 squarings vs. 160&ndash;180 in RCB (and our timed FCC stage also includes the Jacobian return morphism), Magma V2.29-6 shows a 3.3%&ndash;5.6% FCC interpreter penalty vs. RCB (while Magma V2.30-1 shows a 1.4%&ndash;2.7% lead). In compiled C/Rust with dedicated Montgomery squaring (<b>S</b> &approx; 0.75<b>M</b>), the squaring-heavy 2<b>M</b> + 5<b>S</b> doubling unlocks the full **20%** FCC reduction (~1.15&times; end-to-end over SwiftEC+RCB and ~1.50&times; over RFC 9380).
* **Role of Fast Constant-Time Legendre Symbols:** Replacing `JacobiSymbol` (modeling constant-time Bernstein&ndash;Yang `safegcd`) with pure-<b>F</b><sub><i>p</i></sub> Euler exponentiations raises SwiftEC total cost to **4,336,065 cycles** (BLS12-479+) and **5,225,391 cycles** (BLS12-539+), confirming that fast constant-time Jacobi symbols are essential for SwiftEC to beat 2&times;SSWU in practice.

---

## Repository Contents &amp; Reproduction

* `bls12_swiftec_jacobi_h2c_benchmark.m` &mdash; Full algebraic verification suite (Part A: 50 live-point assertions per curve verifying Theorem 1, Propositions 1&ndash;3, cross-pipeline equality between RCB and <i>J</i><sub>&minus;1, &minus;1/3</sub>, and strict <b>G</b><sub>1</sub> subgroup membership [<i>q</i>]<i>P</i> = <i>O</i>) and constant-time cycle benchmarks (Part B).

### Running the Suite

```bash
magma bls12_swiftec_jacobi_h2c_benchmark.m
```

> **Configuration:** Adjust `ITERS` at the top of the script (`10000` runs in ~76 seconds; `100000` runs full high-precision benchmarks) and `CPU_GHZ` to match your target processor clock frequency.

---

## Companion Research

This technical note completes the arithmetic stack for the even-cofactor BLS12-479+ and BLS12-539+ family introduced in:

1. **Steganographic Point Obfuscation via Explicit Inverse Isogenies for <i>j</i> &isin; {0, 1728}**  
   Preprint: [DOI: 10.5281/zenodo.23301009](https://doi.org/10.5281/zenodo.23301009) &middot; Code Archive: [DOI: 10.5281/zenodo.23017613](https://doi.org/10.5281/zenodo.23017613)
2. **Optimizing Elligator Squared for BLS Curves: A Jacobi Quartic Approach**  
   Code Archive: [DOI: 10.5281/zenodo.23537348](https://doi.org/10.5281/zenodo.23537348)

---

### 📚 Academic Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24869308.svg)](https://doi.org/10.5281/zenodo.24869308)

If you utilize these scripts or the BLS12-479+ / BLS12-539+ curve parameters in your research, please cite the associated paper:

```bibtex
@misc{chmora2026swiftec_jacobi,
  author       = {Chmora, Andrey L.},
  title        = {Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+: Fusing SwiftEC with $a_1 = -1$ Extended Jacobi Quartics},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24869308},
  url          = {https://doi.org/10.5281/zenodo.24869308}
}
```
