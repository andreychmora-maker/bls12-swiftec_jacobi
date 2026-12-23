# Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24869719.svg)](https://doi.org/10.5281/zenodo.24869719)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

---

## Overview

This repository accompanies the manuscript "Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+: Fusing SwiftEC with <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartics". It provides three self-contained **Magma** verification and constant-time benchmarking suites demonstrating that the steganographically optimal curve family

<p align="center">
  <i>E</i> / <b>F</b><sub><i>p</i></sub> : &nbsp; <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 &nbsp;&nbsp;(<i>j</i> = 0, &nbsp; <i>p</i> &equiv; 1 mod 3)
</p>

admits a direct, **isogeny-free** algebraic fusion between **SwiftEC** (Shallue&ndash;van de Woestijne surface encoding) and the canonical <i>a</i><sub>1</sub> = &minus;1 Extended Jacobi Quartic model

<p align="center">
  <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> : &nbsp; <i>Y</i><sup>2</sup><i>Z</i><sup>2</sup> = &minus;(1/3)<i>X</i><sup>4</sup> &minus; 2<i>X</i><sup>2</sup><i>Z</i><sup>2</sup> + <i>Z</i><sup>4</sup>
</p>

spanning standalone inversion-free Hash-to-Curve (<b>G</b><sub>1</sub>), fused constant-time Hash-and-Sign / VRF / OPRF evaluation (<i>P</i> = [sk]<i>H</i>(<i>m</i>)), and full isogeny-free **covert BLS signing** with cofactor blinding and Elligator Squared directly on <i>E</i>:

1. **Zero-Isogeny Birational Equivalence (Theorem 1):** Reuses the exact constant <i>c</i> = &radic;(&minus;3) &isin; <b>F</b><sub><i>p</i></sub> already precomputed for SwiftEC to map <i>E</i> directly onto <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>, bypassing the degree-2 isogeny bridge required by RFC 9380 SSWU.
2. **Inversion-Free Projective Fusion (Proposition 1):** Lifts projective SwiftEC outputs (<i>N</i>, <i>D</i>, <i>W</i>) directly into homogeneous <b>P</b><sup>2</sup> Jacobi coordinates in 3<b>M</b> + 3<b>S</b> + 1<b>C</b> (0<b>I</b>), and projects the cleared <b>G</b><sub>1</sub> point straight back to Jacobian Weierstrass coordinates in 2<b>M</b> + 1<b>S</b> + 1<b>C</b> (0<b>I</b>) ready for Miller-loop pairing evaluation.
3. **Zero-Constant <b>P</b><sup>2</sup> Arithmetic (Propositions 2 &amp; 3):** Specializing to <i>a</i><sub>1</sub> = &minus;1 and clearing the rational denominator 3 of <i>d</i> = &minus;1/3 eliminates all curve-constant multiplications (0<b>C</b>) from both dedicated doubling (2<b>M</b> + 5<b>S</b> + 0<b>C</b>) and unified addition (10<b>M</b> + 5<b>S</b> + 0<b>C</b>).
4. **Ultra-Sparse NAF Fast Cofactor Clearing:** Both **BLS12-479+** and **BLS12-539+** admit weight-6 signed NAF representations for |1 &minus; <i>z</i>|, reducing constant-time Fast Cofactor Clearing to **80** (resp. **90**) doublings and strictly **5** unified additions.
5. **Fused Hash-and-Sign via Universal <i>w'</i>-Ladders &amp; Collapsed Recovery (Propositions 4 &amp; 5):** Because <i>d</i> = &minus;1/3 = (1/<i>c</i>)<sup>2</sup> is always a square in <b>F</b><sub><i>p</i></sub> for <i>p</i> &equiv; 1 (mod 3) (across both <i>p</i> &equiv; 7 and <i>p</i> &equiv; 1 mod 12), keeping the cleared <b>G</b><sub>1</sub> point on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> unlocks a universal 5<b>M</b> + 6<b>S</b>/bit two-coordinate differential <i>w'</i>-ladder on **both** BLS12-479+ and BLS12-539+, paired with a collapsed zero-square-root doubling-and-return exit (<i>R</i> &#8614; <i>&psi;</i><sup>&minus;1</sup>([2]<i>R</i>)) supporting both 1-inversion affine and strictly **0-inversion** end-to-end Jacobian outputs.
6. **Isogeny-Free Covert BLS Signing Pipeline (Proposition 6):** Extending the stack to full covert BLS signing (SwiftEC + secret signing + two-generator odd cofactor blinding + <b>P</b><sup>2</sup> 2-Sylow blinding + Elligator Squared directly on <i>E</i>, paired with zero-exit-inversion <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> receiver deobfuscation) **annihilates the sender's FCC loop** (collapsing it by **16.8&times;&ndash;26.5&times;** to just 1&ndash;4 doublings), reuses the exact same 5<b>M</b> + 6<b>S</b>/bit <i>w'</i>-ladder for odd cofactor blinding, and absorbs 64-bit hardware DPA hardening while remaining **1.38&times;&ndash;1.46&times;** faster end-to-end than unblinded 2-generator RCB.

---

## Supported Curves &amp; Cofactor Structure

Both curves share the base Weierstrass equation <i>E</i> : <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 with full <b>F</b><sub><i>p</i></sub>-rational 2-torsion (4 | <i>h</i>) and sparse seeds <i>z</i>:

| Parameter | BLS12-479+ (~160-bit security) | BLS12-539+ (~192-bit security) |
| :--- | :--- | :--- |
| **Base Field Prime (<i>p</i>)** | 479-bit, <i>p</i> &equiv; 7 (mod 12), 2-adicity <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 1 | 539-bit, <i>p</i> &equiv; 1 (mod 12), 2-adicity <i>v</i><sub>2</sub>(<i>p</i> &minus; 1) = 4 |
| **Subgroup Order (<i>q</i>)** | 321-bit prime | 361-bit prime |
| **Seed (<i>z</i>)** | `0x10000000000000000106B` (HW = 7) | `0x400000000000000000032F1` (HW = 9) |
| **FCC Scalar (&#124;1 &minus; <i>z</i>&#124; = <i>z</i> &minus; 1)** | 2<sup>80</sup> + 2<sup>12</sup> + 2<sup>6</sup> + 2<sup>5</sup> + 2<sup>3</sup> + 2<sup>1</sup> | 2<sup>90</sup> + 2<sup>14</sup> &minus; 2<sup>12</sup> + 2<sup>10</sup> &minus; 2<sup>8</sup> &minus; 2<sup>4</sup> |
| **FCC Chain Cost** | 80 Doublings + 5 Unified Additions | 90 Doublings + 5 Unified Additions |
| **Cofactor Decomposition (<i>E</i>[<i>h</i>])** | (<b>Z</b>/2<b>Z</b>)<sup>2</sup> &oplus; <b>Z</b>/<i>n</i><sub>1</sub><b>Z</b> (80-bit) &oplus; <b>Z</b>/<i>n</i><sub>2</sub><b>Z</b> (78-bit) | (<b>Z</b>/16<b>Z</b>)<sup>2</sup> &oplus; <b>Z</b>/<i>n</i><sub>1</sub><b>Z</b> (87-bit) &oplus; <b>Z</b>/<i>n</i><sub>2</sub><b>Z</b> (85-bit), 27 &#124; (<i>z</i> &minus; 1), 3 &#124; <i>n</i><sub>2</sub> |
| **Direct Elligator 2 on <i>E</i> (<i>&zeta;</i>)** | <i>&zeta;</i> = &minus;1 on <i>y</i><sup>2</sup> = <i>X</i><sup>3</sup> &minus; 3<i>X</i><sup>2</sup> + 3<i>X</i> (<i>X</i> = <i>x</i> + 1) | <i>&zeta;</i> = 5 on <i>y</i><sup>2</sup> = <i>X</i><sup>3</sup> &minus; 3<i>X</i><sup>2</sup> + 3<i>X</i> (<i>X</i> = <i>x</i> + 1) |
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

- **SwiftEC &rarr; <b>P</b><sup>2</sup> Jacobi Lift (3<b>M</b> + 3<b>S</b> + 1<b>C</b>):** Given projective SwiftEC output (<i>N</i>, <i>D</i>, <i>W</i>) representing (<i>N</i>/<i>D</i>, <i>W</i>/<i>D</i><sup>2</sup>) with <i>U</i> = <i>N</i> + <i>D</i> and <i>P</i> = <i>U</i>&middot;<i>D</i>:
  <br><i>X</i><sub>J</sub> = (<i>c</i>&middot;<i>P</i>)&middot;<i>W</i>, &nbsp;&nbsp; <i>Y</i><sub>J</sub> = <i>P</i>&middot;(<i>U</i><sup>2</sup> &minus; 3<i>D</i><sup>2</sup>), &nbsp;&nbsp; <i>Z</i><sub>J</sub> = <i>W</i><sup>2</sup>
- **<b>P</b><sup>2</sup> Jacobi &rarr; Jacobian Weierstrass Return (2<b>M</b> + 1<b>S</b> + 1<b>C</b>):** With precomputed <i>c</i><sub>12</sub> = 12<i>c</i>, <i>S</i><sub><i>X</i></sub> = <i>X</i><sub>J</sub><sup>2</sup>, and <i>A</i> = <i>Z</i><sub>J</sub>(<i>Z</i><sub>J</sub> + <i>Y</i><sub>J</sub>):
  <br><i>X</i><sub>W</sub> = 2(<i>S</i><sub><i>X</i></sub> &minus; 3<i>A</i>), &nbsp;&nbsp; <i>Y</i><sub>W</sub> = <i>c</i><sub>12</sub>&middot;<i>Z</i><sub>J</sub>&middot;(<i>S</i><sub><i>X</i></sub> &minus; <i>A</i>), &nbsp;&nbsp; <i>Z</i><sub>W</sub> = 2<i>X</i><sub>J</sub>

### Universal <i>w'</i>-Ladder &amp; Collapsed Doubling-and-Return Exit (<i>R</i> &#8614; <i>&psi;</i><sup>&minus;1</sup>([2]<i>R</i>))

Setting <i>s</i> = 1/<i>c</i> = &minus;<i>c</i>/3 (so <i>s</i><sup>2</sup> = &minus;1/3 = <i>d</i>) and <i>w'</i> = <i>s</i>&middot;<i>x</i><sub>J</sub><sup>2</sup> = <i>W</i>/<i>Z</i> yields a universal 5<b>M</b> + 6<b>S</b>/bit differential Montgomery ladder on **both** curves (or 6<b>M</b> + 6<b>S</b>/bit with projective <i>W'</i><sub>0</sub> / <i>Z'</i><sub>0</sub> and zero inversions), strictly exception-free on odd-order points:

- **Differential Addition (3<b>M</b> + 2<b>S</b>):** <i>M</i><sub>1</sub> = (<i>W</i><sub>1</sub> + <i>Z</i><sub>1</sub>)(<i>W</i><sub>2</sub> &minus; <i>Z</i><sub>2</sub>), &nbsp; <i>M</i><sub>2</sub> = (<i>W</i><sub>1</sub> &minus; <i>Z</i><sub>1</sub>)(<i>W</i><sub>2</sub> + <i>Z</i><sub>2</sub>), &nbsp; <i>W</i><sub>3</sub> = (<i>M</i><sub>2</sub> &minus; <i>M</i><sub>1</sub>)<sup>2</sup>, &nbsp; <i>Z</i><sub>3</sub> = <i>w'</i><sub>0</sub>&middot;(<i>M</i><sub>2</sub> + <i>M</i><sub>1</sub>)<sup>2</sup>
- **Differential Doubling (2<b>M</b> + 4<b>S</b>):** <i>U</i> = <i>W</i><sub>1</sub><sup>2</sup>, &nbsp; <i>V</i> = <i>Z</i><sub>1</sub><sup>2</sup>, &nbsp; <i>R</i> = (<i>W</i><sub>1</sub> + <i>Z</i><sub>1</sub>)<sup>2</sup> &minus; <i>U</i> &minus; <i>V</i>, &nbsp; <i>W</i><sub>3</sub> = 2<i>R</i>(<i>U</i> + <i>V</i> &minus; <i>c</i><i>R</i>), &nbsp; <i>Z</i><sub>3</sub> = (<i>V</i> &minus; <i>U</i>)<sup>2</sup>
- **Collapsed Doubling-and-Return Exit (<i>R</i> &#8614; <i>&psi;</i><sup>&minus;1</sup>([2]<i>R</i>)):** Running the ladder on the halved scalar <i>k'</i> = sk&middot;2<sup>&minus;1</sup> mod <i>q</i> and fusing the final doubling on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> directly into <i>&psi;</i><sup>&minus;1</sup> eliminates the &plusmn;&radic;<i>w</i><sub><i>k</i></sub> ambiguity identically and recovers [sk]<i>Q</i> = <i>&psi;</i><sup>&minus;1</sup>([2]<i>R</i><sub><i>k</i></sub>) &isin; <i>E</i>(<b>F</b><sub><i>p</i></sub>) with zero square roots via <i>x</i><sub>E</sub> = (2<i>w'</i> + <i>c</i>((<i>w'</i>)<sup>2</sup> + 1)) / (4<i>w'</i>) and <i>y</i><sub>E</sub> = <i>c</i>&middot;<i>t</i>&middot;(1 &minus; (<i>w'</i>)<sup>2</sup>) / (8(<i>w'</i>)<sup>2</sup>), outputting affine (1<b>I</b>), Jacobian (0<b>I</b>), or homogeneous <b>P</b><sup>2</sup> coordinates (0<b>I</b>: <i>X</i><sub>P</sub> = 2<i>K</i>&middot;<i>W</i><sub><i>k</i></sub><i>Z</i><sub><i>k</i></sub>&middot;<i>A</i><sub>num</sub>, &nbsp; <i>Y</i><sub>P</sub> = <i>B</i><sub>num</sub>, &nbsp; <i>Z</i><sub>P</sub> = 8<i>K</i>&middot;<i>W</i><sub><i>k</i></sub><sup>2</sup><i>Z</i><sub><i>k</i></sub><sup>2</sup>).

### Isogeny-Free Covert BLS Signing &amp; Direct Elligator 2 on <i>E</i>

- **Annihilated Sender FCC (2-Sylow Clearing Only):** Applying just <i>e</i> doublings on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>, where <i>e</i> = <i>v</i><sub>2</sub>(<i>z</i> &minus; 1) is the 2-adic valuation of <i>z</i> &minus; 1 (1<b>D</b> on BLS12-479+, 4<b>D</b> on BLS12-539+), kills the entire 2-Sylow component of <i>P</i><sub>raw</sub>, ensuring that <i>Q</i><sub>odd</sub> = [2<sup><i>e</i></sup>]<i>P</i><sub>J</sub> and fixed odd-order cofactor generators <i>H</i><sub>1</sub>, <i>H</i><sub>2</sub> are strictly free of 2-torsion poles in the <i>w'</i>-ladder. The signing ladder runs on <i>k</i><sub>sig</sub> = sk&middot;(2<sup><i>e</i>+1</sup>)<sup>&minus;1</sup> mod <i>q</i>, while uniform odd blinding reuses the same <i>w'</i>-ladder on halved scalars <i>r'</i><sub><i>i</i></sub> = <i>r</i><sub><i>i</i></sub>&middot;2<sup>&minus;1</sup> mod <i>n</i><sub><i>i</i></sub>.
- **Single-Inversion <b>P</b><sup>2</sup> Assembly &amp; Direct Elligator Squared:** All three <i>w'</i>-ladder outputs exit directly into homogeneous <b>P</b><sup>2</sup> Weierstrass coordinates (0<b>I</b>), combine via complete RCB additions with branchless <b>P</b><sup>2</sup> 2-Sylow table lookups (1&times;4 entries on BLS12-479+; 2&times;16 entries on BLS12-539+), normalize once (1<b>I</b>), and encode directly on <i>E</i> shifted by <i>X</i> = <i>x</i> + 1: <i>y</i><sup>2</sup> = <i>X</i><sup>3</sup> &minus; 3<i>X</i><sup>2</sup> + 3<i>X</i> (<i>A</i> = &minus;3, <i>B</i> = 3).
- **Zero-Exit-Inversion Receiver Deobfuscation:** The receiver maps (<i>u</i><sub>obf</sub>, <i>v</i><sub>obf</sub>) onto <i>E</i>, lifts both points to <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> (0<b>I</b>), sums them, executes sparse NAF FCC ([<i>z</i> &minus; 1]), and returns &Sigma; = [sk]<i>H</i>(<i>m</i>) in Jacobian coordinates on <i>E</i> with zero exit inversions.

> **Note on Completeness:** Because <i>p</i> &equiv; 1 (mod 3), the parameter <i>d</i> = &minus;1/3 = (1/<i>c</i>)<sup>2</sup> is a quadratic residue in <b>F</b><sub><i>p</i></sub>. During sparse NAF FCC (and receiver deobfuscation), the addition law on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> is **unified** (branchless on <i>P</i> = <i>Q</i> and identity), with exceptional poles occurring only when <i>F</i> = 3<i>Z</i><sub>1</sub><sup>2</sup><i>Z</i><sub>2</sub><sup>2</sup> + <i>X</i><sub>1</sub><sup>2</sup><i>X</i><sub>2</sub><sup>2</sup> = 0 (probability <i>O</i>(1/<i>p</i>) for honest inputs; guarded on the public receiver side via a zero-check on <i>F</i>). On odd-order inputs (<b>G</b><sub>1</sub>, <i>Q</i><sub>odd</sub>, <i>H</i><sub>1</sub>, <i>H</i><sub>2</sub>), the <i>w'</i>-ladder is **strictly exception-free** on both curves. Deployments on BLS12-479+ requiring unconditional algebraic completeness over all cofactor inputs or RFC 9380 <i>E</i><sub>isog</sub> wire compatibility can alternatively cross <i>&phi;</i> onto <i>J</i><sub>&minus;3,&nbsp;3</sub> where <i>d</i> = 3 is a non-square.

---

## Algebraic Complexity (Compiled C/Rust Projection, <b>S</b> = 0.75<b>M</b>)

### 1. Standalone Fast Cofactor Clearing ([|1 &minus; <i>z</i>|]<i>P</i>)

| Coordinate Model | Exception Safety | BLS12-479+ (80<b>D</b> + 5<b>A</b>) | BLS12-539+ (90<b>D</b> + 5<b>A</b>) |
| :--- | :--- | ---: | ---: |
| **RCB Weierstrass (<i>a</i> = 0)** | Complete (branchless) | 540<b>M</b> + 160<b>S</b> (660<b>M</b>) | 600<b>M</b> + 180<b>S</b> (735<b>M</b>) |
| **Jacobian Weierstrass (<i>a</i> = 0)** | Incomplete | 215<b>M</b> + 425<b>S</b> (534<b>M</b>) | 235<b>M</b> + 475<b>S</b> (591<b>M</b>) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> (<b>P</b><sup>2</sup>, Ours)** | Unified (0<b>C</b>) | 210<b>M</b> + 425<b>S</b> (**529M**) | 230<b>M</b> + 475<b>S</b> (**586M**) |

### 2. Fused Hash-and-Sign Post-Map Core (Lift + NAF FCC + [sk]<i>Q</i>)

- **Complete RCB (<i>a</i> = 0, 18<b>M</b> + 2<b>S</b>/bit):** 6,921<b>M</b> (BLS12-479+) / 7,776<b>M</b> (BLS12-539+).
- **2-Isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> <i>w</i>-ladder (6<b>M</b> + 6<b>S</b>/bit):** 3,925<b>M</b> (BLS12-479+).
- **Fused <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i>-ladder (5<b>M</b> + 6<b>S</b>/bit, Ours):** **3,585M** (BLS12-479+) / **4,022M** (BLS12-539+) &mdash; **1.93&times;** speedup on **both** curves (**1.77&times;** in 0-inversion mode), beating 2-isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> on BLS12-479+ by **8.7%**.

### 3. Isogeny-Free Covert BLS Signing Sender Core (Lift + FCC/2S + Sign + Blind + <b>P</b><sup>2</sup> Assembly)

- **Naive Complete RCB ([<i>q</i>]<i>R</i> blinding):** 13,193<b>M</b> (BLS12-479+) / 14,828<b>M</b> (BLS12-539+).
- **Strong 2-Generator Complete RCB ([<i>r</i><sub>1</sub>]<i>H</i><sub>1</sub> + [<i>r</i><sub>2</sub>]<i>H</i><sub>2</sub> + <i>C</i><sub>2-Syl</sub>):** 10,038<b>M</b> (BLS12-479+) / 11,178<b>M</b> (BLS12-539+).
- **Fused Isogeny-Free <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Ours):** **4,599M** (BLS12-479+) / **5,141M** (BLS12-539+) &mdash; **2.17&times;&ndash;2.18&times;** core speedup over 2-generator RCB and **2.87&times;&ndash;2.88&times;** over naive RCB (even with 64-bit DPA scalar blinding, **5,211M** / **5,753M** achieves **1.93&times;&ndash;1.94&times;** over unblinded 2-generator RCB).

---

## Empirical Benchmarks (Magma V2.29-6)

Executed locally in **Magma V2.29-6** on a MacBook Pro (`MacBookPro13,3`, 2.7 GHz Quad-Core Intel Core i7), with **50/50 live-point algebraic verification assertions passing** on both curves across all three suites.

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

Units in **M cyc** (10<sup>6</sup> CPU cycles); Magma's compiled non-CT built-in [sk]<i>Q</i> runs in **8.06M cyc** (BLS12-479+) and **9.95M cyc** (BLS12-539+).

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

### 3. Isogeny-Free Covert BLS Signing (`bls12_swiftec_jacobi_sign_obf_benchmark.m`, 20-Round Palindromic Interleaving)

400-iteration warm-up + 20-round ABBA (forward/reverse) block interleaving across all 14 timed stages (**50,000** short / **10,000** ladder / **20,000** Elligator Squared iterations; thermal drift &lt; 1.2%). Shared stages on BLS12-479+ / BLS12-539+: **SwiftEC Map** (1.01 / 1.23M), **Elligator Squared on <i>E</i>** (2.97M at avg. 2.008 trials / 3.60M at avg. 1.982 trials), **Receiver Deobfuscation on <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub>** (3.70 / 4.61M, 0 exit inversions), and non-CT built-in [sk]<i>Q</i> (7.61 / 10.00M).

| Sender Pipeline (M cyc) | FCC/2S | Sign | Blind | Asm | Core (vs. 2G) | E2E (vs. 2G) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **BLS12-479+** (321-bit <i>q</i>, 80+78-bit odd blind, <i>E</i>[2<sup>&infin;</sup>] &cong; (<b>Z</b>/2<b>Z</b>)<sup>2</sup>, Map 1.01M, Obf 2.97M) | | | | | | |
| Naive RCB ([<i>q</i>]<i>R</i>) | 1.59 | 18.01 | 17.93 | 0.04 | 37.57 (0.76&times;) | 41.56 (0.78&times;) |
| Strong 2-Gen RCB (baseline) | 1.59 | 18.01 | 8.89 | 0.09 | 28.58 (1.00&times;) | 32.56 (1.00&times;) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Ours)** | **0.06** | **11.36** | **5.72** | **0.09** | **17.23 (1.66&times;)** | **21.22 (1.53&times;)** |
| <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> + 64b DPA | 0.06 | 13.78 | 5.72 | 0.09 | 19.65 (1.45&times;) | 23.64 (1.38&times;) |
| **BLS12-539+** (361-bit <i>q</i>, 87+85-bit odd blind, <i>E</i>[2<sup>&infin;</sup>] &cong; (<b>Z</b>/16<b>Z</b>)<sup>2</sup>, Map 1.23M, Obf 3.60M) | | | | | | |
| Naive RCB ([<i>q</i>]<i>R</i>) | 2.01 | 22.96 | 22.16 | 0.04 | 47.17 (0.76&times;) | 52.00 (0.78&times;) |
| Strong 2-Gen RCB (baseline) | 2.01 | 22.96 | 10.74 | 0.20 | 35.91 (1.00&times;) | 40.74 (1.00&times;) |
| **<i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> (Ours)** | **0.12** | **13.66** | **6.58** | **0.20** | **20.56 (1.75&times;)** | **25.39 (1.60&times;)** |
| <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i> + 64b DPA | 0.12 | 16.18 | 6.58 | 0.20 | 23.07 (1.56&times;) | 27.90 (1.46&times;) |

### Key Takeaways

- **Standalone Hash-to-Curve vs. RFC 9380:** Eliminating the second square root, point addition, and 2-isogeny accelerates the map stage by **1.89&times;** (BLS12-479+) and **1.79&times;** (BLS12-539+), yielding net end-to-end speedups of **1.34&times;** and **1.30&times;** (with the fused lift costing &lt; 0.65% of total runtime). In compiled C/Rust (<b>S</b> &approx; 0.75<b>M</b>), the 20% FCC reduction over complete RCB expands the standalone speedup to **~1.13&times;** over SwiftEC+RCB and **~1.50&times;&ndash;1.53&times;** over standard RFC 9380 with complete Weierstrass FCC.
- **Fused Hash-and-Sign Breakthrough:** For <i>P</i> = [sk]<i>H</i>(<i>m</i>), the fused <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> <i>w'</i>-ladder delivers **1.47&times;&ndash;1.58&times;** end-to-end speedups over SwiftEC+RCB (**1.51&times;&ndash;1.63&times;** post-map), beats 2-isogenous <i>J</i><sub>&minus;3,&nbsp;3</sub> on BLS12-479+ by **7.5%** in scalar multiplication, and supports a strictly **0-inversion** end-to-end Jacobian mode within **3.0%&ndash;4.5%** of the normalized variant.
- **Covert BLS Signing &amp; DPA Headroom:** Collapsing sender FCC to 2-Sylow clearing cuts the pre-signing stage by **26.5&times;** (BLS12-479+) and **16.8&times;** (BLS12-539+), yielding **1.66&times;&ndash;1.75&times;** core (**1.53&times;&ndash;1.60&times;** E2E) speedups over strong 2-generator RCB and **2.18&times;&ndash;2.29&times;** core (**1.96&times;&ndash;2.05&times;** E2E) over naive [<i>q</i>]<i>R</i> RCB. Layering 4<b>M</b> coordinate randomization and 64-bit additive scalar blinding still outperforms **unblinded** 2-generator RCB by **1.38&times;&ndash;1.46&times;** E2E (**1.76&times;&ndash;1.86&times;** over unblinded naive RCB), while zero-exit-inversion receiver deobfuscation (3.70M / 4.61M cyc) is **5.5&times;&ndash;5.7&times;** lighter than the sender.
- **Role of Fast Constant-Time Legendre Symbols:** Replacing `JacobiSymbol` (modeling constant-time Bernstein&ndash;Yang `safegcd`) with pure-<b>F</b><sub><i>p</i></sub> Euler exponentiations raises SwiftEC total H2C cost to **4,336,065 cycles** (BLS12-479+) and **5,225,391 cycles** (BLS12-539+), confirming that fast constant-time Jacobi symbols are essential for SwiftEC to beat 2&times;SSWU in practice.

---

## Repository Contents &amp; Reproduction

- `bls12_swiftec_jacobi_h2c_benchmark.m` &mdash; Standalone Hash-to-Curve verification (50 live-point assertions per curve covering Theorem 1, Propositions 1&ndash;3, RCB vs. <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> equality, and [<i>q</i>]<i>P</i> = <i>O</i>) and 1,000,000-iteration cycle benchmarks (Table 2).
- `bls12_swiftec_jacobi_h2c_ladder_benchmark.m` &mdash; End-to-end <i>P</i> = [sk]<i>H</i>(<i>m</i>) verification (50 live-point assertions per curve covering Propositions 4&ndash;5, affine and 0-inversion Jacobian exits, RCB, and <i>J</i><sub>&minus;3,&nbsp;3</sub>) and stage-by-stage cycle benchmarks (Table 3).
- `bls12_swiftec_jacobi_sign_obf_benchmark.m` &mdash; End-to-end isogeny-free covert BLS signing verification (50 live-point sender-to-receiver assertions per curve covering Proposition 6, all four sender pipelines including 64-bit DPA hardening, direct Elligator Squared on <i>E</i>, and zero-exit-inversion <i>J</i><sub>&minus;1,&nbsp;&minus;1/3</sub> receiver deobfuscation) and 20-round thermally interleaved cycle benchmarks (Table 4).

### Running the Suites

```bash
magma bls12_swiftec_jacobi_h2c_benchmark.m
magma bls12_swiftec_jacobi_h2c_ladder_benchmark.m
magma bls12_swiftec_jacobi_sign_obf_benchmark.m
```
> **Configuration:** All three scripts are compatible with Magma **Magma V2.29-6** and **V2.30-1**. Adjust `ITERS` in `bls12_swiftec_jacobi_h2c_benchmark.m` (10000 for quick checks; 1000000 for Table 2), `N_BENCH_SHORT / N_BENCH_LADDER` in `bls12_swiftec_jacobi_h2c_ladder_benchmark.m` (500 runs in ~40 s on the Magma Calculator; 1000000 / 100000 reproduces Table 3 in ~3.1 hours locally), and `N_ROUNDS / N_BENCH_SHORT / N_BENCH_LADDER / N_BENCH_OBF` in `bls12_swiftec_jacobi_sign_obf_benchmark.m` (20 / 50000 / 10000 / 20000 reproduces Table 4 in ~17 minutes locally).
> 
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
