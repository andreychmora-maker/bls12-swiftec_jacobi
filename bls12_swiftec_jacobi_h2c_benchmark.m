/*=============================================================================
  Verification & Constant-Time Benchmark Suite:
  Inversion-Free Indifferentiable Hash-to-Curve on BLS12-479+ and BLS12-539+
  Fusing SwiftEC with a1 = -1 Extended Jacobi Quartics (J_{-1, -1/3})

  Compares three constant-time Hash-to-Curve (G1) pipelines on both curves:
    1) RFC 9380 (2x SSWU + J_{-3, 3} Add/FCC + Fused 2-Isogeny Return)
    2) Direct Projective SwiftEC + Complete a=0 RCB Weierstrass FCC
    3) Fused Projective SwiftEC + J_{-1, -1/3} Zero-Constant P^2 FCC (Ours)

  Compatible with Magma V2.29-6 / V2.30-1.
=============================================================================*/

// Set ITERS := 10000 for a quick (~1 min) run; 100000 for full paper benchmarks.
ITERS   := 100000;
N_TESTS := 50;
CPU_GHZ := 2.7;   // MacBookPro13,3 (2.7 GHz Quad-Core Intel Core i7)

/*-----------------------------------------------------------------------------
  Constant-Time Field Primitives
-----------------------------------------------------------------------------*/

CMov := function(a, b, flag)
    return a + flag * (b - a);
end function;

Sgn0 := function(x)
    return (Integers()!x) mod 2;
end function;

// Constant-time square root of a known square g in Fp (1 exponentiation)
// Supports S = v2(p-1) = 1 (p = 3 mod 4) and S = 4 (BLS12-539+)
CT_Sqrt := function(g, S, exp_c2, roots2, Fp)
    if S eq 1 then
        return g^exp_c2;
    else
        r := g^exp_c2;
        y := r * g;
        t := r * y; // t = g^Q_odd
        m1 := Fp!(-1);
        // i = 3
        t_test := (t^2)^2;
        need := (t_test eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[1], need);
        t := CMov(t, t * roots2[2], need);
        // i = 2
        t_test := t^2;
        need := (t_test eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[2], need);
        t := CMov(t, t * roots2[3], need);
        // i = 1
        need := (t eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[3], need);
        return y;
    end if;
end function;

// Constant-time sqrt_ratio(u, v) for SSWU (RFC 9380 Appendix F.2.1)
// Returns (is_sq in {0,1} as Fp, y) where y^2 = u/v if is_sq=1 else Z*u/v
CT_SqrtRatio := function(u, v, S, Z_fp, exp_sr, sqrt_mZ, c3, c7, roots2, Fp)
    if S eq 1 then
        v2  := v^2;
        uv3 := (u * v2) * v;
        uv7 := (uv3 * v2) * v2;
        y1  := uv3 * (uv7^exp_sr);
        y2  := y1 * sqrt_mZ;
        is_sq := (y1^2 * v eq u) select Fp!1 else Fp!0;
        return is_sq, CMov(y2, y1, is_sq);
    else
        v2  := v^2;
        v3  := v2 * v;
        v6  := v3^2;
        v7  := v6 * v;
        v14 := v7^2;
        v15 := v14 * v;
        v31 := (v15^2) * v;
        r   := ((u * v31)^exp_sr) * v15;
        y   := r * u;
        t   := (r^2) * (u * v); // (u/v)^Q_odd
        t8  := ((t^2)^2)^2;
        is_sq := ((t8 eq Fp!1) or (u eq Fp!0)) select Fp!1 else Fp!0;
        y := CMov(y * c7, y, is_sq);
        t := CMov(t * c3, t, is_sq);
        m1 := Fp!(-1);
        // i = 3
        t_test := (t^2)^2;
        need := (t_test eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[1], need);
        t := CMov(t, t * roots2[2], need);
        // i = 2
        t_test := t^2;
        need := (t_test eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[2], need);
        t := CMov(t, t * roots2[3], need);
        // i = 1
        need := (t eq m1) select Fp!1 else Fp!0;
        y := CMov(y, y * roots2[3], need);
        return is_sq, y;
    end if;
end function;

/*-----------------------------------------------------------------------------
  1. Proposed Model: J_{-1, -1/3} (Y^2 Z^2 = -(1/3) X^4 - 2 X^2 Z^2 + Z^4)
     Propositions 1, 2, 3 (Zero Modular Inversions, Zero Constant Muls)
-----------------------------------------------------------------------------*/

// Proposition 2: 2M + 5S + 0C Homogeneous P^2 Doubling
J1_Dbl := function(X1, Y1, Z1)
    SX  := X1^2;
    SY  := Y1^2;
    SZ  := Z1^2;
    SX2 := SX + SX;
    D   := (SZ + SZ) - SX2 - SY;
    T   := (X1 + Y1)^2 - SX - SY;
    X3  := T * D;
    Z3  := D^2;
    Y3  := (SY + SY) * (SY + SX2) - Z3;
    return X3, Y3, Z3;
end function;

// Proposition 3: 10M + 5S + 0C Zero-Constant Unified Addition
J1_Add := function(X1, Y1, Z1, X2, Y2, Z2)
    A   := X1 * X2;
    B   := Z1 * Z2;
    E   := Y1 * Y2;
    A2  := A^2;
    B2  := B^2;
    WAB := (A + B)^2 - A2 - B2;
    S1  := (X1 + Y1) * (X2 + Y2) - A - E;
    S2  := (X1 + Z1) * (X2 + Z2) - A - B;
    B3  := B2 + B2 + B2;
    F   := B3 + A2;
    G   := B3 - A2;
    A2x := A + A;
    T1  := (E - A2x) * G;
    T2  := A2x * (S2^2 - WAB);
    BF  := B * F;
    X3t := BF * S1;
    X3  := X3t + X3t + X3t;
    Y3t := B * (T1 - T2);
    Y3  := Y3t + Y3t + Y3t;
    Z3  := F^2;
    return X3, Y3, Z3;
end function;

// Proposition 1.1: Projective SwiftEC (N, D, W) -> J_{-1, -1/3} (3M + 3S + 1C)
SwiftEC_To_J1 := function(N, D, W, c_fp, Fp)
    U  := N + D;
    P  := U * D;
    D2 := D^2;
    XJ := (c_fp * P) * W;
    YJ := P * (U^2 - (D2 + D2 + D2));
    ZJ := W^2;
    is_zero := (W eq Fp!0) select Fp!1 else Fp!0;
    XJ := CMov(XJ, Fp!0, is_zero);
    YJ := CMov(YJ, Fp!1, is_zero);
    ZJ := CMov(ZJ, Fp!1, is_zero);
    return XJ, YJ, ZJ;
end function;

// Proposition 1.2: J_{-1, -1/3} -> Jacobian Weierstrass on E (2M + 1S + 1C)
J1_To_E_Jac := function(XJ, YJ, ZJ, c12_fp, Fp)
    SX := XJ^2;
    A  := ZJ * (ZJ + YJ);
    A3 := A + A + A;
    XW := SX - A3; XW := XW + XW;
    YW := (c12_fp * ZJ) * (SX - A);
    ZW := XJ + XJ;
    is_id := (XJ eq Fp!0) select Fp!1 else Fp!0;
    XW := CMov(XW, Fp!1, is_id);
    YW := CMov(YW, Fp!1, is_id);
    ZW := CMov(ZW, Fp!0, is_id);
    return XW, YW, ZW;
end function;

/*-----------------------------------------------------------------------------
  2. Projective SwiftEC Map on E: y^2 = x^3 + 1 (Eqs. 2-4)
     use_euler = true  -> strict pure-Fp exponentiation Legendre (g^((p-1)/2))
     use_euler = false -> native JacobiSymbol (models C/Rust CT safegcd)
-----------------------------------------------------------------------------*/

Projective_SwiftEC := function(u_in, t_in, c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, use_euler)
    u := CMov(u_in, Fp!1, (u_in eq Fp!0) select Fp!1 else Fp!0);
    t := CMov(t_in, Fp!1, (t_in eq Fp!0) select Fp!1 else Fp!0);
    u2 := u^2;
    u3 := u2 * u;
    t2 := t^2;
    u3p1 := u3 + Fp!1;
    bad := ((u3p1 + t2) eq Fp!0) select Fp!1 else Fp!0;
    t  := CMov(t, t + t, bad);
    t2 := CMov(t2, (t2 + t2) + (t2 + t2), bad);

    NX := u3p1 - t2;
    NY := u3p1 + t2;
    cNX := c_fp * NX;

    N1 := -u * (NY + cNX);
    N2 := -u * (NY - cNX);
    D1 := NY + NY;

    u2t2 := u2 * t2;
    D3   := u2t2 + u2t2 + u2t2; // 3 * u^2 * t^2
    N3   := D3 * u - NY^2;

    D1_3 := D1^3;
    g1   := D1 * (N1^3 + D1_3);
    g2   := D1 * (N2^3 + D1_3);
    g3   := D3 * (N3^3 + D3^3);

    if use_euler then
        e1 := g1^exp_leg;
        e2 := g2^exp_leg;
        sq1 := ((e1 eq Fp!1) or (g1 eq Fp!0)) select Fp!1 else Fp!0;
        sq2 := ((e2 eq Fp!1) or (g2 eq Fp!0)) select Fp!1 else Fp!0;
    else
        j1 := JacobiSymbol(Integers()!g1, p);
        j2 := JacobiSymbol(Integers()!g2, p);
        sq1 := (j1 ge 0) select Fp!1 else Fp!0;
        sq2 := (j2 ge 0) select Fp!1 else Fp!0;
    end if;

    N := CMov(N3, N2, sq2);
    D := CMov(D3, D1, sq2);
    g := CMov(g3, g2, sq2);

    N := CMov(N, N1, sq1);
    D := CMov(D, D1, sq1);
    g := CMov(g, g1, sq1);

    W := CT_Sqrt(g, S, exp_sqrt, roots2, Fp);

    flip := (Sgn0(W) ne Sgn0(t)) select Fp!1 else Fp!0;
    W := CMov(W, -W, flip);

    return N, D, W;
end function;

/*-----------------------------------------------------------------------------
  3. Complete a=0 RCB Weierstrass Arithmetic on E: y^2 = x^3 + 1 (b3 = 3)
     Algorithms 7 & 9 of Renes-Costello-Batina (2016)
-----------------------------------------------------------------------------*/

RCB_Dbl := function(X, Y, Z)
    t0 := Y^2;
    Z3 := t0 + t0; Z3 := Z3 + Z3; Z3 := Z3 + Z3; // 8*Y^2
    t1 := Y * Z;
    t2 := Z^2;
    t2 := t2 + t2 + t2; // 3*b*Z^2
    X3 := t2 * Z3;
    Y3 := t0 + t2;
    Z3 := t1 * Z3;
    t1 := t2 + t2; t2 := t1 + t2; // 9*b*Z^2
    t0 := t0 - t2;
    Y3 := t0 * Y3;
    Y3 := X3 + Y3;
    t1 := X * Y;
    X3 := t0 * t1;
    X3 := X3 + X3;
    return X3, Y3, Z3;
end function;

RCB_Add := function(X1, Y1, Z1, X2, Y2, Z2)
    t0 := X1 * X2;
    t1 := Y1 * Y2;
    t2 := Z1 * Z2;
    t3 := (X1 + Y1) * (X2 + Y2) - (t0 + t1);
    t4 := (Y1 + Z1) * (Y2 + Z2) - (t1 + t2);
    Y3 := (X1 + Z1) * (X2 + Z2) - (t0 + t2);
    t0 := t0 + t0 + t0;
    t2 := t2 + t2 + t2;
    Z3 := t1 + t2;
    t1 := t1 - t2;
    Y3 := Y3 + Y3 + Y3;
    X3 := t3 * t1 - t4 * Y3;
    Y3 := t1 * Z3 + Y3 * t0;
    Z3 := Z3 * t4 + t0 * t3;
    return X3, Y3, Z3;
end function;

/*-----------------------------------------------------------------------------
  4. RFC 9380 Baseline: SSWU on E_isog (y^2 = x^3 - 15x + 22) + J_{-3, 3}
     + Fused 2-Isogeny Return to Jacobian Weierstrass on E
-----------------------------------------------------------------------------*/

SSWU_To_J3 := function(u, Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp)
    A_iso := Fp!(-15);
    B_iso := Fp!(22);
    tv1 := Z_fp * u^2;
    tv2 := tv1^2 + tv1;
    x1n := B_iso * (tv2 + Fp!1);
    is_z := (tv2 eq Fp!0) select Fp!1 else Fp!0;
    x1d := CMov((-A_iso) * tv2, A_iso * Z_fp, is_z);

    xd2 := x1d^2;
    xd3 := xd2 * x1d;
    gx1n := x1n^3 + A_iso * x1n * xd2 + B_iso * xd3;

    is_sq, y1 := CT_SqrtRatio(gx1n, xd3, S, Z_fp, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
    y2 := (tv1 * u) * y1;

    xn := CMov(tv1 * x1n, x1n, is_sq);
    y  := CMov(y2, y1, is_sq);

    flip := (Sgn0(y) ne Sgn0(u)) select Fp!1 else Fp!0;
    y := CMov(y, -y, flip);

    U  := xn - (x1d + x1d);
    XJ := (U + U) * xd2 * y;
    YJ := U * (U^2 + (xd2 + xd2 + xd2));
    ZJ := xd3 * y^2;
    is_y0 := (y eq Fp!0) select Fp!1 else Fp!0;
    XJ := CMov(XJ, Fp!0, is_y0);
    YJ := CMov(YJ, Fp!(-1), is_y0);
    ZJ := CMov(ZJ, Fp!1, is_y0);
    return XJ, YJ, ZJ;
end function;

J3_Dbl := function(X1, Y1, Z1)
    SX  := X1^2;
    SY  := Y1^2;
    SZ  := Z1^2;
    SX3 := SX + SX + SX;
    D   := (SZ + SZ) - SX3 - SY;
    T   := (X1 + Y1)^2 - SX - SY;
    X3  := T * D;
    Z3  := D^2;
    Y3  := (SY + SY) * (SY + SX3) - Z3;
    return X3, Y3, Z3;
end function;

J3_Add := function(X1, Y1, Z1, X2, Y2, Z2)
    A   := X1 * X2;
    B   := Z1 * Z2;
    E   := Y1 * Y2;
    A2  := A^2;
    B2  := B^2;
    WAB := (A + B)^2 - A2 - B2;
    S1  := (X1 + Y1) * (X2 + Y2) - A - E;
    S2  := (X1 + Z1) * (X2 + Z2) - A - B;
    dA2 := A2 + A2 + A2;
    F   := B2 - dA2;
    G   := B2 + dA2;
    A3  := A + A + A;
    T1  := (E - A3) * G;
    T2  := (A3 + A3) * (S2^2 - WAB);
    X3  := (B * F) * S1;
    Y3  := B * (T1 + T2);
    Z3  := F^2;
    return X3, Y3, Z3;
end function;

J3_To_E_Fused_Jac := function(XJ, YJ, ZJ, Fp)
    SX := XJ^2;
    D  := SX + SX;
    Z2Y := ZJ * (ZJ + YJ);
    N  := (Z2Y + Z2Y) + (Z2Y + Z2Y) - (D + D + D);
    N2 := N^2;
    D2 := D^2;
    D2x3 := D2 + D2 + D2;
    ND2  := N * D; ND2 := ND2 + ND2;
    XW := (N + N) * (N2 + ND2 - D2x3);
    Z8 := ZJ + ZJ; Z8 := Z8 + Z8; Z8 := Z8 + Z8;
    YW := (Z8 * N2) * (N2 + D2x3);
    ZW := XJ * N; ZW := ZW + ZW; ZW := ZW + ZW;
    is_id := ((XJ eq Fp!0) or (N eq Fp!0)) select Fp!1 else Fp!0;
    XW := CMov(XW, Fp!1, is_id);
    YW := CMov(YW, Fp!1, is_id);
    ZW := CMov(ZW, Fp!0, is_id);
    return XW, YW, ZW;
end function;

/*-----------------------------------------------------------------------------
  5. Unrolled Sparse NAF Fast Cofactor Clearing Chains ([z - 1] * P)
     BLS12-479+: z - 1 = 2^80 + 2^12 + 2^6 + 2^5 + 2^3 + 2^1 (80D + 5A)
     BLS12-539+: z - 1 = 2^90 + 2^14 - 2^12 + 2^10 - 2^8 - 2^4 (90D + 5A)
-----------------------------------------------------------------------------*/

FCC_J1_479 := function(PX, PY, PZ)
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 68 do QX, QY, QZ := J1_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    for k := 1 to 6  do QX, QY, QZ := J1_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    return QX, QY, QZ;
end function;

FCC_J1_539 := function(PX, PY, PZ)
    mPX := -PX;
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 76 do QX, QY, QZ := J1_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ); QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, mPX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ); QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J1_Dbl(QX, QY, QZ); QX, QY, QZ := J1_Dbl(QX, QY, QZ);
    QX, QY, QZ := J1_Add(QX, QY, QZ, mPX, PY, PZ);
    for k := 1 to 4  do QX, QY, QZ := J1_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J1_Add(QX, QY, QZ, mPX, PY, PZ);
    for k := 1 to 4  do QX, QY, QZ := J1_Dbl(QX, QY, QZ); end for;
    return QX, QY, QZ;
end function;

FCC_J3_479 := function(PX, PY, PZ)
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 68 do QX, QY, QZ := J3_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    for k := 1 to 6  do QX, QY, QZ := J3_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    return QX, QY, QZ;
end function;

FCC_J3_539 := function(PX, PY, PZ)
    mPX := -PX;
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 76 do QX, QY, QZ := J3_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ); QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, mPX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ); QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := J3_Dbl(QX, QY, QZ); QX, QY, QZ := J3_Dbl(QX, QY, QZ);
    QX, QY, QZ := J3_Add(QX, QY, QZ, mPX, PY, PZ);
    for k := 1 to 4  do QX, QY, QZ := J3_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := J3_Add(QX, QY, QZ, mPX, PY, PZ);
    for k := 1 to 4  do QX, QY, QZ := J3_Dbl(QX, QY, QZ); end for;
    return QX, QY, QZ;
end function;

FCC_RCB_479 := function(PX, PY, PZ)
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 68 do QX, QY, QZ := RCB_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    for k := 1 to 6  do QX, QY, QZ := RCB_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    return QX, QY, QZ;
end function;

FCC_RCB_539 := function(PX, PY, PZ)
    mPY := -PY;
    QX := PX; QY := PY; QZ := PZ;
    for k := 1 to 76 do QX, QY, QZ := RCB_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ); QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, mPY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ); QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, PY, PZ);
    QX, QY, QZ := RCB_Dbl(QX, QY, QZ); QX, QY, QZ := RCB_Dbl(QX, QY, QZ);
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, mPY, PZ);
    for k := 1 to 4  do QX, QY, QZ := RCB_Dbl(QX, QY, QZ); end for;
    QX, QY, QZ := RCB_Add(QX, QY, QZ, PX, mPY, PZ);
    for k := 1 to 4  do QX, QY, QZ := RCB_Dbl(QX, QY, QZ); end for;
    return QX, QY, QZ;
end function;

/*-----------------------------------------------------------------------------
  6. Unified Suite Runner (Algebraic Verification + Cycle-Count Benchmarks)
-----------------------------------------------------------------------------*/

RunCurveSuite := procedure(name, z_seed, p, q, h, Z_int, is_479, n_tests, iters, cpu_ghz)
    printf "\n========================================================================\n";
    printf "  SUITE: %o (%o-bit p, %o-bit q, Z_SSWU = %o)\n", name, Ilog2(p) + 1, Ilog2(q) + 1, Z_int;
    printf "========================================================================\n";

    assert IsPrime(p) and IsPrime(q);
    assert (z_seed - 1)^2 div 3 eq h;
    assert z_seed^4 - z_seed^2 + 1 eq q;
    assert h * q + z_seed eq p;

    Fp := FiniteField(p);
    E  := EllipticCurve([Fp!0, Fp!1]);

    is_sq_m3, c_fp := IsSquare(Fp!(-3));
    assert is_sq_m3;
    c12_fp := Fp!12 * c_fp;

    Z_fp := Fp!Z_int;
    assert not IsSquare(Z_fp);

    Q_odd := p - 1;
    S := 0;
    while Q_odd mod 2 eq 0 do
        Q_odd := Q_odd div 2;
        S +:= 1;
    end while;

    exp_leg := (p - 1) div 2;
    if S eq 1 then
        exp_sqrt := (p + 1) div 4;
        exp_sr   := (p - 3) div 4;
        _, sqrt_mZ := IsSquare(-Z_fp);
        c3 := Fp!1; c7 := Fp!1;
        roots2 := [Fp!1, Fp!1, Fp!1];
    else
        assert S eq 4;
        exp_sqrt := (Q_odd - 1) div 2;
        exp_sr   := (Q_odd - 1) div 2;
        sqrt_mZ  := Fp!0;
        c3 := Z_fp^Q_odd;
        c7 := Z_fp^((Q_odd + 1) div 2);
        roots2 := [c3, c3^2, c3^4];
        assert (roots2[3]^2) eq Fp!(-1);
    end if;

    JacToE := function(XW, YW, ZW)
        if ZW eq Fp!0 then return E!0; end if;
        invZ := ZW^-1;
        return E![XW * invZ^2, YW * invZ^3];
    end function;

    RcbToE := function(XR, YR, ZR)
        if ZR eq Fp!0 then return E!0; end if;
        invZ := ZR^-1;
        return E![XR * invZ, YR * invZ];
    end function;

    /*--- PART A: ALGEBRAIC VERIFICATION (N_TESTS LIVE POINTS) ---*/
    printf "[A] Running %o live-point algebraic verification checks...\n", n_tests;

    for idx := 1 to n_tests do
        u0 := Random(Fp);
        t0 := Random(Fp);
        u1 := Random(Fp);

        N_e, D_e, W_e := Projective_SwiftEC(u0, t0, c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, true);
        N_j, D_j, W_j := Projective_SwiftEC(u0, t0, c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, false);
        assert (N_e eq N_j) and (D_e eq D_j) and (W_e eq W_j);

        P_sw := E![N_e / D_e, W_e / (D_e^2)];

        // Theorem 1 & Proposition 1
        XJ, YJ, ZJ := SwiftEC_To_J1(N_e, D_e, W_e, c_fp, Fp);
        assert Fp!3 * YJ^2 * ZJ^2 eq -XJ^4 - Fp!6 * XJ^2 * ZJ^2 + Fp!3 * ZJ^4;
        XW_rt, YW_rt, ZW_rt := J1_To_E_Jac(XJ, YJ, ZJ, c12_fp, Fp);
        assert JacToE(XW_rt, YW_rt, ZW_rt) eq P_sw;

        // Propositions 2 & 3
        XJ2, YJ2, ZJ2 := J1_Dbl(XJ, YJ, ZJ);
        XW2, YW2, ZW2 := J1_To_E_Jac(XJ2, YJ2, ZJ2, c12_fp, Fp);
        assert JacToE(XW2, YW2, ZW2) eq 2 * P_sw;

        XJ2u, YJ2u, ZJ2u := J1_Add(XJ, YJ, ZJ, XJ, YJ, ZJ);
        XW2u, YW2u, ZW2u := J1_To_E_Jac(XJ2u, YJ2u, ZJ2u, c12_fp, Fp);
        assert JacToE(XW2u, YW2u, ZW2u) eq 2 * P_sw;

        XJ3, YJ3, ZJ3 := J1_Add(XJ2, YJ2, ZJ2, XJ, YJ, ZJ);
        XW3, YW3, ZW3 := J1_To_E_Jac(XJ3, YJ3, ZJ3, c12_fp, Fp);
        assert JacToE(XW3, YW3, ZW3) eq 3 * P_sw;

        XJi, YJi, ZJi := J1_Add(XJ, YJ, ZJ, Fp!0, Fp!1, Fp!1);
        XWi, YWi, ZWi := J1_To_E_Jac(XJi, YJi, ZJi, c12_fp, Fp);
        assert JacToE(XWi, YWi, ZWi) eq P_sw;

        // Pipeline 3: Fused SwiftEC + J_{-1,-1/3} FCC
        if is_479 then
            CX, CY, CZ := FCC_J1_479(XJ, YJ, ZJ);
        else
            CX, CY, CZ := FCC_J1_539(XJ, YJ, ZJ);
        end if;
        EWX, EWY, EWZ := J1_To_E_Jac(CX, CY, CZ, c12_fp, Fp);
        P_out_J1 := JacToE(EWX, EWY, EWZ);
        assert P_out_J1 eq (z_seed - 1) * P_sw;
        assert q * P_out_J1 eq E!0;

        // Pipeline 2: Direct SwiftEC + Complete RCB Weierstrass FCC
        XR := N_e * D_e; YR := W_e; ZR := D_e^2;
        if is_479 then
            RX, RY, RZ := FCC_RCB_479(XR, YR, ZR);
        else
            RX, RY, RZ := FCC_RCB_539(XR, YR, ZR);
        end if;
        P_out_RCB := RcbToE(RX, RY, RZ);
        assert P_out_RCB eq P_out_J1;
        assert q * P_out_RCB eq E!0;

        // Pipeline 1: RFC 9380 (2x SSWU + J_{-3,3} Add + FCC + Fused 2-Isog Return)
        A1, B1, C1 := SSWU_To_J3(u0, Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        A2, B2, C2 := SSWU_To_J3(u1, Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        AS, BS, CS := J3_Add(A1, B1, C1, A2, B2, C2);
        if is_479 then
            FCX, FCY, FCZ := FCC_J3_479(AS, BS, CS);
        else
            FCX, FCY, FCZ := FCC_J3_539(AS, BS, CS);
        end if;
        IX, IY, IZ := J3_To_E_Fused_Jac(FCX, FCY, FCZ, Fp);
        P_out_RFC := JacToE(IX, IY, IZ);
        assert q * P_out_RFC eq E!0;
    end for;
    printf "    >> ALL %o/%o live-point assertions PASSED across all 3 pipelines!\n", n_tests, n_tests;

    /*--- PART B: CONSTANT-TIME CYCLE-COUNT BENCHMARKS ---*/
    printf "[B] Benchmarking %o iterations (cycles scaled at %o GHz)...\n", iters, cpu_ghz;

    POOL := 256;
    u0_pool := [Random(Fp) : i in [1..POOL]];
    u1_pool := [Random(Fp) : i in [1..POOL]];
    t0_pool := [Random(Fp) : i in [1..POOL]];

    J1_X := []; J1_Y := []; J1_Z := [];
    RC_X := []; RC_Y := []; RC_Z := [];
    J3_X := []; J3_Y := []; J3_Z := [];
    for i := 1 to POOL do
        N, D, W := Projective_SwiftEC(u0_pool[i], t0_pool[i], c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, false);
        xj, yj, zj := SwiftEC_To_J1(N, D, W, c_fp, Fp);
        Append(~J1_X, xj); Append(~J1_Y, yj); Append(~J1_Z, zj);
        Append(~RC_X, N * D); Append(~RC_Y, W); Append(~RC_Z, D^2);
        a1, b1, c1 := SSWU_To_J3(u0_pool[i], Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        a2, b2, c2 := SSWU_To_J3(u1_pool[i], Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        as, bs, cs := J3_Add(a1, b1, c1, a2, b2, c2);
        Append(~J3_X, as); Append(~J3_Y, bs); Append(~J3_Z, cs);
    end for;

    sink := Fp!0;
    ToCyc := function(dt)
        return Round((dt / iters) * cpu_ghz * 10^9);
    end function;

    // 1a. RFC 9380 Map (2x SSWU + J_{-3,3} Add)
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        a1, b1, c1 := SSWU_To_J3(u0_pool[idx], Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        a2, b2, c2 := SSWU_To_J3(u1_pool[idx], Z_fp, S, exp_sr, sqrt_mZ, c3, c7, roots2, Fp);
        as, bs, cs := J3_Add(a1, b1, c1, a2, b2, c2);
        sink +:= as;
    end for;
    dt_rfc_map := Cputime(tm);

    // 1b. RFC 9380 FCC (J_{-3,3} FCC + Fused 2-Isogeny Return)
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        if is_479 then
            fx, fy, fz := FCC_J3_479(J3_X[idx], J3_Y[idx], J3_Z[idx]);
        else
            fx, fy, fz := FCC_J3_539(J3_X[idx], J3_Y[idx], J3_Z[idx]);
        end if;
        ix, iy, iz := J3_To_E_Fused_Jac(fx, fy, fz, Fp);
        sink +:= ix;
    end for;
    dt_rfc_fcc := Cputime(tm);

    // 2a. SwiftEC Map (Euler pure-Fp Legendre)
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        N, D, W := Projective_SwiftEC(u0_pool[idx], t0_pool[idx], c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, true);
        sink +:= N + W;
    end for;
    dt_sw_euler := Cputime(tm);

    // 2b. SwiftEC Map (Native JacobiSymbol / C-Rust safegcd model)
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        N, D, W := Projective_SwiftEC(u0_pool[idx], t0_pool[idx], c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, false);
        sink +:= N + W;
    end for;
    dt_sw_jac := Cputime(tm);

    // 2c. Direct SwiftEC + Complete RCB Weierstrass FCC
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        if is_479 then
            rx, ry, rz := FCC_RCB_479(RC_X[idx], RC_Y[idx], RC_Z[idx]);
        else
            rx, ry, rz := FCC_RCB_539(RC_X[idx], RC_Y[idx], RC_Z[idx]);
        end if;
        sink +:= rx;
    end for;
    dt_rcb_fcc := Cputime(tm);

    // 3. Fused Lift + J_{-1,-1/3} FCC + Jacobian Return (Ours)
    tm := Cputime();
    for i := 1 to iters do
        idx := ((i - 1) mod POOL) + 1;
        if is_479 then
            cx, cy, cz := FCC_J1_479(J1_X[idx], J1_Y[idx], J1_Z[idx]);
        else
            cx, cy, cz := FCC_J1_539(J1_X[idx], J1_Y[idx], J1_Z[idx]);
        end if;
        ewx, ewy, ewz := J1_To_E_Jac(cx, cy, cz, c12_fp, Fp);
        sink +:= ewx;
    end for;
    dt_j1_fcc := Cputime(tm);

    // Measure fused lift overhead alone (3M + 3S + 1C)
    N_s, D_s, W_s := Projective_SwiftEC(u0_pool[1], t0_pool[1], c_fp, S, exp_leg, exp_sqrt, roots2, Fp, p, false);
    tm := Cputime();
    for i := 1 to iters do
        xj, yj, zj := SwiftEC_To_J1(N_s, D_s, W_s, c_fp, Fp);
        sink +:= xj;
    end for;
    dt_lift := Cputime(tm);

    c_rfc_map := ToCyc(dt_rfc_map);
    c_rfc_fcc := ToCyc(dt_rfc_fcc);
    c_rfc_tot := c_rfc_map + c_rfc_fcc;

    c_sw_eul  := ToCyc(dt_sw_euler);
    c_sw_jac  := ToCyc(dt_sw_jac);
    c_lift    := ToCyc(dt_lift);
    c_rcb_fcc := ToCyc(dt_rcb_fcc);
    c_j1_fcc  := ToCyc(dt_j1_fcc);

    c_rcb_tot_jac := c_sw_jac + c_rcb_fcc;
    c_j1_tot_jac  := c_sw_jac + c_lift + c_j1_fcc;

    c_rcb_tot_eul := c_sw_eul + c_rcb_fcc;
    c_j1_tot_eul  := c_sw_eul + c_lift + c_j1_fcc;

    R4 := RealField(4);
    printf "\n--- Results for %o (Table 2 format, Cycles per Hash-to-Curve) ---\n", name;
    printf "  [1] RFC 9380 (2xSSWU + J_-3,3 + 2-Isog):\n";
    printf "      Map = %o | FCC+Ret = %o | Total = %o\n", c_rfc_map, c_rfc_fcc, c_rfc_tot;
    printf "  [2] Direct SwiftEC + RCB Weierstrass FCC:\n";
    printf "      (JacobiSym/safegcd) Map = %o | FCC = %o | Total = %o\n", c_sw_jac, c_rcb_fcc, c_rcb_tot_jac;
    printf "      (Euler pure-Fp)     Map = %o | FCC = %o | Total = %o\n", c_sw_eul, c_rcb_fcc, c_rcb_tot_eul;
    printf "  [3] Fused SwiftEC + J_{-1,-1/3} FCC (Ours; lift = %o cyc):\n", c_lift;
    printf "      (JacobiSym/safegcd) Map = %o | FCC+Ret = %o | Total = %o\n", c_sw_jac + c_lift, c_j1_fcc, c_j1_tot_jac;
    printf "      (Euler pure-Fp)     Map = %o | FCC+Ret = %o | Total = %o\n", c_sw_eul + c_lift, c_j1_fcc, c_j1_tot_eul;

    printf "\n  Speedups of [3] Ours (JacobiSym/safegcd model):\n";
    printf "      vs RFC 9380 Total : %ox\n", R4!(c_rfc_tot / Max(1, c_j1_tot_jac));
    printf "      vs SwiftEC+RCB Tot: %ox (FCC alone: %ox)\n",
           R4!(c_rcb_tot_jac / Max(1, c_j1_tot_jac)), R4!(c_rcb_fcc / Max(1, c_j1_fcc));
    if sink eq Fp!(-999999999) then print "sink"; end if;
end procedure;

/*-----------------------------------------------------------------------------
  7. Execute Suites for BLS12-479+ and BLS12-539+
-----------------------------------------------------------------------------*/

// BLS12-479+ (~160-bit security, p = 3 mod 4, Z_SSWU = -9)
z479 := 0x10000000000000000106B;
p479 := 1040582850105330743815570414239668597581975900197275493095847470017583224665441180782578049215009464174278151947833029365685675660572997417552727;
q479 := 2135987035920910082424725939022606311951813826328944970011055391196968409943322276941101673173241;
h479 := 487167212443634306071281548434774787746726967628;

RunCurveSuite("BLS12-479+", z479, p479, q479, h479, -9, true, N_TESTS, ITERS, CPU_GHZ);

// BLS12-539+ (~192-bit security, p = 1 mod 4 with v2(p-1) = 4, Z_SSWU = 5)
z539 := 0x400000000000000000032F1;
p539 := 0x5555555555555555556ECDAAAAAAAAAAAAAAADD592341AAAAAAAAAAAE073DA2A83AD55555557570E89126C2FE055555F8E3EF3F9BFCF3E52EAC05D13300080094535DF1;
q539 := 2348542582773833227889579559074585135706986693842114542365887958205046357838972976018537621768903971344370401;
h539 := 510831846955296286119459770875511248778769497171135232;

RunCurveSuite("BLS12-539+", z539, p539, q539, h539, 5, false, N_TESTS, ITERS, CPU_GHZ);
