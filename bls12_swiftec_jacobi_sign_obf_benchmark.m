/* ============================================================================
   bls12_swiftec_jacobi_sign_obf_benchmark.m
   Local Cycle-Accurate Verification & Thermally Interleaved CT Benchmark for
   the Completely Isogeny-Free Covert BLS Signing Pipeline on E: y^2 = x^3 + 1
   (~= J_{-1,-1/3}):
     CT(SwiftEC + BLS-Signing + Cofactor Blinding + Elligator Squared on E)
   with Receiver Deobfuscation on J_{-1,-1/3} -> Jacobian E (0 exit invs).

   Anti-drift design:
     - CPU warm-up before Phase 2 timing.
     - 20-round palindromic (forward/reverse) block interleaving across all
       14 benchmarked stages so every kernel shares the exact same thermal
       and Turbo Boost profile.

   Compatible with Magma V2.29-6 and V2.30-1.
   Run locally: magma bls12_swiftec_jacobi_sign_obf_benchmark.m
   ============================================================================ */

SetSeed(20261223);

// --- Configuration ---
// Quick sanity check (~1.5 min):  N_ROUNDS=10, SHORT=5000,  LADDER=1000,  OBF=2000
// Paper-grade run   (~12-15 min): N_ROUNDS=20, SHORT=50000, LADDER=10000, OBF=20000

N_VERIFY       := 50;
N_ROUNDS       := 20;
N_BENCH_SHORT  := 50000; //200;
N_BENCH_LADDER := 10000; //40;
N_BENCH_OBF    := 20000; //100;

N_ROUNDS := Gcd(Gcd(N_ROUNDS, N_BENCH_SHORT), Gcd(N_BENCH_LADDER, N_BENCH_OBF));
N_WARMUP := Min(400, N_BENCH_LADDER);
assert N_BENCH_OBF    mod N_ROUNDS eq 0;

// ============================================================================
// 1. Constant-Time Field Helpers & Square Roots
// ============================================================================

function CT_Select(cond, a, b)
    return b + cond * (a - b);
end function;

function CT_Sqrt_479(g, exp479)
    return g^exp479;
end function;

function CT_Sqrt_539(g, Fp, m_odd, c1, c2, c4)
    u0 := g^((m_odd - 1) div 2);
    r  := g * u0;
    b  := r * u0;

    b2 := b^2;
    b4 := b2^2;
    cond1 := (b4 ne Fp!1) select Fp!1 else Fp!0;
    r := r + cond1 * (r * c1 - r);
    b := b + cond1 * (b * c2 - b);

    b2 := b^2;
    cond2 := (b2 ne Fp!1) select Fp!1 else Fp!0;
    r := r + cond2 * (r * c2 - r);
    b := b + cond2 * (b * c4 - b);

    cond3 := (b ne Fp!1) select Fp!1 else Fp!0;
    r := r + cond3 * (r * c4 - r);
    return r;
end function;

function CT_Sqrt(g, is_539, Fp, exp479, m_odd, c1, c2, c4)
    if is_539 then
        return CT_Sqrt_539(g, Fp, m_odd, c1, c2, c4);
    else
        return CT_Sqrt_479(g, exp479);
    end if;
end function;

// ============================================================================
// 2. Projective SwiftEC on E: y^2 = x^3 + 1 (b = 1, 0 inversions)
// ============================================================================

function SwiftEC_Proj(u_in, t_in, Fp, p, c, is_539, exp479, m_odd, c1, c2, c4)
    one := Fp!1;
    u := (u_in eq 0) select one else u_in;
    t := (t_in eq 0) select one else t_in;

    u2 := u^2;
    u3 := u2 * u;
    t2 := t^2;
    ny0 := u3 + one + t2;
    if ny0 eq 0 then
        t := t + t;
        t2 := t2 + t2;
        t2 := t2 + t2;
    end if;

    u3p1 := u3 + one;
    NX := u3p1 - t2;
    NY := u3p1 + t2;

    cNX := c * NX;
    N1 := -u * (NY + cNX);
    N2 := -u * (NY - cNX);
    D1 := NY + NY;

    u2t2 := u2 * t2;
    D3 := u2t2 + u2t2 + u2t2;
    N3 := u * D3 - NY^2;

    D1_3 := D1^3;
    g1 := D1 * (N1^3 + D1_3);
    g2 := D1 * (N2^3 + D1_3);
    g3 := D3 * (N3^3 + D3^3);

    j1 := JacobiSymbol(Integers()!g1, p);
    j2 := JacobiSymbol(Integers()!g2, p);

    s1 := (j1 ne -1) select one else Fp!0;
    s2 := (j1 eq -1 and j2 ne -1) select one else Fp!0;
    s3 := one - s1 - s2;

    N := s1 * N1 + s2 * N2 + s3 * N3;
    D := s1 * D1 + s2 * D1 + s3 * D3;
    g := s1 * g1 + s2 * g2 + s3 * g3;

    W := CT_Sqrt(g, is_539, Fp, exp479, m_odd, c1, c2, c4);

    flip := ((Integers()!W mod 2) ne (Integers()!t mod 2)) select one else Fp!0;
    W := W - flip * (W + W);

    return N, D, W;
end function;

// ============================================================================
// 3. Complete RCB Weierstrass Arithmetic on E: y^2 = x^3 + 1 (a = 0, b3 = 3)
// ============================================================================

function RCB_Add(X1, Y1, Z1, X2, Y2, Z2)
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

function RCB_Dbl(X, Y, Z)
    t0 := Y^2;
    Z3 := t0 + t0;
    Z3 := Z3 + Z3;
    Z3 := Z3 + Z3;
    t1 := Y * Z;
    t2 := Z^2;
    t2 := t2 + t2 + t2;
    X3 := t2 * Z3;
    Y3 := t0 + t2;
    Z3 := t1 * Z3;
    t1 := t2 + t2;
    t2 := t1 + t2;
    t0 := t0 - t2;
    Y3 := t0 * Y3 + X3;
    t1 := X * Y;
    X3 := t0 * t1;
    X3 := X3 + X3;
    return X3, Y3, Z3;
end function;

function RCB_Lift_And_FCC_NAF(N, D, W, is_539)
    X := N * D; Y := W; Z := D^2;
    AX := X; AY := Y; AZ := Z;
    if not is_539 then
        for i := 1 to 68 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 6 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        AX, AY, AZ := RCB_Dbl(AX, AY, AZ);
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        AX, AY, AZ := RCB_Dbl(AX, AY, AZ);
    else
        nY := -Y;
        for i := 1 to 76 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, nY, Z);
        for i := 1 to 2 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, nY, Z);
        for i := 1 to 4 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := RCB_Add(AX, AY, AZ, X, nY, Z);
        for i := 1 to 4 do AX, AY, AZ := RCB_Dbl(AX, AY, AZ); end for;
    end if;
    return AX, AY, AZ;
end function;

function RCB_Ladder(PX, PY, PZ, k, n_bits, Fp)
    bits := Intseq(k, 2);
    while #bits lt n_bits do Append(~bits, 0); end while;

    R0X := Fp!0; R0Y := Fp!1; R0Z := Fp!0;
    R1X := PX;   R1Y := PY;   R1Z := PZ;

    for i := n_bits to 1 by -1 do
        b := Fp!bits[i];
        dX := b * (R0X - R1X); R0X -:= dX; R1X +:= dX;
        dY := b * (R0Y - R1Y); R0Y -:= dY; R1Y +:= dY;
        dZ := b * (R0Z - R1Z); R0Z -:= dZ; R1Z +:= dZ;

        R1X, R1Y, R1Z := RCB_Add(R0X, R0Y, R0Z, R1X, R1Y, R1Z);
        R0X, R0Y, R0Z := RCB_Dbl(R0X, R0Y, R0Z);

        dX := b * (R0X - R1X); R0X -:= dX; R1X +:= dX;
        dY := b * (R0Y - R1Y); R0Y -:= dY; R1Y +:= dY;
        dZ := b * (R0Z - R1Z); R0Z -:= dZ; R1Z +:= dZ;
    end for;
    return R0X, R0Y, R0Z;
end function;

// ============================================================================
// 4. Direct J_{-1,-1/3} Arithmetic: Lift, 2-Sylow Dbl, Universal w'-Ladder,
//    Zero-Inversion P^2 Weierstrass Exit, Unified Add, FCC, and Jacobian Return
// ============================================================================

function SwiftEC_To_J1(N, D, W, c, Fp)
    U  := N + D;
    P  := U * D;
    U2 := U^2;
    D2 := D^2;
    D2_3 := D2 + D2 + D2;

    XJ := (c * P) * W;
    YJ := P * (U2 - D2_3);
    ZJ := W^2;

    is0 := (W eq 0) select Fp!1 else Fp!0;
    XJ := CT_Select(is0, Fp!0, XJ);
    YJ := CT_Select(is0, Fp!1, YJ);
    ZJ := CT_Select(is0, Fp!1, ZJ);
    return XJ, YJ, ZJ;
end function;

function E_Aff_To_J1(xE, yE, c, Fp)
    // Lift affine (xE, yE) on E: y^2 = x^3 + 1 to homogeneous P^2 on J_{-1,-1/3}
    U  := xE + Fp!1;
    U2 := U^2;
    XJ := (c * U) * yE;
    YJ := U * (U2 - Fp!3);
    ZJ := yE^2;

    is0 := (yE eq 0) select Fp!1 else Fp!0;
    XJ := CT_Select(is0, Fp!0, XJ);
    YJ := CT_Select(is0, -Fp!1, YJ);
    ZJ := CT_Select(is0, Fp!1, ZJ);
    return XJ, YJ, ZJ;
end function;

function J1_Dbl(X1, Y1, Z1)
    // 2M + 5S + 0C homogeneous P^2 doubling on J_{-1,-1/3}
    SX  := X1^2;
    SY  := Y1^2;
    SZ  := Z1^2;
    SX2 := SX + SX;
    D   := SZ + SZ - SX2 - SY;
    T   := (X1 + Y1)^2 - SX - SY;
    X3  := T * D;
    Z3  := D^2;
    tY  := SY * (SY + SX2);
    Y3  := tY + tY - Z3;
    return X3, Y3, Z3;
end function;

function J1_Add(X1, Y1, Z1, X2, Y2, Z2)
    // 10M + 5S + 0C zero-constant unified addition on J_{-1,-1/3}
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
    X3  := (BF + BF + BF) * S1;
    T12 := B * (T1 - T2);
    Y3  := T12 + T12 + T12;
    Z3  := F^2;
    return X3, Y3, Z3;
end function;

function J1_FCC_NAF(X, Y, Z, is_539)
    AX := X; AY := Y; AZ := Z;
    if not is_539 then
        for i := 1 to 68 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 6 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        AX, AY, AZ := J1_Dbl(AX, AY, AZ);
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        AX, AY, AZ := J1_Dbl(AX, AY, AZ);
    else
        nX := -X;
        for i := 1 to 76 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, nX, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, X, Y, Z);
        for i := 1 to 2 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, nX, Y, Z);
        for i := 1 to 4 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
        AX, AY, AZ := J1_Add(AX, AY, AZ, nX, Y, Z);
        for i := 1 to 4 do AX, AY, AZ := J1_Dbl(AX, AY, AZ); end for;
    end if;
    return AX, AY, AZ;
end function;

function J1_To_E_Jac(XJ, YJ, ZJ, c12, Fp)
    // 2M + 1S + 1C zero-inversion return J_{-1,-1/3} -> Jacobian E
    SX  := XJ^2;
    A   := ZJ * (ZJ + YJ);
    A3  := A + A + A;
    tX  := SX - A3;
    XW  := tX + tX;
    YW  := (c12 * ZJ) * (SX - A);
    ZW  := XJ + XJ;

    is0 := (XJ eq 0) select Fp!1 else Fp!0;
    XW  := CT_Select(is0, Fp!1, XW);
    YW  := CT_Select(is0, Fp!1, YW);
    ZW  := CT_Select(is0, Fp!0, ZW);
    return XW, YW, ZW;
end function;

function J1_Lift_2Sylow_Norm(N, D, W, c, s, e2, Fp)
    XJ, YJ, ZJ := SwiftEC_To_J1(N, D, W, c, Fp);
    for i := 1 to e2 do
        XJ, YJ, ZJ := J1_Dbl(XJ, YJ, ZJ);
    end for;
    invZ := 1 / ZJ;
    x0   := XJ * invZ;
    y0   := YJ * invZ;
    return x0, y0, y0^2, s * x0^2;
end function;

function J1_Wp_DAdd(W1, Z1, W2, Z2, wp0)
    M1 := (W1 + Z1) * (W2 - Z2);
    M2 := (W1 - Z1) * (W2 + Z2);
    dM := M2 - M1;
    sM := M2 + M1;
    W3 := dM^2;
    Z3 := wp0 * sM^2;
    return W3, Z3;
end function;

function J1_Wp_Dbl(W1, Z1, c)
    U   := W1^2;
    V   := Z1^2;
    R   := (W1 + Z1)^2 - U - V;
    dVU := V - U;
    Z3  := dVU^2;
    R2  := R + R;
    W3  := R2 * (U + V - c * R);
    return W3, Z3;
end function;

function J1_Wp_Ladder(wp0, k, n_bits, c, Fp, use_rand, lam0, lam1)
    bits := Intseq(k, 2);
    while #bits lt n_bits do Append(~bits, 0); end while;

    if use_rand then
        W0 := Fp!0;        Z0 := lam0;
        W1 := lam1 * wp0;  Z1 := lam1;
    else
        W0 := Fp!0; Z0 := Fp!1;
        W1 := wp0;  Z1 := Fp!1;
    end if;

    for i := n_bits to 1 by -1 do
        b := Fp!bits[i];
        dW := b * (W0 - W1); W0 -:= dW; W1 +:= dW;
        dZ := b * (Z0 - Z1); Z0 -:= dZ; Z1 +:= dZ;

        W1, Z1 := J1_Wp_DAdd(W0, Z0, W1, Z1, wp0);
        W0, Z0 := J1_Wp_Dbl(W0, Z0, c);

        dW := b * (W0 - W1); W0 -:= dW; W1 +:= dW;
        dZ := b * (Z0 - Z1); Z0 -:= dZ; Z1 +:= dZ;
    end for;
    return W0, Z0, W1, Z1;
end function;

function J1_Wp_Exit_P2(Wk, Zk, Wk1, Zk1, x0, y0, y0_sq, wp0, c, Fp)
    W2  := Wk^2;
    Z2  := Zk^2;
    WZ  := Wk * Zk;
    WZ2 := WZ + WZ;
    WpZ := W2 + Z2;

    A_num := WZ2 + c * WpZ;
    ta    := Zk - Wk * wp0;
    Nt    := Wk1 * ta^2 - Zk1 * (WZ * y0_sq + wp0 * (WpZ - c * WZ2));
    B0    := Nt * (W2 - Z2);
    B_num := B0 + B0 + B0;

    K  := (x0 + x0) * y0 * Zk1;
    T  := (K + K) * WZ;
    XP := T * A_num;
    YP := B_num;
    ZP := T * WZ;
    ZP := ZP + ZP;
    ZP := ZP + ZP;

    is0 := (ZP eq 0) select Fp!1 else Fp!0;
    XP := CT_Select(is0, Fp!0, XP);
    YP := CT_Select(is0, Fp!1, YP);
    ZP := CT_Select(is0, Fp!0, ZP);
    return XP, YP, ZP;
end function;

function J1_Sign_Stage(x0, y0, y0_sq, wp0, k_run, k_bits, c, Fp, use_rand, lam0, lam1)
    Wk, Zk, Wk1, Zk1 := J1_Wp_Ladder(wp0, k_run, k_bits, c, Fp, use_rand, lam0, lam1);
    return J1_Wp_Exit_P2(Wk, Zk, Wk1, Zk1, x0, y0, y0_sq, wp0, c, Fp);
end function;

function J1_Blind_2Gen_Stage(H1_xJ, H1_yJ, H1_yJ_sq, H1_wp0, r1p, n1_bits,
                             H2_xJ, H2_yJ, H2_yJ_sq, H2_wp0, r2p, n2_bits, c, Fp)
    W1k, Z1k, W1k1, Z1k1 := J1_Wp_Ladder(H1_wp0, r1p, n1_bits, c, Fp, false, Fp!1, Fp!1);
    C1X, C1Y, C1Z := J1_Wp_Exit_P2(W1k, Z1k, W1k1, Z1k1, H1_xJ, H1_yJ, H1_yJ_sq, H1_wp0, c, Fp);
    W2k, Z2k, W2k1, Z2k1 := J1_Wp_Ladder(H2_wp0, r2p, n2_bits, c, Fp, false, Fp!1, Fp!1);
    C2X, C2Y, C2Z := J1_Wp_Exit_P2(W2k, Z2k, W2k1, Z2k1, H2_xJ, H2_yJ, H2_yJ_sq, H2_wp0, c, Fp);
    return C1X, C1Y, C1Z, C2X, C2Y, C2Z;
end function;

// ============================================================================
// 5. Branchless P^2 2-Sylow Lookup & Assembly on E (Strictly 1 Inversion)
// ============================================================================

function CT_Lookup_P2(TabX, TabY, TabZ, idx, Fp)
    rx := Fp!0; ry := Fp!0; rz := Fp!0;
    for j := 0 to #TabX - 1 do
        m := (idx eq j) select Fp!1 else Fp!0;
        rx +:= m * TabX[j+1];
        ry +:= m * TabY[j+1];
        rz +:= m * TabZ[j+1];
    end for;
    return rx, ry, rz;
end function;

// ============================================================================
// 6. Direct Elligator 2 & Elligator Squared on E (X = x + 1: y^2 = X^3 - 3X^2 + 3X)
// ============================================================================

function El2_Map_E(u_in, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4)
    one   := Fp!1;
    three := Fp!3;
    u     := u_in;
    u2    := u^2;
    zu2   := zeta * u2;
    D     := one + zu2;
    if D eq 0 then
        u   := Fp!2;
        u2  := Fp!4;
        zu2 := zeta * u2;
        D   := one + zu2;
    end if;

    invD := 1 / D;
    v    := three * invD;
    v2   := v^2;
    v3   := v + v + v;
    g1   := v * (v2 - v3 + three);

    j1   := JacobiSymbol(Integers()!g1, p);
    cond := (j1 eq -1) select one else Fp!0;

    X2 := three - v;
    g2 := zu2 * g1;

    X := CT_Select(cond, X2, v);
    g := CT_Select(cond, g2, g1);

    y := CT_Sqrt(g, is_539, Fp, exp479, m_odd, c1, c2, c4);
    want_odd := (j1 eq -1) select 1 else 0;
    flip := ((Integers()!y mod 2) ne want_odd) select one else Fp!0;
    y := y - flip * (y + y);

    return X - one, y;
end function;

function El2_Inv_E(x_D, y_D, zeta, sign_bit, Fp, p, is_539, exp479, m_odd, c1, c2, c4)
    one   := Fp!1;
    three := Fp!3;
    XD    := x_D + one;
    if XD eq 0 or XD eq three or y_D eq 0 then
        return false, Fp!0;
    end if;
    Xm3 := XD - three;
    T   := -XD * Xm3;
    if JacobiSymbol(Integers()!T, p) ne -1 then
        return false, Fp!0;
    end if;
    w_sq   := zeta * T;
    r      := CT_Sqrt(w_sq, is_539, Fp, exp479, m_odd, c1, c2, c4);
    is_odd := ((Integers()!y_D mod 2) eq 1) select one else Fp!0;
    base_d := CT_Select(is_odd, Xm3, XD);
    v      := r / (zeta * base_d);
    if sign_bit eq 1 then
        v := -v;
    end if;
    return true, v;
end function;

function ElligatorSquared_Encode_E(Bx, By, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4)
    trials := 0;
    while true do
        trials +:= 1;
        u := Random(Fp);
        ux, uy := El2_Map_E(u, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        if ux eq Bx then continue; end if;
        lam := (-uy - By) / (ux - Bx);
        Dx  := lam^2 - Bx - ux;
        Dy  := lam * (Bx - Dx) - By;
        sbit := Random(0, 1);
        ok, v := El2_Inv_E(Dx, Dy, zeta, sbit, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        if ok then
            return u, v, trials;
        end if;
    end while;
end function;

// ============================================================================
// 7. Isogeny-Free Receiver Deobfuscation on J_{-1,-1/3} -> Jacobian E (0 exit invs)
// ============================================================================

function Receiver_Deobf_J1(u, v, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4)
    ux, uy := El2_Map_E(u, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
    vx, vy := El2_Map_E(v, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
    X1, Y1, Z1 := E_Aff_To_J1(ux, uy, c, Fp);
    X2, Y2, Z2 := E_Aff_To_J1(vx, vy, c, Fp);
    SX, SY, SZ := J1_Add(X1, Y1, Z1, X2, Y2, Z2);
    FX, FY, FZ := J1_FCC_NAF(SX, SY, SZ, is_539);
    return J1_To_E_Jac(FX, FY, FZ, c12, Fp);
end function;

// ============================================================================
// 8. Main Per-Curve Setup, Verification, and Interleaved Benchmark Driver
// ============================================================================

procedure RunCurve(name, z, is_539)
    printf "\n==============================================================================\n";
    printf "  %o  [Isogeny-Free on E ~= J_{-1,-1/3}]  (Rounds=%o | S=%o, L=%o, O=%o)\n",
           name, N_ROUNDS, N_BENCH_SHORT, N_BENCH_LADDER, N_BENCH_OBF;
    printf "==============================================================================\n";

    q  := z^4 - z^2 + 1;
    h1 := (z - 1)^2 div 3;
    p  := h1 * q + z;
    assert IsPrime(p) and IsPrime(q);

    Fp := GF(p);
    E  := EllipticCurve([Fp!0, Fp!1]);

    c   := Sqrt(Fp!(-3));
    c12 := Fp!12 * c;
    s   := 1 / c;

    if not is_539 then
        exp479 := (p + 1) div 4;
        m_odd := 1; c1 := Fp!1; c2 := Fp!1; c4 := Fp!1;
        zeta := Fp!(-1);
        assert not IsSquare(zeta);
        e2 := 1;
    else
        exp479 := 1;
        assert Valuation(p - 1, 2) eq 4;
        m_odd := (p - 1) div 16;
        z_int := 2;
        while IsSquare(Fp!z_int) do z_int +:= 1; end while;
        zeta := Fp!z_int;
        c1 := zeta^m_odd;
        c2 := c1^2;
        c4 := c2^2;
        assert c4^2 eq Fp!(-1);
        e2 := 4;
    end if;

    n1 := (z - 1) div (2^e2);
    n2 := (z - 1) div (3 * 2^e2);
    h_odd := n1 * n2;
    assert h_odd * 2^(2*e2) eq h1;
    assert IsOdd(n1) and IsOdd(n2);

    q_bits  := #Intseq(q, 2);
    n1_bits := #Intseq(n1, 2);
    n2_bits := #Intseq(n2, 2);
    printf "  p: %o bits (p mod 12 = %o), q: %o bits, v3(z-1) = %o\n",
           #Intseq(p, 2), p mod 12, q_bits, Valuation(z - 1, 3);
    printf "  Odd cofactor: n1 (%o bits) x n2 (%o bits) = %o bits; 2-Sylow order = %o\n",
           n1_bits, n2_bits, n1_bits + n2_bits, 2^(2*e2);

    // --- Independent generators H1, H2 of E[h_odd] ---
    fac_n1 := [f[1] : f in Factorization(n1)];
    fac_n2 := [f[1] : f in Factorization(n2)];

    repeat
        H1 := (2^e2 * q) * Random(E);
    until H1 ne E!0 and &and[(n1 div ell) * H1 ne E!0 : ell in fac_n1];
    assert n1 * H1 eq E!0;

    repeat
        H2 := (2^e2 * q) * Random(E);
        ok := (H2 ne E!0) and (n2 * H2 eq E!0)
              and &and[(n2 div ell) * H2 ne E!0 : ell in fac_n2];
        if ok then
            wp := WeilPairing(3 * H1, H2, n2);
            ok := &and[wp^(n2 div ell) ne Fp!1 : ell in fac_n2];
        end if;
    until ok;
    assert n2 * H2 eq E!0;

    H1_xE := H1[1]; H1_yE := H1[2];
    H2_xE := H2[1]; H2_yE := H2[2];

    H1_xJ := c * (H1_xE + 1) / H1_yE;
    H1_yJ := ((H1_xE + 1)^2 - 3) / (H1_xE^2 - H1_xE + 1);
    H1_yJ_sq := H1_yJ^2;
    H1_wp0   := s * H1_xJ^2;

    H2_xJ := c * (H2_xE + 1) / H2_yE;
    H2_yJ := ((H2_xE + 1)^2 - 3) / (H2_xE^2 - H2_xE + 1);
    H2_yJ_sq := H2_yJ^2;
    H2_wp0   := s * H2_xJ^2;

    // --- 2-Sylow lookup table(s) directly in homogeneous P^2 on E ---
    if not is_539 then
        // E[2] ~= Z/2Z x Z/2Z: explicit 4 points in P^2
        r_plus  := (Fp!1 + c) / Fp!2;
        r_minus := (Fp!1 - c) / Fp!2;
        assert 2 * E![-Fp!1, Fp!0] eq E!0;
        assert 2 * E![r_plus, Fp!0] eq E!0;
        assert 2 * E![r_minus, Fp!0] eq E!0;
        d1 := 4; d2 := 1;
        T1X := [Fp!0, -Fp!1, r_plus, r_minus];
        T1Y := [Fp!1,  Fp!0, Fp!0,   Fp!0];
        T1Z := [Fp!0,  Fp!1, Fp!1,   Fp!1];
        T2X := [Fp!0]; T2Y := [Fp!1]; T2Z := [Fp!0];
        printf "  E[2^inf] = (Z/2Z)^2 (1 P^2 CT lookup of size 4, 0 extra invs)\n";
    else
        // E[16] ~= Z/16Z x Z/16Z: two 16-entry P^2 tables
        d1 := 16; d2 := 16;
        repeat
            S1 := (q * h_odd) * Random(E);
        until S1 ne E!0 and 8 * S1 ne E!0;
        assert 16 * S1 eq E!0;
        repeat
            S2 := (q * h_odd) * Random(E);
            ok := (S2 ne E!0) and (8 * S2 ne E!0);
            if ok then
                wp2 := WeilPairing(S1, S2, 16);
                ok := (wp2^8 ne Fp!1);
            end if;
        until ok;
        assert 16 * S2 eq E!0;
        T1X := [Fp!0]; T1Y := [Fp!1]; T1Z := [Fp!0];
        for j := 1 to 15 do
            Pt := j * S1;
            Append(~T1X, Pt[1]); Append(~T1Y, Pt[2]); Append(~T1Z, Fp!1);
        end for;
        T2X := [Fp!0]; T2Y := [Fp!1]; T2Z := [Fp!0];
        for j := 1 to 15 do
            Pt := j * S2;
            Append(~T2X, Pt[1]); Append(~T2Y, Pt[2]); Append(~T2Z, Fp!1);
        end for;
        printf "  E[2^inf] = (Z/16Z)^2 (2 P^2 CT lookups: 16 + 16, 0 extra invs)\n";
    end if;

    // Scalar adjustment inverses (no factor of 2 from dual isogeny!)
    inv_z1_q   := InverseMod(z - 1, q);
    inv_2ep1_q := InverseMod(2^(e2 + 1), q);
    inv_2_n1   := InverseMod(2, n1);
    inv_2_n2   := InverseMod(2, n2);

    function Asm_Naive_E(SX, SY, SZ, CX, CY, CZ)
        // [q]R already uniformly covers all of E[h_1] (odd + 2-Sylow)
        BX, BY, BZ := RCB_Add(SX, SY, SZ, CX, CY, CZ);
        invZ := 1 / BZ;
        return BX * invZ, BY * invZ;
    end function;

    function Asm_2Gen_2S_E(SX, SY, SZ, C1X, C1Y, C1Z, C2X, C2Y, C2Z, idx1, idx2)
        // Complete P^2 assembly + 2-Sylow lookup + single normalization (1 inv total)
        BX, BY, BZ := RCB_Add(SX, SY, SZ, C1X, C1Y, C1Z);
        BX, BY, BZ := RCB_Add(BX, BY, BZ, C2X, C2Y, C2Z);
        S1X, S1Y, S1Z := CT_Lookup_P2(T1X, T1Y, T1Z, idx1, Fp);
        BX, BY, BZ := RCB_Add(BX, BY, BZ, S1X, S1Y, S1Z);
        if d2 gt 1 then
            S2X, S2Y, S2Z := CT_Lookup_P2(T2X, T2Y, T2Z, idx2, Fp);
            BX, BY, BZ := RCB_Add(BX, BY, BZ, S2X, S2Y, S2Z);
        end if;
        invZ := 1 / BZ;
        return BX * invZ, BY * invZ;
    end function;

    // ========================================================================
    // Phase 1: 50/50 Live-Point End-to-End Verification (All 4 Pipelines)
    // ========================================================================
    printf "  Running %o end-to-end live-point assertions...\n", N_VERIFY;
    for t_i := 1 to N_VERIFY do
        u0 := Random(Fp); t0 := Random(Fp);
        sk := Random(1, q - 1);
        r1 := Random(0, n1 - 1);
        r2 := Random(0, n2 - 1);
        idx1 := Random(0, d1 - 1);
        idx2 := (d2 gt 1) select Random(0, d2 - 1) else 0;
        r_dpa := Random(1, 2^64 - 1);
        lam0 := Random(Fp); while lam0 eq 0 do lam0 := Random(Fp); end while;
        lam1 := Random(Fp); while lam1 eq 0 do lam1 := Random(Fp); end while;
        repeat Rpt := Random(E); until Rpt ne E!0 and Rpt[2] ne 0;

        N, D, W := SwiftEC_Proj(u0, t0, Fp, p, c, is_539, exp479, m_odd, c1, c2, c4);
        P_raw := E![N / D, W / D^2];
        Sigma_ref := (sk * (z - 1)) * P_raw;
        assert q * Sigma_ref eq E!0;

        // Shared RCB FCC & Sign
        FX, FY, FZ := RCB_Lift_And_FCC_NAF(N, D, W, is_539);
        k_rcb := (sk * inv_z1_q) mod q;
        SXr, SYr, SZr := RCB_Ladder(FX, FY, FZ, k_rcb, q_bits, Fp);

        // 1. Naive RCB ([q]R)
        CX, CY, CZ := RCB_Ladder(Rpt[1], Rpt[2], Fp!1, q, q_bits, Fp);
        ex1, ey1 := Asm_Naive_E(SXr, SYr, SZr, CX, CY, CZ);
        ou1, ov1, _ := ElligatorSquared_Encode_E(ex1, ey1, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        JX1, JY1, JZ1 := Receiver_Deobf_J1(ou1, ov1, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        assert E![JX1 / JZ1^2, JY1 / JZ1^3] eq Sigma_ref;

        // 2. Strong 2-Gen RCB
        C1Xr, C1Yr, C1Zr := RCB_Ladder(H1_xE, H1_yE, Fp!1, r1, n1_bits, Fp);
        C2Xr, C2Yr, C2Zr := RCB_Ladder(H2_xE, H2_yE, Fp!1, r2, n2_bits, Fp);
        ex2, ey2 := Asm_2Gen_2S_E(SXr, SYr, SZr, C1Xr, C1Yr, C1Zr, C2Xr, C2Yr, C2Zr, idx1, idx2);
        ou2, ov2, _ := ElligatorSquared_Encode_E(ex2, ey2, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        JX2, JY2, JZ2 := Receiver_Deobf_J1(ou2, ov2, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        assert E![JX2 / JZ2^2, JY2 / JZ2^3] eq Sigma_ref;

        // Shared J_{-1,-1/3} Lift + 2-Sylow + 2-Gen Blind
        x0, y0, y0_sq, wp0 := J1_Lift_2Sylow_Norm(N, D, W, c, s, e2, Fp);
        r1p := (r1 * inv_2_n1) mod n1;
        r2p := (r2 * inv_2_n2) mod n2;
        C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj := J1_Blind_2Gen_Stage(
            H1_xJ, H1_yJ, H1_yJ_sq, H1_wp0, r1p, n1_bits,
            H2_xJ, H2_yJ, H2_yJ_sq, H2_wp0, r2p, n2_bits, c, Fp);
        k_sig := (sk * inv_2ep1_q) mod q;

        // 3. Fused J_{-1,-1/3} w' (Ours)
        SXj, SYj, SZj := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_sig, q_bits, c, Fp, false, Fp!1, Fp!1);
        ex3, ey3 := Asm_2Gen_2S_E(SXj, SYj, SZj, C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj, idx1, idx2);
        ou3, ov3, _ := ElligatorSquared_Encode_E(ex3, ey3, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        JX3, JY3, JZ3 := Receiver_Deobf_J1(ou3, ov3, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        assert E![JX3 / JZ3^2, JY3 / JZ3^3] eq Sigma_ref;

        // 4. Fused J_{-1,-1/3} w' + 64-bit DPA
        k_dpa_v := k_sig + r_dpa * q;
        assert #Intseq(k_dpa_v, 2) le q_bits + 64;
        SXd, SYd, SZd := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_dpa_v, q_bits + 64,
                                       c, Fp, true, lam0, lam1);
        ex4, ey4 := Asm_2Gen_2S_E(SXd, SYd, SZd, C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj, idx1, idx2);
        ou4, ov4, _ := ElligatorSquared_Encode_E(ex4, ey4, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        JX4, JY4, JZ4 := Receiver_Deobf_J1(ou4, ov4, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
        assert E![JX4 / JZ4^2, JY4 / JZ4^3] eq Sigma_ref;
    end for;
    printf "  [PASS] All %o/%o end-to-end isogeny-free assertions passed across all 4 pipelines!\n\n",
           N_VERIFY, N_VERIFY;

    // ========================================================================
    // Phase 2: Pre-populate Inputs, Warm-Up, and 20-Round ABBA Interleaving
    // ========================================================================
    R12 := RealField(12);
    M   := R12!10^6;

    u0 := Random(Fp); t0 := Random(Fp);
    sk := Random(1, q - 1);
    r1 := Random(1, n1 - 1);
    r2 := Random(1, n2 - 1);
    idx1 := Random(1, d1 - 1);
    idx2 := (d2 gt 1) select Random(1, d2 - 1) else 0;
    r_dpa := Random(2^63, 2^64 - 1);
    lam0 := Random(Fp); while lam0 eq 0 do lam0 := Random(Fp); end while;
    lam1 := Random(Fp); while lam1 eq 0 do lam1 := Random(Fp); end while;
    repeat Rpt := Random(E); until Rpt ne E!0 and Rpt[2] ne 0;
    Rx_rand := Rpt[1]; Ry_rand := Rpt[2];

    N, D, W := SwiftEC_Proj(u0, t0, Fp, p, c, is_539, exp479, m_odd, c1, c2, c4);
    P_live_G1 := (z - 1) * E![N / D, W / D^2];
    P_ref := sk * P_live_G1;

    FX, FY, FZ := RCB_Lift_And_FCC_NAF(N, D, W, is_539);
    k_rcb := (sk * inv_z1_q) mod q;
    SXr, SYr, SZr := RCB_Ladder(FX, FY, FZ, k_rcb, q_bits, Fp);
    CX, CY, CZ    := RCB_Ladder(Rx_rand, Ry_rand, Fp!1, q, q_bits, Fp);

    x0, y0, y0_sq, wp0 := J1_Lift_2Sylow_Norm(N, D, W, c, s, e2, Fp);
    k_sig     := (sk * inv_2ep1_q) mod q;
    k_sig_dpa := k_sig + r_dpa * q;
    assert #Intseq(k_sig_dpa, 2) le q_bits + 64;

    SXj, SYj, SZj := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_sig, q_bits, c, Fp, false, Fp!1, Fp!1);
    r1p := (r1 * inv_2_n1) mod n1;
    r2p := (r2 * inv_2_n2) mod n2;
    C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj := J1_Blind_2Gen_Stage(
        H1_xJ, H1_yJ, H1_yJ_sq, H1_wp0, r1p, n1_bits,
        H2_xJ, H2_yJ, H2_yJ_sq, H2_wp0, r2p, n2_bits, c, Fp);

    ptx2, pty2 := Asm_2Gen_2S_E(SXj, SYj, SZj, C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj, idx1, idx2);
    ou_ref, ov_ref, _ := ElligatorSquared_Encode_E(ptx2, pty2, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
    JXr, JYr, JZr := Receiver_Deobf_J1(ou_ref, ov_ref, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
    assert E![JXr / JZr^2, JYr / JZr^3] eq P_ref;

    // Thermal / frequency warm-up
    for i := 1 to N_WARMUP do
        _, _, _ := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_sig, q_bits, c, Fp, false, Fp!1, Fp!1);
    end for;

    // Accumulators for all 14 stages
    acc_map          := 0;
    acc_builtin      := 0;
    acc_rcb_fcc      := 0;
    acc_rcb_sign     := 0;
    acc_rcb_blind_q  := 0;
    acc_rcb_blind_2g := 0;
    acc_j1_lift2s    := 0;
    acc_j1_sign      := 0;
    acc_j1_sign_dpa  := 0;
    acc_j1_blind_2g  := 0;
    acc_asm_naive    := 0;
    acc_asm_2gen     := 0;
    acc_obf          := 0;
    acc_recv         := 0;
    tot_trials       := 0;

    blk_short  := N_BENCH_SHORT  div N_ROUNDS;
    blk_ladder := N_BENCH_LADDER div N_ROUNDS;
    blk_obf    := N_BENCH_OBF    div N_ROUNDS;

    fwd_ord := [1..14];
    rev_ord := [15 - j : j in [1..14]];

    for rnd := 1 to N_ROUNDS do
        ord := (rnd mod 2 eq 1) select fwd_ord else rev_ord;
        for blk_id in ord do
            case blk_id:
                when 1:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _, _ := SwiftEC_Proj(u0, t0, Fp, p, c, is_539, exp479, m_odd, c1, c2, c4);
                    end for;
                    acc_map +:= ClockCycles() - c0;

                when 2:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _ := sk * P_live_G1;
                    end for;
                    acc_builtin +:= ClockCycles() - c0;

                when 3:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _, _ := RCB_Lift_And_FCC_NAF(N, D, W, is_539);
                    end for;
                    acc_rcb_fcc +:= ClockCycles() - c0;

                when 4:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _ := RCB_Ladder(FX, FY, FZ, k_rcb, q_bits, Fp);
                    end for;
                    acc_rcb_sign +:= ClockCycles() - c0;

                when 5:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _ := RCB_Ladder(Rx_rand, Ry_rand, Fp!1, q, q_bits, Fp);
                    end for;
                    acc_rcb_blind_q +:= ClockCycles() - c0;

                when 6:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _ := RCB_Ladder(H1_xE, H1_yE, Fp!1, r1, n1_bits, Fp);
                        _, _, _ := RCB_Ladder(H2_xE, H2_yE, Fp!1, r2, n2_bits, Fp);
                    end for;
                    acc_rcb_blind_2g +:= ClockCycles() - c0;

                when 7:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _, _, _ := J1_Lift_2Sylow_Norm(N, D, W, c, s, e2, Fp);
                    end for;
                    acc_j1_lift2s +:= ClockCycles() - c0;

                when 8:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _ := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_sig, q_bits, c, Fp, false, Fp!1, Fp!1);
                    end for;
                    acc_j1_sign +:= ClockCycles() - c0;

                when 9:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _ := J1_Sign_Stage(x0, y0, y0_sq, wp0, k_sig_dpa, q_bits + 64,
                                                 c, Fp, true, lam0, lam1);
                    end for;
                    acc_j1_sign_dpa +:= ClockCycles() - c0;

                when 10:
                    c0 := ClockCycles();
                    for i := 1 to blk_ladder do
                        _, _, _, _, _, _ := J1_Blind_2Gen_Stage(
                            H1_xJ, H1_yJ, H1_yJ_sq, H1_wp0, r1p, n1_bits,
                            H2_xJ, H2_yJ, H2_yJ_sq, H2_wp0, r2p, n2_bits, c, Fp);
                    end for;
                    acc_j1_blind_2g +:= ClockCycles() - c0;

                when 11:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _ := Asm_Naive_E(SXr, SYr, SZr, CX, CY, CZ);
                    end for;
                    acc_asm_naive +:= ClockCycles() - c0;

                when 12:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _ := Asm_2Gen_2S_E(SXj, SYj, SZj, C1Xj, C1Yj, C1Zj, C2Xj, C2Yj, C2Zj, idx1, idx2);
                    end for;
                    acc_asm_2gen +:= ClockCycles() - c0;

                when 13:
                    c0 := ClockCycles();
                    for i := 1 to blk_obf do
                        _, _, tr := ElligatorSquared_Encode_E(ptx2, pty2, zeta, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
                        tot_trials +:= tr;
                    end for;
                    acc_obf +:= ClockCycles() - c0;

                when 14:
                    c0 := ClockCycles();
                    for i := 1 to blk_short do
                        _, _, _ := Receiver_Deobf_J1(ou_ref, ov_ref, zeta, c, c12, Fp, p, is_539, exp479, m_odd, c1, c2, c4);
                    end for;
                    acc_recv +:= ClockCycles() - c0;
            end case;
        end for;
    end for;

    // --- Averages & Totals ---
    cyc_map          := R12!acc_map          / R12!N_BENCH_SHORT;
    cyc_builtin      := R12!acc_builtin      / R12!N_BENCH_LADDER;
    cyc_rcb_fcc      := R12!acc_rcb_fcc      / R12!N_BENCH_SHORT;
    cyc_rcb_sign     := R12!acc_rcb_sign     / R12!N_BENCH_LADDER;
    cyc_rcb_blind_q  := R12!acc_rcb_blind_q  / R12!N_BENCH_LADDER;
    cyc_rcb_blind_2g := R12!acc_rcb_blind_2g / R12!N_BENCH_LADDER;
    cyc_j1_lift2s    := R12!acc_j1_lift2s    / R12!N_BENCH_SHORT;
    cyc_j1_sign      := R12!acc_j1_sign      / R12!N_BENCH_LADDER;
    cyc_j1_sign_dpa  := R12!acc_j1_sign_dpa  / R12!N_BENCH_LADDER;
    cyc_j1_blind_2g  := R12!acc_j1_blind_2g  / R12!N_BENCH_LADDER;
    cyc_asm_naive    := R12!acc_asm_naive    / R12!N_BENCH_SHORT;
    cyc_asm_2gen     := R12!acc_asm_2gen     / R12!N_BENCH_SHORT;
    cyc_obf          := R12!acc_obf          / R12!N_BENCH_OBF;
    cyc_recv         := R12!acc_recv         / R12!N_BENCH_SHORT;
    avg_tr           := RealField(6)!tot_trials / RealField(6)!N_BENCH_OBF;

    core_naive  := cyc_rcb_fcc   + cyc_rcb_sign    + cyc_rcb_blind_q  + cyc_asm_naive;
    core_2gen   := cyc_rcb_fcc   + cyc_rcb_sign    + cyc_rcb_blind_2g + cyc_asm_2gen;
    core_j1     := cyc_j1_lift2s + cyc_j1_sign     + cyc_j1_blind_2g  + cyc_asm_2gen;
    core_j1_dpa := cyc_j1_lift2s + cyc_j1_sign_dpa + cyc_j1_blind_2g  + cyc_asm_2gen;

    e2e_naive   := cyc_map + core_naive  + cyc_obf;
    e2e_2gen    := cyc_map + core_2gen   + cyc_obf;
    e2e_j1      := cyc_map + core_j1     + cyc_obf;
    e2e_j1_dpa  := cyc_map + core_j1_dpa + cyc_obf;

    printf "  Shared SwiftEC Map:            %6.2o M cyc\n", cyc_map / M;
    printf "  Shared Elligator Squared (E):  %6.2o M cyc  (avg %.3o trials)\n", cyc_obf / M, avg_tr;
    printf "  Receiver Deobf (J_{-1,-1/3}):  %6.2o M cyc  (0 exit invs -> Jac E)\n", cyc_recv / M;
    printf "  Magma built-in [sk]Q (ref):    %6.2o M cyc  (non-CT compiled C)\n\n", cyc_builtin / M;

    printf "  %-26o | %6o | %6o | %6o | %5o | %6o (%5o) | %6o (%5o)\n",
           "Sender Pipeline (M cyc)", "FCC/2S", "Sign", "Blind", "Asm",
           "Core", "v2G", "E2E", "v2G";
    printf "  ---------------------------+--------+--------+--------+-------+---------------+--------------\n";
    printf "  %-26o | %6.2o | %6.2o | %6.2o | %5.2o | %6.2o (%4.2ox) | %6.2o (%4.2ox)\n",
           "Naive RCB ([q]R)",
           cyc_rcb_fcc/M, cyc_rcb_sign/M, cyc_rcb_blind_q/M, cyc_asm_naive/M,
           core_naive/M, core_2gen/core_naive, e2e_naive/M, e2e_2gen/e2e_naive;
    printf "  %-26o | %6.2o | %6.2o | %6.2o | %5.2o | %6.2o (%4.2ox) | %6.2o (%4.2ox)\n",
           "Strong 2-Gen RCB (base)",
           cyc_rcb_fcc/M, cyc_rcb_sign/M, cyc_rcb_blind_2g/M, cyc_asm_2gen/M,
           core_2gen/M, 1.0, e2e_2gen/M, 1.0;
    printf "  %-26o | %6.2o | %6.2o | %6.2o | %5.2o | %6.2o (%4.2ox) | %6.2o (%4.2ox)\n",
           "Fused J_{-1,-1/3} w'",
           cyc_j1_lift2s/M, cyc_j1_sign/M, cyc_j1_blind_2g/M, cyc_asm_2gen/M,
           core_j1/M, core_2gen/core_j1, e2e_j1/M, e2e_2gen/e2e_j1;
    printf "  %-26o | %6.2o | %6.2o | %6.2o | %5.2o | %6.2o (%4.2ox) | %6.2o (%4.2ox)\n",
           "Fused J_{-1,-1/3} w'+64DPA",
           cyc_j1_lift2s/M, cyc_j1_sign_dpa/M, cyc_j1_blind_2g/M, cyc_asm_2gen/M,
           core_j1_dpa/M, core_2gen/core_j1_dpa, e2e_j1_dpa/M, e2e_2gen/e2e_j1_dpa;

    printf "\n  Speedup vs Naive RCB ([q]R):  Fused w' = %.2ox Core / %.2ox E2E | +64b DPA = %.2ox Core / %.2ox E2E\n",
           core_naive/core_j1, e2e_naive/e2e_j1, core_naive/core_j1_dpa, e2e_naive/e2e_j1_dpa;

    exp_dpa := R12!(q_bits + 64) / R12!q_bits;
    act_dpa := cyc_j1_sign_dpa / cyc_j1_sign;
    printf "  [Thermal check] J1 kcyc/bit: Sign=%.2o, Sign+64DPA=%.2o, Blind=%.2o | DPA ratio=%.3ox (exp ~%.3ox)\n",
           cyc_j1_sign / (1000.0 * R12!q_bits),
           cyc_j1_sign_dpa / (1000.0 * R12!(q_bits + 64)),
           cyc_j1_blind_2g / (1000.0 * R12!(n1_bits + n2_bits)),
           act_dpa, exp_dpa;
end procedure;

RunCurve("BLS12-479+", 0x10000000000000000106B, false);
RunCurve("BLS12-539+", 0x400000000000000000032F1, true);
quit;
