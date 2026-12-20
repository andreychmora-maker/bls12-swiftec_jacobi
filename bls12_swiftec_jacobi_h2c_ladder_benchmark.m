/*
 * =========================================================================
 * Aligned End-to-End Verification & Benchmark Suite: P = [sk] * H(m) in G1
 * Curves: BLS12-479+ (p = 7 mod 12) and BLS12-539+ (p = 1 mod 12)
 * Compatible with Magma V2.29-6 and V2.30-1.
 *
 * Parity rules enforced across ALL kernels:
 *   - Small-constant multiplications (2, 3, 6, 8) implemented strictly via '+'
 *   - Identical branchless Fp-multiplication cswap emulation per coordinate
 *   - Identical NAF digit branch checks (no set allocations in FCC loops)
 *   - Exact integer ClockCycles() averages printed alongside M cyc table
 * =========================================================================
 */

SetSeed(20261220);

N_TESTS        := 50;       // Live-point assertion count per curve
N_BENCH_SHORT  := 500;  // Map & FCC iterations
N_BENCH_LADDER := 500;  // Full-scalar ladder iterations (or 100000 for ~2h run)

// =========================================================================
// 0. Formatting Helpers
// =========================================================================

function Fmt2(x)
    n := Round(100 * x);
    return Sprintf("%o.%o%o", n div 100, (n mod 100) div 10, n mod 10);
end function;

function PadL(s, w)
    while #s lt w do s := " " cat s; end while;
    return s;
end function;

function PadR(s, w)
    while #s lt w do s := s cat " "; end while;
    return s;
end function;

// =========================================================================
// 1. Projective SwiftEC (b = 1): Two Fast Legendre Symbols + Single Sqrt
// =========================================================================

function SwiftEC_Projective_Fast(u, t, Fp, p, c)
    if u eq 0 then u := Fp!1; end if;
    if t eq 0 then t := Fp!1; end if;
    u2 := u^2;
    u3_1 := u2 * u + 1;
    t2 := t^2;
    if u3_1 + t2 eq 0 then
        t := t + t;
        t2 := t^2;
    end if;

    NX := u3_1 - t2;
    NY := u3_1 + t2;
    cNX := c * NX;

    N1 := -u * (NY + cNX);
    N2 := -u * (NY - cNX);
    D1 := NY + NY;

    u2t2 := u2 * t2;
    u2t2_2 := u2t2 + u2t2;
    D3 := u2t2_2 + u2t2;
    N3 := D3 * u - NY^2;

    D1_3 := D1^2 * D1;
    g1 := D1 * (N1^2 * N1 + D1_3);
    g2 := D1 * (N2^2 * N2 + D1_3);
    g3 := D3 * (N3^2 * N3 + D3^2 * D3);

    // Fast Legendre symbols (modeling constant-time safegcd)
    chi1 := JacobiSymbol(Integers()!g1, p);
    chi2 := JacobiSymbol(Integers()!g2, p);

    if chi1 ne -1 then
        N := N1; D := D1; g := g1;
    elif chi2 ne -1 then
        N := N2; D := D1; g := g2;
    else
        N := N3; D := D3; g := g3;
    end if;

    // Strictly ONE square root in Fp
    W := Sqrt(g);
    if (Integers()!W mod 2) ne (Integers()!t mod 2) then
        W := -W;
    end if;
    return N, D, W;
end function;

// =========================================================================
// 2. Pipeline A: Complete RCB (a = 0, b = 1, b3 = 3)
// =========================================================================

// Complete addition: 12M + 0S (multiplications by 3 via additions)
function RCB_Add(X1, Y1, Z1, X2, Y2, Z2)
    t0 := X1 * X2; t1 := Y1 * Y2; t2 := Z1 * Z2;
    t3 := (X1 + Y1) * (X2 + Y2) - (t0 + t1);
    t4 := (Y1 + Z1) * (Y2 + Z2) - (t1 + t2);
    Y3 := (X1 + Z1) * (X2 + Z2) - (t0 + t2);
    t0_2 := t0 + t0; t0 := t0_2 + t0;
    t2_2 := t2 + t2; t2 := t2_2 + t2;
    Z3 := t1 + t2;
    t1 := t1 - t2;
    Y3_2 := Y3 + Y3; Y3 := Y3_2 + Y3;
    X3 := t3 * t1 - t4 * Y3;
    Y3 := t1 * Z3 + Y3 * t0;
    Z3 := Z3 * t4 + t0 * t3;
    return X3, Y3, Z3;
end function;

// Complete doubling: 6M + 2S (multiplications by 2, 3, 8 via additions)
function RCB_Dbl(X, Y, Z)
    t0 := Y^2;
    Z3 := t0 + t0; Z3 := Z3 + Z3; Z3 := Z3 + Z3;
    t1 := Y * Z;
    t2 := Z^2; t2_2 := t2 + t2; t2 := t2_2 + t2;
    X3 := t2 * Z3;
    Y3 := t0 + t2;
    Z3 := t1 * Z3;
    t2_2 := t2 + t2; t2 := t2_2 + t2;
    t0 := t0 - t2;
    Y3 := X3 + t0 * Y3;
    X3 := t0 * (X * Y);
    X3 := X3 + X3;
    return X3, Y3, Z3;
end function;

function RCB_FCC(N, D, W, curve_id)
    XP := N * D; YP := W; ZP := D^2;
    RX := XP; RY := YP; RZ := ZP;
    if curve_id eq 479 then
        for i := 79 to 0 by -1 do
            RX, RY, RZ := RCB_Dbl(RX, RY, RZ);
            if i eq 12 or i eq 6 or i eq 5 or i eq 3 or i eq 1 then
                RX, RY, RZ := RCB_Add(RX, RY, RZ, XP, YP, ZP);
            end if;
        end for;
    else
        NY := -YP;
        for i := 89 to 0 by -1 do
            RX, RY, RZ := RCB_Dbl(RX, RY, RZ);
            if i eq 14 or i eq 10 then
                RX, RY, RZ := RCB_Add(RX, RY, RZ, XP, YP, ZP);
            elif i eq 12 or i eq 8 or i eq 4 then
                RX, RY, RZ := RCB_Add(RX, RY, RZ, XP, NY, ZP);
            end if;
        end for;
    end if;
    return RX, RY, RZ;
end function;

function RCB_Ladder(XQ, YQ, ZQ, bits, Fp)
    X0 := Fp!0; Y0 := Fp!1; Z0 := Fp!0;
    X1 := XQ;   Y1 := YQ;   Z1 := ZQ;
    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dX := mask * (X0 - X1); dY := mask * (Y0 - Y1); dZ := mask * (Z0 - Z1);
        X0 := X0 - dX; X1 := X1 + dX;
        Y0 := Y0 - dY; Y1 := Y1 + dY;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        X1, Y1, Z1 := RCB_Add(X0, Y0, Z0, X1, Y1, Z1);
        X0, Y0, Z0 := RCB_Dbl(X0, Y0, Z0);

        dX := mask * (X0 - X1); dY := mask * (Y0 - Y1); dZ := mask * (Z0 - Z1);
        X0 := X0 - dX; X1 := X1 + dX;
        Y0 := Y0 - dY; Y1 := Y1 + dY;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;
    invZ := 1 / Z0;
    return X0 * invZ, Y0 * invZ;
end function;

// =========================================================================
// 3. Pipeline B: 2-Isogenous J_{-3,3} (Y^2 Z^2 = 3X^4 - 3X^2 Z^2 + Z^4)
// =========================================================================

// Collapsed inversion-free lift SwiftEC -> E_isog -> J_{-3,3} (2M + 5S)
function SwiftEC_To_J3(N, D, W, Fp)
    U := N + D;
    SU := U^2;
    SD := D^2;
    SD2 := SD + SD; SD3 := SD2 + SD;
    B := SU - SD3;
    if W eq 0 or B eq 0 then
        return Fp!0, Fp!1, Fp!1;
    end if;
    P := U * D;
    P2 := P + P; P3 := P2 + P;
    A := SU - P3 + SD3;
    SP := P^2; SP2 := SP + SP; SP3 := SP2 + SP;
    XJ := (W + W) * B;
    YJ := A^2 + SP3;
    ZJ := B^2;
    return XJ, YJ, ZJ;
end function;

// Homogeneous P^2 doubling on J_{-3,3}: 3M + 4S + 0C
function J3_Dbl(X1, Y1, Z1)
    SX := X1^2;
    SY := Y1^2;
    SZ := Z1^2;
    SX2 := SX + SX; SX3 := SX2 + SX;
    D := SZ + SZ - SX3 - SY;
    T := X1 * Y1; T := T + T;
    X3 := T * D;
    Z3 := D^2;
    SY2 := SY + SY;
    Y3 := SY2 * (SY + SX3) - Z3;
    return X3, Y3, Z3;
end function;

// Homogeneous P^2 unified addition on J_{-3,3}: 10M + 5S + 0C
function J3_Add(X1, Y1, Z1, X2, Y2, Z2)
    A := X1 * X2;
    B := Z1 * Z2;
    E := Y1 * Y2;
    A2 := A^2;
    B2 := B^2;
    WAB := (A + B)^2 - A2 - B2;
    S1 := (X1 + Y1) * (X2 + Y2) - A - E;
    S2 := (X1 + Z1) * (X2 + Z2) - A - B;
    A2_2 := A2 + A2; A3 := A2_2 + A2;
    A_2 := A + A; A_3 := A_2 + A; A_6 := A_3 + A_3;
    F := B2 - A3;
    G := B2 + A3;
    T1 := (E - A_3) * G;
    T2 := A_6 * (S2^2 - WAB);
    X3 := (B * F) * S1;
    Y3 := B * (T1 + T2);
    Z3 := F^2;
    return X3, Y3, Z3;
end function;

function J3_FCC(N, D, W, curve_id, Fp)
    XP, YP, ZP := SwiftEC_To_J3(N, D, W, Fp);
    RX := XP; RY := YP; RZ := ZP;
    if curve_id eq 479 then
        for i := 79 to 0 by -1 do
            RX, RY, RZ := J3_Dbl(RX, RY, RZ);
            if i eq 12 or i eq 6 or i eq 5 or i eq 3 or i eq 1 then
                RX, RY, RZ := J3_Add(RX, RY, RZ, XP, YP, ZP);
            end if;
        end for;
    else
        NX := -XP;
        for i := 89 to 0 by -1 do
            RX, RY, RZ := J3_Dbl(RX, RY, RZ);
            if i eq 14 or i eq 10 then
                RX, RY, RZ := J3_Add(RX, RY, RZ, XP, YP, ZP);
            elif i eq 12 or i eq 8 or i eq 4 then
                RX, RY, RZ := J3_Add(RX, RY, RZ, NX, YP, ZP);
            end if;
        end for;
    end if;
    return RX, RY, RZ;
end function;

// J_{-3,3} w-ladder: 5M+2S DAdd + 1M+4S Dbl = 6M+6S / bit (any p)
function J3_W_DAdd(W1, Z1, W2, Z2, w0)
    W1W2 := W1 * W2;
    W1W2_2 := W1W2 + W1W2; W1W2_3 := W1W2_2 + W1W2;
    W3 := (W1 * Z2 - W2 * Z1)^2;
    Z3 := w0 * (Z1 * Z2 - W1W2_3)^2;
    return W3, Z3;
end function;

function J3_W_Dbl(W1, Z1)
    U := W1^2;
    V := Z1^2;
    R := (W1 + Z1)^2 - U - V;
    U2 := U + U; U3 := U2 + U;
    R2 := R + R; R3 := R2 + R;
    UV := U3 + V;
    W3 := R * (UV + UV - R3);
    Z3 := (V - U3)^2;
    return W3, Z3;
end function;

function J3_W_Ladder_Affine(XQ, YQ, ZQ, bits, Fp)
    invZ := 1 / ZQ;
    x0 := XQ * invZ;
    y0 := YQ * invZ;
    w0 := x0^2;

    W0 := Fp!0; Z0 := Fp!1;
    W1 := w0;   Z1 := Fp!1;

    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        W1, Z1 := J3_W_DAdd(W0, Z0, W1, Z1, w0);
        W0, Z0 := J3_W_Dbl(W0, Z0);

        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;

    W02 := W0^2; W0Z0 := W0 * Z0; Z02 := Z0^2;
    W0w0 := W0 * w0; W0w0_2 := W0w0 + W0w0; W0w0_3 := W0w0_2 + W0w0;
    W02_2 := W02 + W02; W02_3 := W02_2 + W02;
    W0Z0_2 := W0Z0 + W0Z0; W0Z0_3 := W0Z0_2 + W0Z0;
    Nxy := W1 * (Z0 - W0w0_3)^2
         - Z1 * (W0Z0 * y0^2 + w0 * (W02_3 - W0Z0_3 + Z02));
    K := x0 * y0 * Z1; K := K + K;
    I := 1 / (K * W02);
    xE := (Z0 - W0) * K * W0 * I;
    yE := Nxy * I;
    return xE, yE;
end function;

// J_{-3,3} w'-ladder: 3M+2S DAdd + 2M+4S Dbl = 5M+6S / bit (BLS12-539+)
function J3_Wp_DAdd(W1, Z1, W2, Z2, wp0)
    M1 := (W1 + Z1) * (W2 - Z2);
    M2 := (W1 - Z1) * (W2 + Z2);
    W3 := (M2 - M1)^2;
    Z3 := wp0 * (M2 + M1)^2;
    return W3, Z3;
end function;

function J3_Wp_Dbl(W1, Z1, s3)
    U := W1^2;
    V := Z1^2;
    R := (W1 + Z1)^2 - U - V;
    UV := U + V;
    W3 := R * (UV + UV - s3 * R);
    Z3 := (V - U)^2;
    return W3, Z3;
end function;

function J3_Wp_Ladder_Affine(XQ, YQ, ZQ, bits, Fp, s3)
    invZ := 1 / ZQ;
    x0 := XQ * invZ;
    y0 := YQ * invZ;
    w0 := x0^2;
    wp0 := s3 * w0;

    W0 := Fp!0; Z0 := Fp!1;
    W1 := wp0;  Z1 := Fp!1;

    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        W1, Z1 := J3_Wp_DAdd(W0, Z0, W1, Z1, wp0);
        W0, Z0 := J3_Wp_Dbl(W0, Z0, s3);

        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;

    Z0 := s3 * Z0;
    Z1 := s3 * Z1;
    W02 := W0^2; W0Z0 := W0 * Z0; Z02 := Z0^2;
    W0w0 := W0 * w0; W0w0_2 := W0w0 + W0w0; W0w0_3 := W0w0_2 + W0w0;
    W02_2 := W02 + W02; W02_3 := W02_2 + W02;
    W0Z0_2 := W0Z0 + W0Z0; W0Z0_3 := W0Z0_2 + W0Z0;
    Nxy := W1 * (Z0 - W0w0_3)^2
         - Z1 * (W0Z0 * y0^2 + w0 * (W02_3 - W0Z0_3 + Z02));
    K := x0 * y0 * Z1; K := K + K;
    I := 1 / (K * W02);
    xE := (Z0 - W0) * K * W0 * I;
    yE := Nxy * I;
    return xE, yE;
end function;

// =========================================================================
// 4. Pipeline C: Direct Fused J_{-1,-1/3} (Y^2 Z^2 = -1/3 X^4 - 2 X^2 Z^2 + Z^4)
// =========================================================================

// Fused lift SwiftEC -> J_{-1,-1/3}: 3M + 3S + 1C
function SwiftEC_To_J1(N, D, W, Fp, c)
    if W eq 0 then
        return Fp!0, Fp!1, Fp!1;
    end if;
    U := N + D;
    P := U * D;
    SD := D^2; SD2 := SD + SD; SD3 := SD2 + SD;
    XJ := (c * P) * W;
    YJ := P * (U^2 - SD3);
    ZJ := W^2;
    return XJ, YJ, ZJ;
end function;

// Homogeneous P^2 doubling on J_{-1,-1/3}: 2M + 5S + 0C
function J1_Dbl(X1, Y1, Z1)
    SX := X1^2;
    SY := Y1^2;
    SZ := Z1^2;
    SX2 := SX + SX;
    D := SZ + SZ - SX2 - SY;
    T := (X1 + Y1)^2 - SX - SY;
    X3 := T * D;
    Z3 := D^2;
    SY2 := SY + SY;
    Y3 := SY2 * (SY + SX2) - Z3;
    return X3, Y3, Z3;
end function;

// Homogeneous P^2 unified addition on J_{-1,-1/3}: 10M + 5S + 0C
function J1_Add(X1, Y1, Z1, X2, Y2, Z2)
    A := X1 * X2;
    B := Z1 * Z2;
    E := Y1 * Y2;
    A2 := A^2;
    B2 := B^2;
    WAB := (A + B)^2 - A2 - B2;
    S1 := (X1 + Y1) * (X2 + Y2) - A - E;
    S2 := (X1 + Z1) * (X2 + Z2) - A - B;
    B2_2 := B2 + B2; B3 := B2_2 + B2;
    A_2 := A + A;
    F := B3 + A2;
    G := B3 - A2;
    T1 := (E - A_2) * G;
    T2 := A_2 * (S2^2 - WAB);
    BF := B * F; BF2 := BF + BF; BF3 := BF2 + BF;
    X3 := BF3 * S1;
    Ytmp := B * (T1 - T2); Ytmp2 := Ytmp + Ytmp; Y3 := Ytmp2 + Ytmp;
    Z3 := F^2;
    return X3, Y3, Z3;
end function;

function J1_FCC(N, D, W, curve_id, Fp, c)
    XP, YP, ZP := SwiftEC_To_J1(N, D, W, Fp, c);
    RX := XP; RY := YP; RZ := ZP;
    if curve_id eq 479 then
        for i := 79 to 0 by -1 do
            RX, RY, RZ := J1_Dbl(RX, RY, RZ);
            if i eq 12 or i eq 6 or i eq 5 or i eq 3 or i eq 1 then
                RX, RY, RZ := J1_Add(RX, RY, RZ, XP, YP, ZP);
            end if;
        end for;
    else
        NX := -XP;
        for i := 89 to 0 by -1 do
            RX, RY, RZ := J1_Dbl(RX, RY, RZ);
            if i eq 14 or i eq 10 then
                RX, RY, RZ := J1_Add(RX, RY, RZ, XP, YP, ZP);
            elif i eq 12 or i eq 8 or i eq 4 then
                RX, RY, RZ := J1_Add(RX, RY, RZ, NX, YP, ZP);
            end if;
        end for;
    end if;
    return RX, RY, RZ;
end function;

// J_{-1,-1/3} w'-ladder primitives: 3M+2S DAdd + 2M+4S Dbl = 5M+6S / bit (BOTH curves)
function J1_Wp_DAdd(W1, Z1, W2, Z2, wp0)
    M1 := (W1 + Z1) * (W2 - Z2);
    M2 := (W1 - Z1) * (W2 + Z2);
    W3 := (M2 - M1)^2;
    Z3 := wp0 * (M2 + M1)^2;
    return W3, Z3;
end function;

// Projective-difference variant: 4M + 2S DAdd (6M+6S / bit, strictly 0 inversions)
function J1_Wp_DAdd_Proj(W1, Z1, W2, Z2, Wp0, Zp0)
    M1 := (W1 + Z1) * (W2 - Z2);
    M2 := (W1 - Z1) * (W2 + Z2);
    W3 := Zp0 * (M2 - M1)^2;
    Z3 := Wp0 * (M2 + M1)^2;
    return W3, Z3;
end function;

function J1_Wp_Dbl(W1, Z1, c)
    U := W1^2;
    V := Z1^2;
    R := (W1 + Z1)^2 - U - V;
    R2 := R + R;
    W3 := R2 * (U + V - c * R);
    Z3 := (V - U)^2;
    return W3, Z3;
end function;

// Mode C1: Affine exit (2 inv total: pre-ladder Z0^-1 + Psi_dbl exit inv)
function J1_Wp_Ladder_Affine(XQ, YQ, ZQ, bits, Fp, c, s)
    invZ := 1 / ZQ;
    x0 := XQ * invZ;
    y0 := YQ * invZ;
    wp0 := s * x0^2;

    W0 := Fp!0; Z0 := Fp!1;
    W1 := wp0;  Z1 := Fp!1;

    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        W1, Z1 := J1_Wp_DAdd(W0, Z0, W1, Z1, wp0);
        W0, Z0 := J1_Wp_Dbl(W0, Z0, c);

        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;

    Wk2 := W0^2; Zk2 := Z0^2; WkZk := W0 * Z0;
    cWkZk := c * WkZk; cWkZk2 := cWkZk + cWkZk;
    Ntp := W1 * (Z0 - W0 * wp0)^2
         - Z1 * (WkZk * y0^2 + wp0 * (Wk2 - cWkZk2 + Zk2));
    K := x0 * y0 * Z1; K := K + K;
    A_num := WkZk + WkZk + c * (Wk2 + Zk2);
    B_tmp := Ntp * (Wk2 - Zk2); B_tmp2 := B_tmp + B_tmp; B_num := B_tmp2 + B_tmp;
    KWZ := K * WkZk; KWZ2 := KWZ + KWZ;
    den := KWZ2 * WkZk; den := den + den; den := den + den;
    I := 1 / den;
    xE := A_num * KWZ2 * I;
    yE := B_num * I;
    return xE, yE;
end function;

// Mode C2: Jacobian exit (1 inv total: pre-ladder Z0^-1 + 0-inv Psi_dbl exit)
function J1_Wp_Ladder_Jac(XQ, YQ, ZQ, bits, Fp, c, s)
    invZ := 1 / ZQ;
    x0 := XQ * invZ;
    y0 := YQ * invZ;
    wp0 := s * x0^2;

    W0 := Fp!0; Z0 := Fp!1;
    W1 := wp0;  Z1 := Fp!1;

    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        W1, Z1 := J1_Wp_DAdd(W0, Z0, W1, Z1, wp0);
        W0, Z0 := J1_Wp_Dbl(W0, Z0, c);

        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;

    Wk2 := W0^2; Zk2 := Z0^2; WkZk := W0 * Z0;
    cWkZk := c * WkZk; cWkZk2 := cWkZk + cWkZk;
    Ntp := W1 * (Z0 - W0 * wp0)^2
         - Z1 * (WkZk * y0^2 + wp0 * (Wk2 - cWkZk2 + Zk2));
    K := x0 * y0 * Z1; K := K + K;
    A_num := WkZk + WkZk + c * (Wk2 + Zk2);
    B_tmp := Ntp * (Wk2 - Zk2); B_tmp2 := B_tmp + B_tmp; B_num := B_tmp2 + B_tmp;
    K2_WZ := K^2 * WkZk;
    XW := K2_WZ * A_num;
    YW := K2_WZ * B_num;
    ZW := K * WkZk; ZW := ZW + ZW;
    return XW, YW, ZW;
end function;

// Mode C3: Strictly 0-inversion end-to-end (projective 6M+6S/bit + Jacobian exit)
function J1_Wp_Ladder_NoInv_Jac(XQ, YQ, ZQ, bits, Fp, c, s)
    Wp0 := s * XQ^2;
    Zp0 := ZQ^2;

    W0 := Fp!0; Z0 := Fp!1;
    W1 := Wp0;  Z1 := Zp0;

    for i := #bits to 1 by -1 do
        mask := Fp!bits[i];
        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;

        W1, Z1 := J1_Wp_DAdd_Proj(W0, Z0, W1, Z1, Wp0, Zp0);
        W0, Z0 := J1_Wp_Dbl(W0, Z0, c);

        dW := mask * (W0 - W1); dZ := mask * (Z0 - Z1);
        W0 := W0 - dW; W1 := W1 + dW;
        Z0 := Z0 - dZ; Z1 := Z1 + dZ;
    end for;

    Wk2 := W0^2; Zk2 := Z0^2; WkZk := W0 * Z0;
    cWkZk := c * WkZk; cWkZk2 := cWkZk + cWkZk;
    Ntp := W1 * (Z0 * Zp0 - W0 * Wp0)^2
         - Z1 * Zp0 * (WkZk * YQ^2 + Wp0 * (Wk2 - cWkZk2 + Zk2));
    K := XQ * YQ * Zp0 * Z1; K := K + K;
    A_num := WkZk + WkZk + c * (Wk2 + Zk2);
    B_tmp := Ntp * (Wk2 - Zk2); B_tmp2 := B_tmp + B_tmp; B_num := B_tmp2 + B_tmp;
    K2_WZ := K^2 * WkZk;
    XW := K2_WZ * A_num;
    YW := K2_WZ * B_num;
    ZW := K * WkZk; ZW := ZW + ZW;
    return XW, YW, ZW;
end function;

// =========================================================================
// 5. Driver: Assertions & Exact Cycle-Accurate Benchmarks
// =========================================================================

procedure PrintRow(label, map_c, fcc_c, lad_c, rcb_post_c, rcb_e2e_c)
    post_c := fcc_c + lad_c;
    e2e_c  := map_c + post_c;
    sp_post := rcb_post_c / post_c;
    sp_e2e  := rcb_e2e_c  / e2e_c;
    printf "%o | %o | %o | %o | %o (%ox) | %o (%ox)\n",
           PadR(label, 27),
           PadL(Fmt2(map_c / 10.0^6), 5),
           PadL(Fmt2(fcc_c / 10.0^6), 5),
           PadL(Fmt2(lad_c / 10.0^6), 6),
           PadL(Fmt2(post_c / 10.0^6), 5), Fmt2(sp_post),
           PadL(Fmt2(e2e_c / 10.0^6), 5),  Fmt2(sp_e2e);
end procedure;

procedure RunCurve(name, z_hex, curve_id)
    t_start := Cputime();
    printf "\n=======================================================================================\n";
    printf "Curve: %o\n", name;
    printf "=======================================================================================\n";

    z := StringToInteger(z_hex, 16);
    q := z^4 - z^2 + 1;
    p := ((z - 1)^2 * q) div 3 + z;
    assert IsPrime(p) and IsPrime(q);
    assert p mod 3 eq 1;

    Fp := GF(p);
    E := EllipticCurve([Fp!0, Fp!1]);
    c := Sqrt(Fp!(-3));
    s := 1 / c;
    has_s3, s3 := IsSquare(Fp!3);

    L := #Intseq(q, 2);
    inv2_q := InverseMod(2, q);

    // --- 1. Live-point verification across ALL pipelines ---
    passed := 0;
    while passed lt N_TESTS do
        u := Random(Fp);
        t := Random(Fp);
        sk := Random(1, q - 1);
        kp := (sk * inv2_q) mod q;

        bits_kp := Intseq(kp, 2); while #bits_kp lt L do Append(~bits_kp, 0); end while;
        bits_sk := Intseq(sk, 2); while #bits_sk lt L do Append(~bits_sk, 0); end while;

        N, D, W := SwiftEC_Projective_Fast(u, t, Fp, p, c);
        P_E := E ! [N / D, W / D^2];
        Q_E := (z - 1) * P_E;
        assert q * Q_E eq E!0;
        if Q_E eq E!0 then continue; end if;
        Ref_P := sk * Q_E;

        // Verify RCB
        RX, RY, RZ := RCB_FCC(N, D, W, curve_id);
        xR, yR := RCB_Ladder(RX, RY, RZ, bits_sk, Fp);
        assert E ! [xR, yR] eq Ref_P;

        // Verify J_{-3,3}
        XJ3, YJ3, ZJ3 := SwiftEC_To_J3(N, D, W, Fp);
        assert (YJ3 * ZJ3)^2 eq 3 * XJ3^4 - 3 * XJ3^2 * ZJ3^2 + ZJ3^4;
        Q3X, Q3Y, Q3Z := J3_FCC(N, D, W, curve_id, Fp);
        assert (Q3Y * Q3Z)^2 eq 3 * Q3X^4 - 3 * Q3X^2 * Q3Z^2 + Q3Z^4;
        x3w, y3w := J3_W_Ladder_Affine(Q3X, Q3Y, Q3Z, bits_kp, Fp);
        assert E ! [x3w, y3w] eq Ref_P;
        if has_s3 then
            x3wp, y3wp := J3_Wp_Ladder_Affine(Q3X, Q3Y, Q3Z, bits_kp, Fp, s3);
            assert E ! [x3wp, y3wp] eq Ref_P;
        end if;

        // Verify J_{-1,-1/3} (all 3 exit modes)
        XJ1, YJ1, ZJ1 := SwiftEC_To_J1(N, D, W, Fp, c);
        assert (YJ1 * ZJ1)^2 eq (-Fp!1/Fp!3) * XJ1^4 - 2 * XJ1^2 * ZJ1^2 + ZJ1^4;
        Q1X, Q1Y, Q1Z := J1_FCC(N, D, W, curve_id, Fp, c);
        assert (Q1Y * Q1Z)^2 eq (-Fp!1/Fp!3) * Q1X^4 - 2 * Q1X^2 * Q1Z^2 + Q1Z^4;

        x1a, y1a := J1_Wp_Ladder_Affine(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
        assert E ! [x1a, y1a] eq Ref_P;

        XW1, YW1, ZW1 := J1_Wp_Ladder_Jac(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
        assert E ! [XW1 / ZW1^2, YW1 / ZW1^3] eq Ref_P;

        XW0, YW0, ZW0 := J1_Wp_Ladder_NoInv_Jac(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
        assert E ! [XW0 / ZW0^2, YW0 / ZW0^3] eq Ref_P;

        passed +:= 1;
    end while;
    printf "[PASS] %o/%o live-point assertions passed across all pipelines.\n\n",
           passed, N_TESTS;

    // --- 2. Prepare live benchmark input ---
    repeat
        u := Random(Fp); t := Random(Fp);
        N, D, W := SwiftEC_Projective_Fast(u, t, Fp, p, c);
        Q_E := (z - 1) * (E ! [N / D, W / D^2]);
    until Q_E ne E!0;

    sk := Random(1, q - 1);
    kp := (sk * inv2_q) mod q;
    bits_kp := Intseq(kp, 2); while #bits_kp lt L do Append(~bits_kp, 0); end while;
    bits_sk := Intseq(sk, 2); while #bits_sk lt L do Append(~bits_sk, 0); end while;

    // Shared SwiftEC Map-to-Curve timing
    c0 := ClockCycles();
    for it := 1 to N_BENCH_SHORT do
        N, D, W := SwiftEC_Projective_Fast(u, t, Fp, p, c);
    end for;
    c_map := (ClockCycles() - c0) / RealField(12)!N_BENCH_SHORT;

    // Reference: Magma built-in compiled C scalar multiplication [sk]Q (non-CT)
    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        R_ref := sk * Q_E;
    end for;
    c_builtin := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;

    // A) Complete RCB
    c0 := ClockCycles();
    for it := 1 to N_BENCH_SHORT do
        RX, RY, RZ := RCB_FCC(N, D, W, curve_id);
    end for;
    c_rcb_fcc := (ClockCycles() - c0) / RealField(12)!N_BENCH_SHORT;

    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        xR, yR := RCB_Ladder(RX, RY, RZ, bits_sk, Fp);
    end for;
    c_rcb_lad := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;
    rcb_post := c_rcb_fcc + c_rcb_lad;
    rcb_e2e  := c_map + rcb_post;

    // B) 2-Isogenous J_{-3,3}
    c0 := ClockCycles();
    for it := 1 to N_BENCH_SHORT do
        Q3X, Q3Y, Q3Z := J3_FCC(N, D, W, curve_id, Fp);
    end for;
    c_j3_fcc := (ClockCycles() - c0) / RealField(12)!N_BENCH_SHORT;

    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        x3w, y3w := J3_W_Ladder_Affine(Q3X, Q3Y, Q3Z, bits_kp, Fp);
    end for;
    c_j3_w := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;

    if has_s3 then
        c0 := ClockCycles();
        for it := 1 to N_BENCH_LADDER do
            x3wp, y3wp := J3_Wp_Ladder_Affine(Q3X, Q3Y, Q3Z, bits_kp, Fp, s3);
        end for;
        c_j3_wp := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;
    end if;

    // C) Direct Fused J_{-1,-1/3}
    c0 := ClockCycles();
    for it := 1 to N_BENCH_SHORT do
        Q1X, Q1Y, Q1Z := J1_FCC(N, D, W, curve_id, Fp, c);
    end for;
    c_j1_fcc := (ClockCycles() - c0) / RealField(12)!N_BENCH_SHORT;

    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        x1a, y1a := J1_Wp_Ladder_Affine(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
    end for;
    c_j1_aff := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;

    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        XW1, YW1, ZW1 := J1_Wp_Ladder_Jac(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
    end for;
    c_j1_jac := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;

    c0 := ClockCycles();
    for it := 1 to N_BENCH_LADDER do
        XW0, YW0, ZW0 := J1_Wp_Ladder_NoInv_Jac(Q1X, Q1Y, Q1Z, bits_kp, Fp, c, s);
    end for;
    c_j1_noinv := (ClockCycles() - c0) / RealField(12)!N_BENCH_LADDER;

    // --- 3. Print Summary Table (M cyc) & Exact Integer Cycle Averages ---
    printf "Benchmark (Map/FCC: %o iters; Ladders: %o iters; units = M cyc):\n",
           N_BENCH_SHORT, N_BENCH_LADDER;
    printf "Pipeline                    |  Map  |  FCC  | Ladder | Post-Map (vs RCB) | End-to-End (vs RCB)\n";
    printf "----------------------------+-------+-------+--------+-------------------+--------------------\n";
    PrintRow("Complete RCB (a=0, Aff)",   c_map, c_rcb_fcc, c_rcb_lad, rcb_post, rcb_e2e);
    PrintRow("J_{-3,3} w  (6M+6S, Aff)",  c_map, c_j3_fcc,  c_j3_w,    rcb_post, rcb_e2e);
    if has_s3 then
        PrintRow("J_{-3,3} w' (5M+6S, Aff)", c_map, c_j3_fcc, c_j3_wp, rcb_post, rcb_e2e);
    end if;
    PrintRow("J_{-1,-1/3} w' (Aff, 2inv)", c_map, c_j1_fcc, c_j1_aff,   rcb_post, rcb_e2e);
    PrintRow("J_{-1,-1/3} w' (Jac, 1inv)", c_map, c_j1_fcc, c_j1_jac,   rcb_post, rcb_e2e);
    PrintRow("J_{-1,-1/3} w' (Jac, 0inv)", c_map, c_j1_fcc, c_j1_noinv, rcb_post, rcb_e2e);

    printf "\nReference: Magma built-in [sk]Q (non-CT, C core) = %o M cyc (%o cyc)\n",
           Fmt2(c_builtin / 10.0^6), Round(c_builtin);

    printf "\nExact integer cycle averages (for paper tables):\n";
    printf "  SwiftEC Map        = %o\n", Round(c_map);
    printf "  RCB FCC / Ladder   = %o / %o\n", Round(c_rcb_fcc), Round(c_rcb_lad);
    printf "  J_{-3,3} FCC / w   = %o / %o\n", Round(c_j3_fcc), Round(c_j3_w);
    if has_s3 then
        printf "  J_{-3,3} w'        = %o\n", Round(c_j3_wp);
    end if;
    printf "  J_{-1,-1/3} FCC    = %o\n", Round(c_j1_fcc);
    printf "  J_{-1,-1/3} w' Aff = %o\n", Round(c_j1_aff);
    printf "  J_{-1,-1/3} w' Jac = %o\n", Round(c_j1_jac);
    printf "  J_{-1,-1/3} 0-inv  = %o\n", Round(c_j1_noinv);
    printf "Elapsed CPU time for %o: %.1o s\n", name, Cputime(t_start);
end procedure;

RunCurve("BLS12-479+ (~160-bit, p = 7 mod 12, (3/p) = -1)", "10000000000000000106B", 479);
RunCurve("BLS12-539+ (~192-bit, p = 1 mod 12, (3/p) = +1)", "400000000000000000032F1", 539);
