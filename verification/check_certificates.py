"""
check_certificates.py -- Theorems 1.1 and 1.2 for the nineteen distinct-prime pairs (ell, m).

For each pair we recompute, independently of the manuscript:
  * a, s, k, w, N0 and the eta-quotient conditions for K = eta(24t)^(ell-1) eta(24 ell m t)^a / eta(24 ell t):
    weight, the two congruences mod 24, the character (square class of prod delta^r_delta),
    and nonnegativity of the order at every cusp of Gamma0(N0) (Ligozat's formula);
  * the congruence K = q^s W(q^{24 ell m}) P(q^24) mod ell and the Eisenstein identity
    F = K B_m = q^s W(q^{24 ell m}) sum R_m(n) q^{24n} mod ell (to a fixed length);
  * the Sturm data: index of Gamma_{ell,m}, bound B, partition cutoff J, compared with Table 1;
  * the finite hypotheses of the criterion: A_m(n) = 0 mod ell for every selected n <= J,
    and the proportionality 24 m A_m(n) = (m + 24n - 1) p(n) for every selected n <= J,
    with the counts of selected indices compared with Table 1;
  * the same statements on the much longer range n <= NMAX (consistency, not needed for proofs);
  * diagnostic: the proportionality FAILS on the excluded residue classes (so the hypotheses matter);
  * the two all-class pairs (5,11), (11,23): Sturm bounds 22176, 344448, cutoffs 908, 14215,
    counts 412, 6799, and the relation on all classes; Corollary: A_m(n) = n p(n).
"""
from fractions import Fraction
import numpy as np
import mlib as M

R = M.Report("distinct-prime pairs: Theorems 1.1 and 1.2")
PAIRS = {5: [7, 11, 13, 17, 23, 31, 37, 41, 47, 61, 71], 7: [5, 13, 19, 29, 43], 11: [23], 13: [5, 7]}
TABLE1 = {  # (ell, m): (a, B, J, zero, relation)
    (5, 7): (11, 120960, 5024, 861, 1291), (5, 11): (7, 221760, 9224, 1677, 4192),
    (5, 13): (17, 524160, 21794, 4023, 6034), (5, 17): (13, 734400, 30554, 5753, 8627),
    (5, 23): (19, 1722240, 71669, 13713, 20566), (5, 31): (11, 2142720, 89209, 17264, 25895),
    (5, 37): (17, 4049280, 168589, 32806, 49208), (5, 41): (13, 4132800, 172089, 33580, 50366),
    (5, 47): (19, 7038720, 293094, 57375, 86057), (5, 61): (17, 10892160, 453624, 89236, 133853),
    (5, 71): (19, 15949440, 664279, 130989, 196478), (7, 5): (11, 201600, 8384, 958, 1916),
    (7, 13): (19, 1712256, 71272, 9399, 18797), (7, 19): (13, 2808960, 116968, 15830, 31660),
    (7, 29): (11, 5846400, 243507, 33586, 67171), (7, 43): (13, 13985664, 582573, 81288, 162576),
    (11, 23): (13, 18944640, 789223, 68628, 377455), (13, 5): (17, 2096640, 87314, 2687, 18806),
    (13, 7): (19, 4158336, 173192, 5710, 39967)}
ALLCLASS = {(5, 11): (22176, 908, 412), (11, 23): (344448, 14215, 6799)}
NMAX = 1_000_000

cache = {}
for ell, ms in PAIRS.items():
    P = M.partitions_mod(NMAX, ell)
    S = M.sigma1_mod(NMAX, ell)
    for m in ms:
        tag = f"({ell},{m})"
        eps = M.legendre(-1, m) * M.legendre(m, ell)
        # ---- eta-quotient data
        a = next(x for x in range(1, 200) if x * ell >= m and (x - ell * m) % 24 == 0)
        s = a * ell * m - 1
        k = Fraction(a + ell - 2, 2)
        w = k + 2
        N0 = 24 * ell * m
        r = {24: ell - 1, 24 * ell: -1, N0: a}
        c1 = sum(d * x for d, x in r.items())
        c2 = sum((N0 // d) * x for d, x in r.items())
        # character: (-1)^k prod delta^{r_delta}, up to squares
        expo = {}
        for d, x in r.items():
            n = d
            for q in M.prime_factors(d):
                e = 0
                while n % q == 0:
                    n //= q
                    e += 1
                expo[q] = expo.get(q, 0) + e * x
        sq = M.square_class(expo)
        D = (-1) ** int(k) * sq
        orders = [M.ligozat_order(N0, r, c) for c in M.divisors(N0)]
        ok_eta = c1 % 24 == 0 and c2 % 24 == 0 \
            and sq == m and M.is_fundamental(D) and abs(D) == m and min(orders) >= 0
        R.check(a == TABLE1[(ell, m)][0] and k.denominator == 1 and ok_eta,
                f"{tag}: a={a}, s={s}, k={k}, w={w}: eta conditions hold, character ((-1)^k m/.) with (-1)^k m = {D} fundamental, all {len(orders)} cusp orders >= 0 (min {min(orders)})")
        # ---- identity (18)-(19) mod ell to a fixed length
        L = s + 24 * 400
        e24 = M.euler(L, ell, 24)
        num = M.mulp(M.powp(e24, ell - 1, ell, L), M.powp(M.euler(L, ell, N0), a, ell, L), ell, L)
        Kser = np.zeros(L + 1, dtype=np.int64)
        Kser[s:] = M.mulp(num, M.invp(M.euler(L, ell, 24 * ell), ell, L), ell, L)[: L + 1 - s]
        W = M.powp(M.euler(L, ell, N0), a, ell, L)
        P24 = np.zeros(L + 1, dtype=np.int64); P24[0::24] = P[: L // 24 + 1]
        rhsK = np.zeros(L + 1, dtype=np.int64); rhsK[s:] = M.mulp(W, P24, ell, L)[: L + 1 - s]
        # B_m(tau) = E2(24 tau) - m E2(24 m tau)
        Bm = np.zeros(L + 1, dtype=np.int64)
        idx = np.arange(1, L // 24 + 1)
        Bm[24 * idx] = (-24 * S[idx]) % ell
        idx2 = np.arange(1, L // (24 * m) + 1)
        Bm[24 * m * idx2] = (Bm[24 * m * idx2] + 24 * m * S[idx2]) % ell
        Bm[0] = (1 - m) % ell
        F = M.mulp(Kser, Bm, ell, L)
        A = M.A_mod(m, NMAX, ell, P, S)
        n = np.arange(NMAX + 1)
        Rm = (24 * m * A - (m + 24 * n - 1) % ell * P) % ell
        R24 = np.zeros(L + 1, dtype=np.int64); R24[0::24] = Rm[: L // 24 + 1]
        rhsF = np.zeros(L + 1, dtype=np.int64); rhsF[s:] = M.mulp(W, R24, ell, L)[: L + 1 - s]
        R.check(np.array_equal(Kser, rhsK) and np.array_equal(F, rhsF),
                f"{tag}: K = q^s W(q^(24 ell m)) P(q^24) and F = K B_m = q^s W sum R_m(n) q^(24n) mod {ell} through q^{L}")
        # ---- Sturm data
        L2 = 24 * ell * ell * m * m
        idxG = M.gamma0_index(L2) * (ell - 1) // 2
        B = (a + ell + 2) * (ell - 1) * ell * (ell + 1) * m * (m + 1)
        J = (B - s) // 24
        R.check(M.gamma0_index(L2) == 48 * ell * m * (ell + 1) * (m + 1) and idxG == 24 * (ell - 1) * ell * (ell + 1) * m * (m + 1)
                and Fraction(w) * idxG / 12 == B and (B, J) == TABLE1[(ell, m)][1:3],
                f"{tag}: [SL2:Gamma_(ell,m)] = {idxG}, Sturm bound B = {B}, cutoff J = {J}")
        # ---- selections
        Dn = (24 * n - 1)
        chi_m = np.array([M.legendre(int(x), m) for x in (Dn % m)])
        dl = Dn % ell
        T = [(-m) % ell] if ell == 13 else [0, (-m) % ell]
        zero_sel = (chi_m == eps) & np.isin(dl, T)
        allowed_l = [0] + [t for t in range(1, ell) if M.legendre(t, ell) == M.legendre(-m, ell)]
        if (ell, m) in ALLCLASS:
            rel_sel = (chi_m == eps)
        else:
            rel_sel = (chi_m == eps) & np.isin(dl, allowed_l)
        nz = int(zero_sel[: J + 1].sum()); nr = int(rel_sel[: J + 1].sum())
        R.check((nz, nr) == TABLE1[(ell, m)][3:], f"{tag}: selected indices n <= J: {nz} (vanishing), {nr} (proportionality) -- as in Table 1")
        R.check(not A[: J + 1][zero_sel[: J + 1]].any(), f"{tag}: A_m(n) = 0 mod {ell} for all {nz} selected n <= J  [finite hypothesis of Thm 3.5]")
        R.check(not Rm[: J + 1][rel_sel[: J + 1]].any(), f"{tag}: 24m A_m(n) = (m+24n-1) p(n) mod {ell} for all {nr} selected n <= J")
        R.check(not A[zero_sel].any() and not Rm[rel_sel].any(), f"{tag}: both statements hold for all selected n <= {NMAX}")
        # diagnostic: proportionality off the allowed classes
        off = (~rel_sel) & (chi_m != 0)
        frac = float((Rm[off] != 0).mean()) if off.any() else 0.0
        R.info(f"{tag}: proportionality fails at {100 * frac:.1f}% of indices outside the allowed classes")
        cache[(ell, m)] = (A, P, Rm, chi_m)

# ---- all-class pairs (Proposition 5.1) and Corollary 5.2
for (ell, m), (Bq, Jq, cnt) in ALLCLASS.items():
    a = next(x for x in range(1, 200) if x * ell >= m and (x - ell * m) % 24 == 0)
    s = a * ell * m - 1
    w = Fraction(a + ell + 2, 2)
    N1 = 24 * ell * m * m
    bound = w * M.gamma0_index(N1) / 12
    J1 = (int(bound) - s) // 24
    A, P, Rm, chi = cache[(ell, m)]
    sel = chi[: J1 + 1] == -1
    R.check(bound == Bq and J1 == Jq and int(sel.sum()) == cnt and not Rm[: J1 + 1][sel].any(),
            f"({ell},{m}) all classes: level {N1}, Sturm bound {bound}, cutoff {J1}, {int(sel.sum())} checks, all vanish")
    n = np.arange(len(A))
    R.check(m % ell == 1 and not ((A - n % ell * P) % ell)[chi == -1].any(),
            f"({ell},{m}): m = 1 mod {ell} and A_m(n) = n p(n) mod {ell} whenever ((24n-1)/{m}) = -1, n <= {NMAX}")
import sys
sys.exit(0 if R.done() else 1)
