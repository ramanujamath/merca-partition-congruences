"""
check_exceptional.py -- the exceptional pairs (5,2) and (13,13), and Corollary 1.3.

(5,2):  A_2(10n+1) = A_2(10n+4) = 0 mod 5.
  * eta-quotient data for K_2 = eta(8t)^4 eta(80t)^9 eta(160t)^2 / eta(40t) and Y_2 = eta(8t)^5/eta(40t):
    weights, the mod-24 conditions, characters, and the cusp orders quoted in the manuscript;
  * the congruence F_2 = K_2 (4 Y_2 + B_2) = q^43 (q^80;q^80)^9 (q^160;q^160)^2 sum A_2(n) q^(8n) mod 5;
  * exponents of F_2 are 43 + 8n; the quartic character xi mod 16 separates the parity of n;
  * P_0(X) = 1 - X^4 and P_1(X) = 1 - (X-1)^4 select e = 0, 1 mod 5, i.e. n = 4, 1 mod 10;
  * index of Gamma_2 = 9216, Sturm bound 25344, finite range n <= 3162 with 633 selected indices;
  * the finite hypothesis and the congruence on a long range.
(13,13): Zuckerman's congruence sum p(13n+6) q^n = 11 (q^13;q^13)/(q;q)^2 mod 13,
  A_13(13n+6) = (n/2) p(13n+6) mod 13, hence A_13(169n+6) = 0.
Corollary 1.3 (modulo 13): the progressions 24 A_5(65n+r) = p(65n+r), r = 6, 32 and
  24 A_7(91n+r) = p(91n+r), r = 32, 45, 71, and the general statement (1.10).
"""
from fractions import Fraction
import numpy as np
import mlib as M

R = M.Report("exceptional pairs (5,2), (13,13) and the modulo-13 corollary")
NMAX = 1_000_000

# ------------------------------------------------------------------ (5,2)
def eta_data(N, r):
    w = Fraction(sum(r.values()), 2)
    c1 = sum(d * x for d, x in r.items())
    c2 = sum((N // d) * x for d, x in r.items())
    orders = [M.ligozat_order(N, r, c) for c in M.divisors(N)]
    return w, c1, c2, orders

rK = {8: 4, 80: 9, 160: 2, 40: -1}
rY = {8: 5, 40: -1}
wK, c1, c2, oK = eta_data(160, rK)
R.check(wK == 7 and c1 % 24 == 0 and c1 // 24 == 43 and c2 % 24 == 0, f"K_2: weight 7, q-order {c1 // 24}, mod-24 conditions hold")
R.check([int(x) for x in oK] == [4, 4, 4, 4, 8, 4, 13, 4, 15, 8, 33, 43] and min(oK) > 0,
        f"K_2 is cuspidal on Gamma0(160): orders at 1/c, c | 160: {[str(x) for x in oK]}")
wY, c1y, c2y, oY = eta_data(40, rY)
R.check(wY == 2 and c1y == 0 and c2y % 24 == 0 and [int(x) for x in oY] == [1, 1, 2, 0, 8, 0, 0, 0],
        f"Y_2: weight 2, orders at 1/c, c | 40: {[str(x) for x in oY]}")
# characters: (-1)^k prod delta^r up to squares
def sqclass(r):
    e = {}
    for d, x in r.items():
        n = d
        for q in M.prime_factors(d):
            while n % q == 0:
                n //= q
                e[q] = e.get(q, 0) + x
    return M.square_class(e)
R.check((-1) ** 7 * sqclass(rK) == -2 and sqclass(rY) == 5, "characters: K_2 has (-2/.) (conductor 8), Y_2 has (5/.) (conductor 5)")
p = 5
L = 43 + 8 * 2000
P5 = M.partitions_mod(NMAX, p)
S5 = M.sigma1_mod(NMAX, p)
e8, e40, e80, e160 = (M.euler(L, p, s) for s in (8, 40, 80, 160))
numK = M.mulp(M.mulp(M.powp(e8, 4, p, L), M.powp(e80, 9, p, L), p, L), M.powp(e160, 2, p, L), p, L)
Kser = np.zeros(L + 1, dtype=np.int64); Kser[43:] = M.mulp(numK, M.invp(e40, p, L), p, L)[: L + 1 - 43]
Yser = M.mulp(M.powp(e8, 5, p, L), M.invp(e40, p, L), p, L)
B2 = np.zeros(L + 1, dtype=np.int64); B2[0] = (1 - 5) % p
i16 = np.arange(1, L // 16 + 1); B2[16 * i16] = (-24 * S5[i16]) % p
i80 = np.arange(1, L // 80 + 1); B2[80 * i80] = (B2[80 * i80] + 5 * 24 * S5[i80]) % p
F2 = M.mulp(Kser, (4 * Yser + B2) % p, p, L)
A2 = M.A_mod(2, NMAX, p, P5, S5)
A8 = np.zeros(L + 1, dtype=np.int64); A8[0::8] = A2[: L // 8 + 1]
W2 = M.mulp(M.powp(e80, 9, p, L), M.powp(e160, 2, p, L), p, L)
rhs = np.zeros(L + 1, dtype=np.int64); rhs[43:] = M.mulp(W2, A8, p, L)[: L + 1 - 43]
R.check(not ((Yser - np.eye(1, L + 1, 0, dtype=np.int64)[0]) % p).any(), "Y_2 = 1 mod 5")
R.check(np.array_equal(F2, rhs), f"F_2 = q^43 (q^80;q^80)^9 (q^160;q^160)^2 sum A_2(n) q^(8n) mod 5 through q^{L}")
# xi: even primitive quartic character mod 16 with xi(3) = i; values on 3 and 11
units = [u for u in range(16) if u % 2]
gen = {pow(3, j, 16): j for j in range(4)}
xi = lambda e: {0: 1, 1: 1j, 2: -1, 3: -1j}[gen[e % 16]] if e % 16 in gen else (
    {0: 1, 1: 1j, 2: -1, 3: -1j}[gen[(-e) % 16]])   # even: xi(-1) = 1
R.check(xi(3) == 1j and xi(11) == -1j and xi(15) == 1 and all(xi((43 + 8 * n)) == (-1j if n % 2 == 0 else 1j) for n in range(50)),
        "xi(43+8n) = -i for even n and +i for odd n (xi even, quartic, xi(3) = i)")
P0 = lambda x: (1 - x ** 4) % 5
P1 = lambda x: (1 - (x - 1) ** 4) % 5
R.check(all(P0(x) == (1 if x == 0 else 0) and P1(x) == (1 if x == 1 else 0) for x in range(5)), "P_0, P_1 are the indicators of 0 and 1 in F_5")
sel = [n for n in range(200) if (n % 2 == 0 and (43 + 8 * n) % 5 == 0) or (n % 2 == 1 and (43 + 8 * n) % 5 == 1)]
R.check(sel == [n for n in range(200) if n % 10 in (1, 4)], "even n with 43+8n = 0 mod 5 and odd n with 43+8n = 1 mod 5 are exactly n = 4, 1 mod 10")
idx = M.gamma0_index(1280) * 4
B = 33 * idx // 12
J = (B - 43) // 8
cnt = sum(1 for n in range(J + 1) if n % 10 in (1, 4))
R.check(idx == 9216 and B == 25344 and J == 3162 and cnt == 633, f"[SL2:Gamma_2] = {idx}, Sturm bound {B}, range n <= {J}, {cnt} selected indices")
R.check(not A2[1::10][: J // 10 + 1].any() and not A2[4::10][: J // 10 + 1].any(), "finite hypothesis: A_2(n) = 0 mod 5 for all selected n <= 3162")
R.check(not A2[1::10].any() and not A2[4::10].any(), f"A_2(10n+1) = A_2(10n+4) = 0 mod 5 for all 10n+4 <= {NMAX}")

# ------------------------------------------------------------------ (13,13)
p = 13
P13 = M.partitions_mod(NMAX, p)
S13 = M.sigma1_mod(NMAX, p)
L = (NMAX - 6) // 13
P6 = P13[6::13][: L + 1]
rhsZ = (11 * M.mulp(M.euler(L, p, 13), M.invp(M.powp(M.euler(L, p), 2, p, L), p, L), p, L)) % p
R.check(np.array_equal(P6, rhsZ), f"Zuckerman: sum p(13n+6) q^n = 11 (q^13;q^13)/(q;q)^2 mod 13 through q^{L}")
A13 = M.A_mod(13, NMAX, p, P13, S13)
n = np.arange(L + 1)
R.check(np.array_equal(A13[6::13][: L + 1], (n * pow(2, -1, p) % p * P6) % p), "A_13(13n+6) = (n/2) p(13n+6) mod 13")
R.check(not A13[6::169].any(), f"A_13(169n+6) = 0 mod 13 for 169n+6 <= {NMAX}")
R.check(all(x % 13 == 0 for x in [468, 6422, 43940, 171366, 371293]) and 371293 == 13 ** 5, "Zuckerman prefactors after 11 are divisible by 13")

# ------------------------------------------------------------------ Corollary 1.3
for m in (5, 7):
    A = M.A_mod(m, NMAX, p, P13, S13)
    nn = np.arange(NMAX + 1)
    Dv = 24 * nn - 1
    T = [t for t in range(13) if M.legendre(t, 13) != 1]
    sgn = -1 if m == 5 else 1
    chi = np.array([M.legendre(int(x), m) for x in Dv % m])
    sel = (chi == sgn) & np.isin(Dv % 13, T)
    rel = (24 * m * A - (m + Dv) % 13 * P13) % 13
    R.check(sorted(T) == [0, 2, 5, 6, 7, 8, 11] and not rel[sel].any(), f"(1.10), m = {m}: 24m A_m(n) = (m+24n-1) p(n) mod 13 on all selected n <= {NMAX}")
    rs = [r for r in range(13 * m) if (24 * r - 1) % 13 == 0 and M.legendre(24 * r - 1, m) == sgn]
    R.check(rs == ([6, 32] if m == 5 else [32, 45, 71]) and all(not ((24 * A[r::13 * m] - P13[r::13 * m]) % 13).any() for r in rs),
            f"24 A_{m}({13 * m}n + r) = p({13 * m}n + r) mod 13 for r in {rs}")
import sys
sys.exit(0 if R.done() else 1)
