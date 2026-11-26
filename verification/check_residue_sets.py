"""
check_residue_sets.py -- the residue sets R_{ell,m} of (1.3), Proposition 1.5, Remark 1.4.

  * R_{ell,m} from the character rule; its size (m-1 or (m-1)/2);
  * completeness: for each pair, the set of ALL residues r mod ell*m for which
    A_m(ell m n + r) = 0 mod ell for every ell m n + r <= NMAX is computed directly and compared
    with R_{ell,m}.  (So the character rule is exactly the set of vanishing classes, nothing more.)
  * the corrected (5,11) list and the counterexample A_11(22) = 59, A_11(44) = 13380;
  * R_{7,5} = {1,12,22,26}.
"""
import numpy as np
import mlib as M

R = M.Report("residue sets R_{ell,m}")
PAIRS = {5: [7, 11, 13, 17, 23, 31, 37, 41, 47, 61, 71], 7: [5, 13, 19, 29, 43], 11: [23], 13: [5, 7]}
NMAX = 1_000_000


def Rset(ell, m):
    eps = M.legendre(-1, m) * M.legendre(m, ell)
    T = [(-m) % ell] if ell == 13 else [0, (-m) % ell]
    return sorted(r for r in range(ell * m) if (24 * r - 1) % ell in T and M.legendre(24 * r - 1, m) == eps)


for ell, ms in PAIRS.items():
    P = M.partitions_mod(NMAX, ell)
    S = M.sigma1_mod(NMAX, ell)
    for m in ms:
        rs = Rset(ell, m)
        size = m - 1 if ell in (5, 7, 11) else (m - 1) // 2
        A = M.A_mod(m, NMAX, ell, P, S)
        mod = ell * m
        vanish = sorted(r for r in range(mod) if not A[r::mod].any())
        R.check(len(rs) == size and vanish == rs,
                f"({ell},{m}): |R| = {len(rs)}; the classes r mod {mod} with A_m({mod}n+r) = 0 for all n <= {NMAX // mod} are exactly R")
P = M.partitions_exact(60)
R.check(Rset(5, 11) == [0, 4, 9, 10, 15, 20, 29, 40, 44, 54], f"R_(5,11) = {Rset(5, 11)}")
R.check(M.A_exact(11, 22, P) == 59 and P[11] == 56 and M.A_exact(11, 44, P) == 13380,
        "A_11(22) = p(11) + sigma_1(2) p(0) = 56 + 3 = 59 (not 0 mod 5); A_11(44) = 13380 = 0 mod 5")
R.check(Rset(7, 5) == [1, 12, 22, 26], f"R_(7,5) = {Rset(7, 5)}")
import sys
sys.exit(0 if R.done() else 1)
