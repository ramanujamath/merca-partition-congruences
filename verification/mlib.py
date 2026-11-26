"""
mlib.py -- shared routines for the verification of
"Modular proofs of Merca's partition congruences and quadratic-character proportionalities".

All objects are built from first principles: partition numbers from Euler's product,
sigma_1 by a sieve, eta quotients from the pentagonal theorem, Legendre/Kronecker symbols,
and FFT convolution reduced modulo a small prime (exact for the sizes used).
"""
from math import gcd, isqrt
import numpy as np


# ---------------------------------------------------------------- arithmetic
def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def kronecker(a, n):
    if n == 0:
        return 1 if abs(a) == 1 else 0
    res = 1
    if n < 0:
        n = -n
        if a < 0:
            res = -res
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    if v:
        if a % 2 == 0:
            return 0
        if v % 2 and a % 8 in (3, 5):
            res = -res
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def divisors(n):
    out = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
    return sorted(out)


def prime_factors(n):
    f, d = [], 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def gamma0_index(N):
    idx = N
    for p in prime_factors(N):
        idx = idx * (p + 1) // p
    return idx


def squarefree(n):
    n = abs(n)
    return all(n % (d * d) for d in range(2, isqrt(n) + 1))


def is_fundamental(D):
    """D = 1 or a fundamental discriminant."""
    if D == 1:
        return True
    if D % 4 == 1:
        return squarefree(D)
    if D % 4 == 0:
        return (D // 4) % 4 in (2, 3) and squarefree(D // 4)
    return False


def square_class(num_factors):
    """Given a dict prime -> exponent (an integer or rational up to squares), return the
    squarefree positive integer in the same square class."""
    out = 1
    for q, e in num_factors.items():
        if e % 2:
            out *= q
    return out


# ---------------------------------------------------------------- mod-p series
def mulp(a, b, p, N=None):
    if N is None:
        N = min(len(a), len(b)) - 1
    a = np.asarray(a[: N + 1], dtype=np.int64) % p
    b = np.asarray(b[: N + 1], dtype=np.int64) % p
    h = p // 2
    af = np.where(a > h, a - p, a).astype(np.float64)
    bf = np.where(b > h, b - p, b).astype(np.float64)
    if min(len(af), len(bf)) < 64:
        return np.rint(np.convolve(af, bf)[: N + 1]).astype(np.int64) % p
    size = 1 << (len(af) + len(bf) - 2).bit_length()
    assert h * h * min(len(af), len(bf)) < 2 ** 50
    c = np.fft.irfft(np.fft.rfft(af, size) * np.fft.rfft(bf, size), size)[: N + 1]
    return np.rint(c).astype(np.int64) % p


def invp(a, p, N):
    a = np.asarray(a[: N + 1], dtype=np.int64) % p
    b = np.array([pow(int(a[0]), -1, p)], dtype=np.int64)
    n = 1
    while n < N + 1:
        n2 = min(2 * n, N + 1)
        t = (-mulp(a[:n2], b, p, n2 - 1)) % p
        t[0] = (t[0] + 2) % p
        b = mulp(b, t, p, n2 - 1)
        n = n2
    return b[: N + 1]


def powp(a, e, p, N):
    res = np.zeros(N + 1, dtype=np.int64); res[0] = 1
    base = np.asarray(a[: N + 1], dtype=np.int64) % p
    while e:
        if e & 1:
            res = mulp(res, base, p, N)
        e >>= 1
        if e:
            base = mulp(base, base, p, N)
    return res


def euler(N, p, step=1):
    """(q^step; q^step)_infinity mod p (pentagonal theorem)."""
    e = np.zeros(N + 1, dtype=np.int64)
    k = 0
    while True:
        hit = False
        for kk in ((k, -k) if k else (0,)):
            m = step * kk * (3 * kk - 1) // 2
            if m <= N:
                e[m] = (e[m] + (1 if kk % 2 == 0 else -1)) % p
                hit = True
        if not hit and k > 0:
            break
        k += 1
    return e


def partitions_mod(N, p):
    return invp(euler(N, p), p, N)


def sigma1_mod(N, p):
    s = np.zeros(N + 1, dtype=np.int64)
    for d in range(1, N + 1):
        s[d::d] += d
        if d % 4096 == 0:
            s %= p
    return s % p


def A_mod(m, N, p, P=None, S=None):
    """A_m(n) = sum_{r>=1} sigma_1(r) p(n - m r) mod p, for 0 <= n <= N."""
    if P is None:
        P = partitions_mod(N, p)
    if S is None:
        S = sigma1_mod(N // m + 1, p)
    Sm = np.zeros(N + 1, dtype=np.int64)
    Sm[m::m] = S[1: N // m + 1]
    return mulp(P, Sm, p, N)


# ---------------------------------------------------------------- exact series
def partitions_exact(N):
    p = [0] * (N + 1)
    p[0] = 1
    for n in range(1, N + 1):
        s, k = 0, 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > n:
                break
            sg = 1 if k % 2 else -1
            s += sg * p[n - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= n:
                s += sg * p[n - g2]
            k += 1
        p[n] = s
    return p


def A_exact(m, n, P):
    return sum(sum(divisors(r)) * P[n - m * r] for r in range(1, n // m + 1))


# ---------------------------------------------------------------- eta quotients
def ligozat_order(N, r, c):
    """Order of vanishing of prod eta(delta tau)^{r_delta} at the cusp 1/c of Gamma0(N),
    in the local uniformizer of that cusp (Ligozat)."""
    from fractions import Fraction
    s = sum(Fraction(gcd(c, d) ** 2 * x, d) for d, x in r.items())
    return Fraction(N, 24) * s / (gcd(c, N // c) * c)


class Report:
    def __init__(self, name):
        self.name, self.ok, self.fail = name, 0, 0
        print(f"== {name} ==")

    def check(self, cond, msg):
        if cond:
            self.ok += 1
            print(f"  [ok]   {msg}")
        else:
            self.fail += 1
            print(f"  [FAIL] {msg}")

    def info(self, msg):
        print(f"  [info] {msg}")

    def done(self):
        print(f"-- {self.name}: {self.ok} passed, {self.fail} failed")
        return self.fail == 0
