"""Independent check of the six Baruah-Sarma congruences, straight from the product.

F(q) = R(q)^5 / R(q^5) = prod_{n>=1} (1-q^n)^{a(n)} with
a(n) = 5*chi5(n) - chi5(n/5) (second term only when 5 | n),
where R(q) = (q;q^5)(q^4;q^5) / ((q^2;q^5)(q^3;q^5)).
Coefficients are computed modulo 24 = lcm(3, 8); no identity from the paper is used.
Usage: python3 direct_check.py [N]   (default N = 30000)
"""
import sys
import numpy as np
N = int(sys.argv[1]) if len(sys.argv) > 1 else 30000
MOD = 24
def chi5(n): return {1: 1, 2: -1, 3: -1, 4: 1}.get(n % 5, 0)

def times_one_minus(a, n):          # a * (1 - q^n)
    b = a.copy(); b[n:] -= a[:-n]; return b % MOD
def div_one_minus(a, n):            # a / (1 - q^n): cumulative sums along stride n
    L = -(-len(a) // n) * n
    b = np.zeros(L, dtype=np.int64); b[:len(a)] = a
    b = np.cumsum(b.reshape(-1, n), axis=0) % MOD
    return b.reshape(-1)[:len(a)]

def series(sign):
    a = np.zeros(N + 1, dtype=np.int64); a[0] = 1
    for n in range(1, N + 1):
        e = sign * (5 * chi5(n) - (chi5(n // 5) if n % 5 == 0 else 0))
        for _ in range(abs(e)):
            a = times_one_minus(a, n) if e > 0 else div_one_minus(a, n)
    return a

C, D = series(1), series(-1)
# sanity: F * F^{-1} = 1
prod = np.convolve(C[:300], D[:300])[:300] % MOD
assert prod[0] == 1 and not prod[1:].any()
for name, E in (('C', C), ('D', D)):
    for m, r, p in ((27, 18, 3), (16, 12, 4), (32, 28, 8)):
        idx = np.arange(r, N + 1, m)
        bad = idx[E[idx] % p != 0]
        print(f"{name}({m}n+{r}) = 0 mod {p}: {len(idx)} values checked, failures {list(bad[:5])}")
        assert len(bad) == 0
print("PASS: all six congruences hold for n <=", N)
