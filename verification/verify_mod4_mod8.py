# Article: Six congruences for a Rogers--Ramanujan quotient and its reciprocal
# Submitted to: Bulletin of the Belgian Mathematical Society - Simon Stevin
# Complete listing included in the manuscript's computational appendix.

"""Exact Sturm certificate for the four 2-adic congruences.

Requires Python 3 and NumPy. Run without -O, so assertions remain enabled.
The modularity proof and subgroup index are in Sections 2 and 4 of the manuscript.
"""
import json
import math
import numpy as np

LEVEL = 14400
WEIGHT = 64
INDEX = 2 * LEVEL * 3 // 2 * 4 // 3 * 6 // 5
BOUND = WEIGHT * INDEX // 12
DEGREE = (32 * BOUND - 640) // 24
MOD = 16 # Keep one extra bit before dividing the sum/difference by 2.
assert (INDEX, BOUND, DEGREE) == (69120, 368640, 491493)


def chi5(n):
    return {1: 1, 2: -1, 3: -1, 4: 1}.get(n % 5, 0)


def sparse(step=1, kind='euler'):
    terms = []
    if kind == 'cube':
        # Jacobi: f_step^3 = sum (-1)^n (2n+1) q^{step*n(n+1)/2}.
        for n in range(math.isqrt(2 * DEGREE // step) + 2):
            k = step * n * (n + 1) // 2
            if k <= DEGREE:
                terms.append((k, ((-1 if n % 2 else 1) * (2*n+1)) % MOD))
    else:
        limit = math.isqrt(2 * DEGREE // (3 * step)) + 3
        for n in range(-limit, limit + 1):
            k = step * n * (3 * n - 1) // 2
            if k <= DEGREE:
                c = -1 if n % 2 else 1
                if kind == 'theta':
                    c *= chi5(6 * n - 1)
                if c:
                    terms.append((k, c))
    return terms


def times(a, terms):
    cap = (MOD - 1) * sum(abs(c) for _, c in terms)
    assert cap < 2**63
    out = np.zeros(DEGREE + 1, dtype=np.int64)
    for k, c in terms:
        out[k:] += c * a[:DEGREE + 1 - k]
    assert int(np.max(np.abs(out))) <= cap
    return out % MOD


def product(a, factors):
    for step, kind in factors:
        a = times(a, sparse(step, kind))
    return a


def add(out, a, shift, coefficient):
    out[shift:] = (out[shift:] + coefficient * a[:DEGREE + 1 - shift]) % MOD


unit = np.zeros(DEGREE + 1, dtype=np.int64)
unit[0] = 1
# f_5^122 = f_40^8 f_20^8 f_10^8 f_5^10 (mod 16).
base = unit.copy()
for step in (40, 20, 10, 5):
    kinds = ['cube', 'cube', 'euler', 'euler']
    if step == 5:
        kinds = ['cube', 'cube', 'cube', 'euler']
    base = product(base, [(step, kind) for kind in kinds])

# f_5^128 = f_80^8 (mod 16).
S = 2 * product(unit, [(80, kind) for kind in
                       ['cube', 'cube', 'euler', 'euler']]) % MOD
T = np.zeros(DEGREE + 1, dtype=np.int64)
add(S, product(base, [(1, 'cube'), (25, 'cube')]), 2, 25)
add(S, product(base, [(1, 'euler')]*2 + [(25, 'cube'), (25, 'euler')]), 3, 50)
add(S, product(base, [(1, 'euler'), (25, 'cube')] + [(25, 'euler')]*2), 4, 125)
theta_base = times(base, sparse(kind='theta'))
add(T, product(theta_base, [(1, 'cube')] + [(25, 'euler')]*2), 1, -10)
add(T, product(theta_base, [(1, 'euler')]*2 + [(25, 'cube')]), 2, -25)
add(T, product(theta_base, [(1, 'euler'), (25, 'cube'), (25, 'euler')]), 3, -75)
assert np.all((S + T) % 2 == 0)
A_C = ((S + T) % 16) // 2
A_D = ((S - T) % 16) // 2

for name, a in [('C', A_C), ('D', A_D)]:
    for progression, residue, modulus, projector in [(16, 12, 4, 4), (32, 28, 8, 8)]:
        failures = []
        checked = 0
        for k in range(BOUND + 1):
            if k % projector != 1:
                continue
            h = 32*k - 640
            if h < 0 or h % 24:
                continue
            j = h // 24
            assert j % progression == residue
            checked += 1
            if a[j] % modulus:
                failures.append((k, j, int(a[j] % modulus)))
        print(json.dumps({'sequence': name, 'progression': progression,
                          'residue': residue, 'modulus': modulus,
                          'sturm_bound': BOUND, 'computed_degree': DEGREE,
                          'nonautomatic_coefficients_checked': checked,
                          'failures': failures}))
        assert not failures

# Eta criteria for sum terms and the integer-weight factors of difference terms.
eta_terms = [({120:128}, 64), ({120:122,24:3,600:3},64),
             ({120:122,24:2,600:4},64), ({120:122,24:1,600:5},64),
             ({120:122},61), ({24:2,600:2},2), ({600:4},2)]
for exponents, weight in eta_terms:
    assert sum(exponents.values()) == 2*weight
    assert all(LEVEL % d == 0 and e >= 0 for d,e in exponents.items())
    assert sum(d*e for d,e in exponents.items()) % 24 == 0
    assert sum((LEVEL//d)*e for d,e in exponents.items()) % 24 == 0
    v = math.prod(d**e for d,e in exponents.items())
    assert math.isqrt(v)**2 == v
assert all(LEVEL % (m*m) == 0 and (LEVEL//m) % 5 == 0 for m in (4,8))
assert all(x*x % 8 == 1 for x in (1,3,5,7))

# Polynomial congruences used to reduce the infinite products.
for exponent, step, power, modulus in [(128,16,8,16),(64,8,8,16),
                                     (32,4,8,16),(16,2,8,16),(128,32,4,8)]:
    for j in range(exponent+1):
        left = (-1)**j * math.comb(exponent,j)
        right = (-1)**(j//step)*math.comb(power,j//step) if j%step==0 else 0
        assert (left-right) % modulus == 0

# Independent exact expansion of f_5^128 F^{+/-1} from its original product.
M = 1000
exact = []
for sign in (1,-1):
    b = [0]*(M+1)
    for d in range(1,M+1):
        exponent = (128 if d%5==0 else 0) + sign*(5*chi5(d)-(chi5(d//5) if d%5==0 else 0))
        for n in range(d,M+1,d):
            b[n] -= d*exponent
    a = [1]
    for n in range(1,M+1):
        numerator = sum(b[k]*a[n-k] for k in range(1,n+1))
        assert numerator % n == 0
        a.append(numerator//n)
    exact.append(a)
for n in range(M+1):
    assert int(S[n]) == (exact[0][n]+exact[1][n]) % 16
    assert int(T[n]) == (exact[0][n]-exact[1][n]) % 16
    assert int(A_C[n]) == exact[0][n] % 8
    assert int(A_D[n]) == exact[1][n] % 8
print('PASS: all four projected forms vanish at their required moduli through the Sturm bound.')
print('PASS: eta criteria, projector hypotheses, polynomial reductions, and independent product audit through degree 1000.')
