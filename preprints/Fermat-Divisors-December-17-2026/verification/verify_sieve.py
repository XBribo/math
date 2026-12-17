"""Recompute the residue sieve in the paper. Python 3.8+, standard library."""
from math import isqrt

PERIOD = 12
LIMIT = 2**27

def primes():
    for p in range(3, 450, 2):
        if 64 * (2**PERIOD - 1) % (p - 1) == 0:
            if all(p % k for k in range(2, isqrt(p) + 1)):
                yield p

def sieve(n):
    # A wheel for the first five primes avoids storing a long candidate list.
    modulus, residues = 8, [1]
    for p in primes():
        z = pow(2, 2**(n - 1) - 2, p)
        squares = {j*j % p for j in range(p)}
        good = [((s*s - 64)*z + 4*s) % p in squares for s in range(p)]
        if p <= 13:
            residues = [x for a in residues for x in range(a, modulus*p, modulus)
                        if good[x % p]]
            modulus *= p
            if p == 13:
                candidates = [x for a in residues for x in range(a, LIMIT, modulus)
                              if x > 8]
        else:
            candidates = [x for x in candidates if good[x % p]]
            if not candidates:
                return p
    raise ArithmeticError((n, candidates[:10]))

if __name__ == '__main__':
    expected = (337, 211, 181, 181, 193, 157, 211, 241, 281, 211, 157, 449, 337)
    for n, reference in enumerate(expected, start=6):
        answer = sieve(n)
        if answer != reference:
            raise ArithmeticError((n, reference, answer))
        print(f'n={n:2d}    first empty at p={answer}')
    print('Verified all 13 rows of the boundary sieve.')
