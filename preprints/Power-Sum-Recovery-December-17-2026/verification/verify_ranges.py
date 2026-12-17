"""Compare the proposed degrees with full admissible input tables (Python 3.9+)."""
from collections import Counter
from itertools import count
from math import factorial, gcd, lcm
import json

from verify_degree import sample, solvable, split, val


def all_inputs(m, D, B, h, prefix=()):
    # Sorted extensions enumerate every multiset once. Every digit increases.
    for x in count(prefix[-1] if prefix else 1):
        u = prefix + (x,)
        row = sample(u, m, D, B, h)
        if row is None:
            break
        yield u, row
        yield from all_inputs(m, D, B, h, u)


def predicted(m, D, B, h, factors, table, stats):
    k = (m + h) // (h + 1)
    L = (B - 1) // D
    mu = max(r for r in range(1, k + 1) if any(
        (r - 1) * (h + 1) * b + r * val(D, p) + val(factorial(r - 1), p) < m * b
        for p, b in factors))
    nu = min(mu, L - 1)
    if (m == 3 and L == 2 and 3 * B > 8 * D and h == 0
            and any(2 * val(D, p) - val(2, p) < b for p, b in factors)):
        nu = 2
        stats["amendments"] += 1
    if (m + 1) // gcd(m + 1, D) != 2 or B % 4 != 2:
        return nu, nu
    a = val(m + 1, 2)
    t = next(r for r in count(1) if a * r + val(factorial(r), 2) >= m)
    stats["factorial_savings"] += t < (m + a - 1) // a
    # Test the full table after changing variables, independently of the row cutoff.
    changed = [(w, target) for _, (_, w, target) in table]
    can_decode = solvable(changed, t - 1, 2, m)
    if m * B > t * D * 2**m:
        assert not can_decode
        stats["large_binary"] += 1
        return nu, None
    small = [(z, target) for u, (z, _, target) in table
             if len(u) <= t and u[-1] <= 2]
    stats["binary_tests"] += 1
    e = next((j for j in range(t) if solvable(small, j, 2, m)), None)
    assert (e is not None) == can_decode
    return nu, None if e is None else max(e, nu)


def check_case(m, D, B, h, stats):
    factors = list(split(B))
    table = list(all_inputs(m, D, B, h))
    expected = predicted(m, D, B, h, factors, table, stats)
    for column, degree in enumerate(expected, 1):
        points = [(row[0], row[column]) for _, row in table]

        def fits(e):
            return all(solvable(points, e, p, b * m) for p, b in factors)

        # On n nodes, monic division by their product reduces every degree to < n.
        if degree is None:
            assert not fits(len(table) - 1), (m, D, B, h, expected)
            stats["impossible"] += 1
        else:
            assert fits(degree), (m, D, B, h, column, degree)
            assert not degree or not fits(degree - 1), (m, D, B, h, column, degree)
            stats["constants"] += degree == 0
    stats["parameter_sets"] += 1
    stats["multisets"] += len(table)
    if (m, D, B, h) == (7, 420, 7698, 0):
        assert len(table) == 19 and expected[1] is None
        residues = {}
        for _, (z, _, target) in table:
            assert residues.setdefault(z % 128, target % 128) == target % 128
        stats["collision_free_failure"] += 1
    return expected[1] is not None


def check_degree_increase():
    """Check the quadratic correction directly, without expanding large powers."""
    m, D, h, B = 15, 360360, 14, 787218442
    modulus = B**m
    scale = B**(h + 1)
    assert D * 2**m // m < B <= D * (2**m + 1) // m
    assert 2 * D < B <= D * 3**m // m
    y, _, target = sample((2,), m, D, B, h)
    points = [(y, target)]
    z1, _, first = sample((1,), m, D, B, h)
    z = 0
    for i in range(1, (B - 1) // D + 1):
        z = (z + z1 - scale * z * z1) % modulus
        points.append((z, i * first))
    for z, target in points:
        assert (z - target) % (modulus >> m) == 0
        assert (z - 32 * z * (z - y) - target) % (1 << m) == 0
    assert not solvable(points, 1, 2, m)
    assert solvable(points, 2, 2, m)
    return len(points)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks.")
    stats = Counter()
    for m in range(2, 10):
        d = lcm(*range(1, m + 1))
        for D in sorted({d, 2 * d, 3 * d}):
            bases = {j * D + offset for j in range(1, m + 3)
                     for offset in range(-3, 4) if j * D + offset > D}
            if m == 3:
                bases.update(range(D + 1, 6 * D + 1))
            if m == 7 and D == d:
                bases.update(j * D * 2**m // m + offset
                             for j in range(1, 4) for offset in range(-6, 23, 4))
            for B in sorted(bases):
                feasible = {check_case(m, D, B, h, stats)
                            for h in sorted({0, 1, m - 1})}
                assert len(feasible) == 1, (m, D, B)
                stats["height_comparisons"] += 1
    assert all(stats[k] for k in ("amendments", "binary_tests", "large_binary",
                                  "constants", "collision_free_failure", "factorial_savings"))
    stats["degree_increase_inputs"] = check_degree_increase()
    print(json.dumps(dict(status="PASS", **stats), indent=2))
