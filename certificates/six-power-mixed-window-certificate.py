"""Rational energy checks for the seven-direction good region at eta=0.9."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


REF = run_path(str(Path(__file__).with_name("six-power-transfer-refinement.py")))
BASE = REF["BASE"]
PLANES = [tuple(map(F, row)) for row in [
    ("1.08", "0", "0.88847"),
    ("1.071", "0.141", "0.88347"),
    ("1.951", "9.808", "4.92556"),
    ("-0.589", "8.981", "4.19549"),
    ("-1.044", "7.932", "3.69168"),
    ("-1.812", "6.761", "3.17734"),
    ("-5.275", "6.015", "3.47046"),
]]


def check_sector(a, b, lam, cap, right, y_limit, u_limit):
    """Use endpoint convexity in U and the exact vertex bound in x."""
    r = lam**2 / 2
    stack = [(-F(1, 2), right, 0)]
    verified = 0
    while stack:
        left, right, depth = stack.pop()
        u_lower, x2_upper = BASE["square_interval"](left, right)
        y_upper = min([y_limit] + [
            max(cutoff - s * left, cutoff - s * right) / t
            for s, t, cutoff in PLANES if t > 0
        ])
        if y_upper < 0:
            continue
        u_upper = min(u_limit, r / (1 + r - right), x2_upper + y_upper**2)
        if u_upper < u_lower:
            continue

        def upper_at(u):
            vertex = a * (b - u) / (4 * b)
            x = min(right, max(left, vertex))
            return u**2 + (a**2 + 2 * b - 2 * a * x) * u - 4 * b * x**2 + 2 * a * b * x + b**2

        if max(upper_at(u_lower), upper_at(u_upper)) <= cap:
            verified += 1
        else:
            assert depth < 20, (left, right)
            middle = (left + right) / 2
            stack.extend([(left, middle, depth + 1), (middle, right, depth + 1)])
    print("sector cap", cap, "intervals", verified)


def quad(matrix, v):
    return sum(v[i - 1] * v[j - 1] * matrix[i, j] for i, j in product(range(1, 4), repeat=2))


def main():
    a, b, lam = map(F, ("0.3211", "0.0801", "0.8677"))
    core, small, full = map(F, ("0.0951", "0.0871", "0.111"))
    check_sector(a, b, lam, core, F("0.75"), F("0.33"), F(1))
    check_sector(a, b, lam, small, F("0.42"), F(1), F("0.42") ** 2)

    matrix, count = REF["expanded_series_matrix"](32)
    assert count == 289
    tail_roots = []
    for i, cap in enumerate(map(F, ("0.279", "0.0555", "0.0136")), start=1):
        remaining = cap - matrix[i, i]
        assert remaining > 0
        root = F(isqrt((remaining * 10**18) // 1) + 1, 10**9)
        assert root**2 > remaining
        tail_roots.append(root)
    v = (-b, -a, F(1))
    main = quad(matrix, v) + sum(abs(c) * root for c, root in zip(v, tail_roots)) ** 2
    main_upper = F("0.025995672")
    assert main < main_upper

    eta, log_upper = F("0.9"), F("0.693147181")
    assert BASE["log_two_upper"]() < log_upper
    ell = log_upper / eta
    mass = F("4.7814") * F("1.279") + F("0.56") * ell
    reflection = 4 * (1 - a - b)**2
    major = reflection / 2 + 2 * main_upper + b**2 * F("0.44") * ell
    gap = major + full * mass - reflection
    assert gap == F(47794958815548197, 750000000000000000)
    assert reflection - (major + core * mass + (full - core) * F("2.53")) > F("0.00013")
    assert reflection - (major + small * mass + (full - small) * F("3.88")) > 0
    print("main correction upper bound", main_upper)
    print("remaining normalized cap gap", gap, float(gap))
    print("sufficient outer-sector mass", F("2.53"))
    print("sufficient mass above radius 0.42", F("3.88"))


if __name__ == "__main__":
    main()
