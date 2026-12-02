"""Rational checks for a refined cutoff and a large-deviation obstruction."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


BASE = run_path(str(Path(__file__).with_name("six-power-cutoff-certificate.py")))


def decimal_tuple(s, t, c):
    return tuple(F(x) for x in (s, t, c))


def check_candidate(eta, rho, lam, a, b, h, planes, matrix, log_upper):
    assert BASE["entropy_lower"](lam, 32) > rho
    rate_margin = eta * rho - F(7, 12) * log_upper
    assert rate_margin > 0
    energy, threshold = BASE["energy_bounds"](eta, a, b, h, log_upper, matrix)
    print("eta", eta, "rho", rho, "rate margin", rate_margin,
          "energy", energy, "reflection margin", threshold - energy, flush=True)
    BASE["check_shape"](lam, a, b, planes, h)
    BASE["check_transfer"](planes, rho, 4096)
    return threshold - energy


def log_bounds(x):
    assert x > 0
    t = (x - 1) / (x + 1)
    count = 100
    value = 2 * sum(t ** (2 * k + 1) / (2 * k + 1) for k in range(count))
    error = 2 * abs(t) ** (2 * count + 1) / ((2 * count + 1) * (1 - t * t))
    return value - error, value + error


def entropy_lower(p):
    return -p * log_bounds(p)[1] - (1 - p) * log_bounds(1 - p)[1]


def check_markov_obstruction(log_upper):
    # The binary transition bits form a stationary two-state Markov chain.
    p, q = F("0.0556"), F("0.31")
    stationary = p / (1 - q + p)
    entropy = (1 - stationary) * entropy_lower(p) + stationary * entropy_lower(q)
    assert log_upper - entropy < F("0.4484")
    transitions = ((1 - p, p), (1 - q, q))
    size, scale = 4096, 10**12
    midpoint_sum = F(0)
    weights_sum = F(0)
    for i, (cosine, _) in enumerate(BASE["trigonometric_midpoints"](size, scale)):
        bits = [(i >> k) & 1 for k in reversed(range(12))]
        changes = [u ^ v for u, v in zip(bits, bits[1:])]
        weight = (stationary if changes[0] else 1 - stationary) / 2
        for u, v in zip(changes, changes[1:]):
            weight *= transitions[u][v]
        midpoint_sum += cosine * weight / scale
        weights_sum += weight
    assert weights_sum == 1
    mean_lower = midpoint_sum - F(355, 113 * size) - F(2, scale)
    assert mean_lower > F("0.814")
    x = F("0.814")
    assert (x * x - F("0.27") * x - F("0.095")) ** 2 > F("0.1145")
    print("Markov mean > 0.814 and entropy cost < 0.4484", flush=True)


def prime_factors(n):
    factors = []
    p = 3
    while p * p <= n:
        if n % p == 0:
            factors.append(p)
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        factors.append(n)
    return factors


def squarefree_divisors(primes):
    return [(prod(group), (-1) ** (len(primes) - k))
            for k in range(len(primes) + 1) for group in combinations(primes, k)]


def expanded_series_matrix(cap):
    """All odd squarefree moduli of multiplicative order at most cap."""
    moduli = {1: (1, [])}
    for k in range(1, cap + 1):
        primes = prime_factors(2**k - 1)
        for d, _ in squarefree_divisors(primes):
            if d not in moduli:
                moduli[d] = (k, [p for p in primes if d % p == 0])
    pairs = [(i, j) for i in range(1, 4) for j in range(i, 4)]
    probabilities = {}
    for d, (k, _) in moduli.items():
        residues = [pow(2, n, d) for n in range(k)]
        counts = [Counter({0: 1})]
        for _ in range(3):
            next_count = Counter()
            for x, num in counts[-1].items():
                for y in residues:
                    next_count[(x + y) % d] += num
            counts.append(next_count)
        probabilities[d] = [
            F(sum(value * counts[j][x] for x, value in counts[i].items()), k ** (i + j))
            for i, j in pairs
        ]
    values = [F(0)] * len(pairs)
    for q, (_, primes) in moduli.items():
        if q == 1:
            continue
        phi = prod(p - 1 for p in primes)
        for divisor, mobius in squarefree_divisors(primes):
            factor = F(divisor * mobius, phi**2)
            for j, probability in enumerate(probabilities[divisor]):
                values[j] += factor * probability
    matrix = {}
    for (i, j), value in zip(pairs, values):
        matrix[i, j] = matrix[j, i] = value
    return matrix, len(moduli) - 1


def check_expanded_cutoff(log_upper, base_matrix):
    base, count = expanded_series_matrix(5)
    assert count == 5 and base == base_matrix
    matrix, count = expanded_series_matrix(32)
    assert count == 289
    upper = list(map(F, ["0.279", "0.0555", "0.0136"]))
    scale = 10**9
    tail_roots = []
    for i, bound in enumerate(upper, start=1):
        tail = bound - matrix[i, i]
        assert tail > 0
        tail_roots.append(F(isqrt((tail * scale**2) // 1) + 1, scale))
        assert tail_roots[-1] ** 2 > tail

    eta, rho, lam = F("0.927474"), F("0.435954"), F("0.8574")
    a, b, h = F("0.2834"), F("0.0917"), F("0.11180")
    v = (-b, -a, F(1))
    main_bound = sum(v[i - 1] * v[j - 1] * matrix[i, j]
                     for i, j in product(range(1, 4), repeat=2))
    main_bound += sum(abs(c) * root for c, root in zip(v, tail_roots)) ** 2
    main_upper = F(BASE["ceil_fraction"](main_bound * 10**9), 10**9)
    reflection = 4 * (1 - a - b) ** 2
    energy = (reflection / 2 + 2 * (main_upper + h * F("2.3907") * F("1.279")
              + log_upper / eta * (F("0.22") * b**2 + F("0.28") * h)))
    assert reflection - energy > F("0.00049")
    assert BASE["entropy_lower"](lam, 32) > rho
    rate_margin = eta * rho - F(7, 12) * log_upper
    assert rate_margin > 0
    print("expanded eta", eta, "rho", rho, "rate margin", rate_margin,
          "main correction cap", main_upper, "energy", energy,
          "reflection margin", reflection - energy, flush=True)
    planes = [decimal_tuple(*row) for row in [
        ("1.039", "0.034", "0.84118"),
        ("1.031", "0.136", "0.83708"),
        ("1.143", "0.564", "0.96146"),
        ("1.65", "8.297", "4.15093"),
        ("0", "7.84", "3.6814"),
        ("-0.492", "7.504", "3.48989"),
        ("-0.932", "7.079", "3.27957"),
        ("-2.328", "5.137", "2.50072"),
    ]]
    x_bound = F("0.83")
    assert x_bound**2 > lam**2 / 2 * (1 + x_bound)
    BASE["check_shape"](lam, a, b, [(F(1), F(0), x_bound)] + planes, h)
    BASE["check_transfer"](planes, rho, 8192)
    return matrix[1, 1]


def check_small_moment_model(planes, base_matrix, a11_lower):
    """Check a feasible Gram model for the masked moment upper bounds at eta=0.9."""
    a, b, lam = map(F, ("0.3211", "0.0801", "0.8677"))
    eta = F("0.9")
    r = lam**2 / 2
    x_y_mass = [
        (F("0.822"), F(0), F(3, 4) * F("6.45")),
        (F("0.045"), F("0.466"), F(1, 4) * F("6.45")),
    ]
    moments = [F(0)] * 6
    energy = F(0)
    for x, y, mass in x_y_mass:
        u = x * x + y * y
        assert u * (1 + r - x) < r
        assert u * (3 - 2 * x) <= 1
        assert all(s * x + t * y <= cutoff for s, t, cutoff in planes)
        for i, factor in enumerate((1, x, 2 * x * x - u, u, x * u, u * u)):
            moments[i] += mass * factor
        energy += mass * (u**2 + (a**2 + 2 * b - 2 * a * x) * u
                          - 4 * b * x**2 + 2 * a * b * x + b**2)
    log_lower = F("0.69314")
    assert log_bounds(F(2))[0] > log_lower
    assert moments[0] < F("4.7814") * (1 + a11_lower) + F("0.56") * log_lower / eta
    assert all(moment < F("4.7814") * F(7, 8) for moment in moments[1:])
    v = (-b, -a, F(1))
    finite_major = sum(v[i - 1] * v[j - 1] * base_matrix[i, j]
                       for i, j in product(range(1, 4), repeat=2))
    excess = energy + 2 * finite_major - 2 * (1 - a - b)**2
    assert excess > F("0.0328")
    print("eta=0.9 Gram model excess", excess, flush=True)


def main():
    matrix = BASE["mixed_series_matrix"]()
    log_upper = F("0.693147181")
    assert BASE["log_two_upper"]() < log_upper

    refined = [
        ("1.04", "0", "0.84014"),
        ("1.038", "0.068", "0.83914"),
        ("1.059", "0.211", "0.86134"),
        ("1.561", "7.846", "3.92668"),
        ("0", "8", "3.75801"),
        ("-0.458", "6.985", "3.24969"),
        ("-0.914", "6.94", "3.21577"),
        ("-2.296", "5.543", "2.67009"),
    ]
    margin = check_candidate(
        F("0.931974"), F("0.433849"), F("0.8557"), F("0.2804"), F("0.092"),
        F("0.11182"), [decimal_tuple(*row) for row in refined], matrix, log_upper,
    )
    assert margin > F("0.00065")

    test_nine_tenths = [
        ("1.08", "0", "0.88847"),
        ("1.071", "0.141", "0.88347"),
        ("1.951", "9.808", "4.92556"),
        ("-0.589", "8.981", "4.19549"),
        ("-1.044", "7.932", "3.69168"),
        ("-1.812", "6.761", "3.17734"),
        ("-5.275", "6.015", "3.47046"),
    ]
    margin = check_candidate(
        F("0.9"), F("0.4493"), F("0.8677"), F("0.3211"), F("0.0801"),
        F("0.111"), [decimal_tuple(*row) for row in test_nine_tenths], matrix, log_upper,
    )
    assert margin < -F("0.07")
    check_markov_obstruction(log_upper)
    a11_lower = check_expanded_cutoff(log_upper, matrix)
    check_small_moment_model([decimal_tuple(*row) for row in test_nine_tenths], matrix, a11_lower)


if __name__ == "__main__":
    main()
