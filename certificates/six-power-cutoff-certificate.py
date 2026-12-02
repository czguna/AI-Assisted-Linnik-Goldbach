"""Exact rational certificates for the six-power short cutoff."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt, prod


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def log_two_upper():
    # log 2 = 2 * atanh(1/3), with a geometric upper bound on the tail.
    return 2 * sum(F(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(10)) + F(
        9, 4 * 21 * 3**21
    )


def entropy_lower(lam, count):
    return sum(lam ** (2 * k) / ((2 * k - 1) * (2 * k)) for k in range(1, count + 1))


def mixed_series_matrix():
    moduli = [(3, 2, 2, (3,)), (5, 4, 4, (5,)), (7, 6, 3, (7,)),
              (15, 8, 4, (3, 5)), (31, 30, 5, (31,))]
    matrix = {}
    for i in range(1, 4):
        for j in range(i, 4):
            total = F(0)
            for q, phi, order, primes in moduli:
                residues = [pow(2, k, q) for k in range(order)]
                weight = 0
                for terms in product(residues, repeat=i + j):
                    h = sum(terms[:i]) - sum(terms[i:])
                    weight += prod(p - 1 if h % p == 0 else -1 for p in primes)
                total += F(weight, phi**2 * order ** (i + j))
            matrix[i, j] = matrix[j, i] = total
    return matrix


def energy_bounds(eta, a, b, h, log_upper, matrix, a_override=None):
    v = (-b, -a, F(1))
    finite = sum(v[i - 1] * v[j - 1] * matrix[i, j] for i, j in product(range(1, 4), repeat=2))
    correction = finite + (F(254, 1000) * b + F(77, 1000) * a + F(4, 100)) ** 2
    if a_override is not None:
        assert correction < a_override
        correction = a_override
    sieve = F(23907, 10000) * F(1279, 1000)
    s = 1 - a - b
    major_and_minor_over_two = (
        s**2 + correction + h * sieve
        + log_upper / eta * (F(11, 50) * b**2 + F(7, 25) * h)
    )
    return 2 * major_and_minor_over_two, 4 * s**2


def poly_mul(p, q):
    values = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            values[i + j] += x * y
    return values


def poly_sub(p, q):
    return [(p[k] if k < len(p) else 0) - (q[k] if k < len(q) else 0)
            for k in range(max(len(p), len(q)))]


def bernstein_coefficients(poly, left, width):
    degree = len(poly) - 1
    powers = [
        sum(poly[j] * comb(j, k) * left ** (j - k) * width**k for j in range(k, degree + 1))
        for k in range(degree + 1)
    ]
    return [sum(powers[k] * F(comb(i, k), comb(degree, k)) for k in range(i + 1))
            for i in range(degree + 1)]


def check_baseline(matrix, log_upper):
    eta, lam, rho, h = F(491, 500), F(419, 500), F(2059, 5000), F(137, 1000)
    assert entropy_lower(lam, 10) > rho
    assert eta * rho - F(7, 12) * log_upper == F(501, 10**7)
    r = lam**2 / 2
    upper = F(397, 500)
    assert upper**2 > r * (1 + upper)
    d = [1 + r, -1]
    q = [-F(1, 16), -F(1, 4), 1]
    p0 = poly_sub([h], poly_mul(q, q))
    p1 = poly_sub(poly_sub(poly_mul([h - F(1, 256), -F(1, 32), F(1, 4)],
                                    poly_mul(d, d)), [r**2]), poly_mul([3 * r / 16, -r / 2], d))
    left = -F(1, 2)
    width = (upper - left) / 2
    minima = [min(bernstein_coefficients(p, left, width) +
                  bernstein_coefficients(p, left + width, width)) for p in [p0, p1]]
    assert minima == [F(32315119, 62500000000), F(223593048055481, 10**18)]
    upper_energy, reflection = energy_bounds(
        eta, F(1, 4), F(1, 16), h, F(347, 500), matrix, F(13, 500)
    )
    assert upper_energy < F(18906, 10000) < reflection
    print("baseline energy", upper_energy, "margin", reflection - upper_energy, flush=True)


def arctan_series(x, count):
    return sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(count))


def trigonometric_midpoints(size, scale):
    pi = F(3141592653589793, 10**15)
    pi_error = F(1, 10**15)
    # Machin's identity, with an alternating upper and lower bound.
    lo = 16 * arctan_series(F(1, 5), 18) - 4 * arctan_series(F(1, 239), 19)
    hi = 16 * arctan_series(F(1, 5), 19) - 4 * arctan_series(F(1, 239), 18)
    assert pi < lo < hi < pi + pi_error
    assert 2**24 * pi_error.denominator < factorial(24)
    quarter = size // 4
    base = []
    for i in range(quarter):
        x = pi * F(2 * i + 1, size)
        x2 = x * x
        cos = sum((-x2) ** k / factorial(2 * k) for k in range(12))
        sin = x * sum((-x2) ** k / factorial(2 * k + 1) for k in range(12))
        base.append((cos, sin))
    pairs = []
    for j in range(4):
        for cos, sin in base:
            c, s = [(cos, sin), (-sin, cos), (-cos, -sin), (sin, -cos)][j]
            pairs.append((c * scale // 1, s * scale // 1))
    return pairs


def scaled_exp(x, scale, upper):
    """Enclose exp(x) using a rational Taylor interval and four squarings."""
    y = x / 16
    assert abs(y) <= 1
    value, term = F(1), F(1)
    for k in range(1, 17):
        term *= y / k
        value += term
    tail = F(3, factorial(17))
    estimate = (ceil_fraction(scale * (value + tail)) if upper
                else (scale * (value - tail)) // 1)
    assert estimate > 0
    for _ in range(4):
        estimate = (estimate**2 + (scale - 1 if upper else 0)) // scale
    return estimate


def check_transfer(planes, rho, size):
    trig_scale, exp_scale, vector_scale = 10**12, 10**12, 10**18
    mids = trigonometric_midpoints(size, trig_scale)
    half = size // 2
    for s, t, cutoff in planes:
        s2_t2 = (s**2 + t**2) * 10**12
        norm_upper = F(isqrt(s2_t2.numerator // s2_t2.denominator) + 1, 10**6)
        error = norm_upper * F(355, 113 * size) + (abs(s) + abs(t)) * F(2, trig_scale)
        weights = [scaled_exp((s * u + t * v) / trig_scale + error, exp_scale, True)
                   for u, v in mids]
        vector = [vector_scale] * size
        for _ in range(130):
            nxt = [weights[j] * vector[j] + weights[j + half] * vector[j + half]
                   for j in range(half)]
            peak = max(nxt)
            vector = [max(1, nxt[j // 2] * vector_scale // peak) for j in range(size)]
        cap = scaled_exp(cutoff - rho, exp_scale, False)
        assert all(weights[j // 2] * vector[j // 2]
                   + weights[j // 2 + half] * vector[j // 2 + half] <= 2 * cap * vector[j]
                   for j in range(size))
        print("transfer plane", (s, t, cutoff), "verified", flush=True)


def square_interval(left, right):
    return (0 if left <= 0 <= right else min(left**2, right**2), max(left**2, right**2))


def check_shape(lam, a, b, planes, h):
    r = lam**2 / 2
    upper = min(cutoff / s for s, t, cutoff in planes if t == 0 and s > 0)
    stack = [(-F(1, 2), upper, 0)]
    checked = 0
    while stack:
        left, right, depth = stack.pop()
        low_u, high_x2 = square_interval(left, right)
        top_u = r / (1 + r - right)
        y_max = min(max(c - s * left, c - s * right) / t for s, t, c in planes if t > 0)
        if y_max < 0 or top_u < low_u:
            continue
        high_u = min(top_u, high_x2 + y_max**2)

        def q_polynomial(x, u):
            return u**2 + (a**2 + 2 * b - 2 * a * x) * u - 4 * b * x**2 + 2 * a * b * x + b**2

        def max_at_endpoint(u):
            critical = a * (b - u) / (4 * b)
            return q_polynomial(min(right, max(left, critical)), u)

        if max(max_at_endpoint(low_u), max_at_endpoint(high_u)) <= h:
            checked += 1
        else:
            assert depth < 20, (left, right)
            mid = (left + right) / 2
            stack.extend([(left, mid, depth + 1), (mid, right, depth + 1)])
    print("polynomial interval certificate", checked, "intervals, cap", h, flush=True)


def main():
    log_upper = F(69315, 100000)
    assert log_two_upper() < log_upper
    matrix = mixed_series_matrix()
    check_baseline(matrix, log_upper)

    eta, lam, rho = F(939661, 10**6), F(853, 1000), F(4303, 10000)
    a, b, h = F(27, 100), F(19, 200), F(229, 2000)
    planes = [
        (F(1), F(0), F(8054, 10000)),
        (F(991, 1000), F(131, 1000), F(801, 1000)),
        (F(2071, 1000), F(7727, 1000), F(40014, 10000)),
        (F(0), F(8), F(37612, 10000)),
        (-F(783, 1000), F(5949, 1000), F(276, 100)),
        (-F(3), F(5196, 1000), F(26362, 10000)),
    ]
    log_upper = F(693147181, 10**9)
    assert log_two_upper() < log_upper
    assert entropy_lower(lam, 15) > rho
    rate_margin = eta * rho - F(7, 12) * log_upper
    assert rate_margin > 0
    energy, reflection = energy_bounds(eta, a, b, h, log_upper, matrix)
    assert reflection - energy > F(326, 100000)
    print("new exponent", eta, "decay margin", rate_margin,
          "energy", energy, "margin", reflection - energy, flush=True)
    check_shape(lam, a, b, planes, h)
    check_transfer(planes, rho, 2048)


if __name__ == "__main__":
    main()
