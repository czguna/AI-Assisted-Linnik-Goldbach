"""Exact arithmetic for the fixed-rate grid and reflection argument."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from runpy import run_path


OLD = run_path(str(Path(__file__).with_name("six-power-weak-fourth-certificate.py")))
RESIDUE = OLD["RESIDUE"]
TRANSFER = RESIDUE["BASE"]
BASE = TRANSFER["BASE"]
A, B, CAP, RHO = map(F, (".2965", ".0872", ".111576", ".440505"))
LOG_UPPER = OLD["LOG_UPPER"]
MAJOR_LOW = F(4, 9) - F(2, 10**7)


def check_grid_and_arcs(eta, gamma, s, block, smoothing):
    split, small_q = F(".47"), F(".36")
    assert eta <= F(".85") and eta * RHO > gamma * LOG_UPPER
    assert F(4, 9) < s < split < F(1, 2)
    assert small_q + split == F(".83") and F("2.401") * (small_q + split) < 2
    assert small_q < MAJOR_LOW
    measure_gain = min(1 - 2 * split, 1 + small_q - split - eta)
    near = max(2 - MAJOR_LOW, F("1.1") + split) - gamma - measure_gain
    far = (3 - s - gamma) / 2
    assert max(near, far, block, smoothing) < 1
    assert block * smoothing > 1 + s - split
    assert 1 - block * (1 - s) < split
    assert 3 - 2 * s + F(".03") < 3 - s and F(37, 15) < 3 - s
    assert 4 - F(15, 2) * s > 0
    print("cutoff", eta, "gamma", gamma, "near", float(near),
          "far including endpoints", float(max(far, block, smoothing)), flush=True)


def check_phase():
    raw = [("1.039", ".034", ".84118"), ("1.031", ".136", ".83708"),
           ("1.143", ".564", ".96146"), ("1.65", "8.297", "4.15093"),
           ("0", "7.84", "3.6814"), ("-.492", "7.504", "3.48989"),
           ("-.932", "7.079", "3.27957"), ("-2.328", "5.137", "2.50072")]
    planes = [(F(s), F(t), F(c) + RHO - F(".435954")) for s, t, c in raw]
    lam, inner = F(".86077"), F(".8607699")
    assert inner < lam and BASE["entropy_lower"](inner, 32) > RHO
    radius = lam**2 / 2
    right = F(".84")
    assert right**2 > radius * (1 + right)
    assert F(1, 25) * (1 + radius + F(1, 5)) < radius
    assert all((abs(s) + abs(t)) / 5 < c for s, t, c in planes)
    real_point = F(4, 5)
    assert (1 + radius - real_point) * real_point**2 < radius
    assert all(s * real_point < c for s, _, c in planes)
    assert F("4.7814") * (real_point / (2 - real_point))**2 > 2
    BASE["check_shape"](lam, A, B, [(F(1), F(0), right), *planes], CAP)
    BASE["check_transfer"](planes, RHO, 8192)
    TRANSFER["check_markov_obstruction"](LOG_UPPER)
    x = F(".814")
    assert (x**2 - A * x - B)**2 > CAP


def upper_c0_r0():
    limit, scale = 100_000, 10**20
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p) // p + 1)
    upper = scale
    for p in range(3, limit + 1):
        if sieve[p]:
            denominator = (p - 1)**2
            upper = (upper * (denominator - 1) + denominator - 1) // denominator
    assert F(upper, scale) * F("1.93656") < F("1.278444")
    return F("1.278444")


def major_correction(matrix, cr):
    weights = (-B, -A, F(1))
    tail = []
    for i, bound in enumerate((cr - 1, F(".0555"), F(".0136")), 1):
        remaining = bound - matrix[i, i]
        assert remaining > 0
        root = F(isqrt(remaining * 10**18 // 1) + 1, 10**9)
        assert root**2 > remaining
        tail.append(root)
    return (sum(matrix[i, j] * weights[i-1] * weights[j-1]
                for i in range(1, 4) for j in range(1, 4))
            + sum(abs(weight) * root for weight, root in zip(weights, tail))**2)


def total_energy(eta, correction, cr):
    ell = LOG_UPPER / eta
    assert CAP > B**2
    return (2 * (1 - A - B)**2 + 2 * correction
            + CAP * F("4.7814") * cr + (B**2 * MAJOR_LOW + CAP * (1 - MAJOR_LOW)) * ell)


def primitive_profile(primes, profiles):
    d = prod(primes)
    answer = [F(0)] * d
    for k in range(len(primes) + 1):
        for factors in combinations(primes, k):
            e = prod(factors)
            if e not in profiles:
                profiles[e] = RESIDUE["signed_residue_masses"](factors, A, B)
            profile = profiles[e]
            sign = (-1)**(len(primes) - k)
            for r in range(d):
                answer[r] += sign * e * profile[r % e]
    return answer


def primitive_reflection_minimum(profile):
    d = len(profile)
    denominator = lcm(*(x.denominator for x in profile))
    integers = [int(x * denominator) for x in profile]
    assert sum(integers) == 0
    least = min(integers)
    shifted = [x - least for x in integers]
    width = (d * max(shifted)**2).bit_length() // 8 + 1
    packed = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in shifted), "little")
    data = memoryview((packed**2).to_bytes(2*d*width, "little"))

    def coefficient(j):
        return int.from_bytes(data[j*width:(j+1)*width], "little")

    squares = sum(x*x for x in integers)
    minimum = min(coefficient(t) + coefficient(t+d) for t in range(d))
    return F(2 * (squares + minimum - d * least**2), d * denominator**2)


def check_base_profile(primes, profile):
    q = prod(primes)
    orbit = RESIDUE["power_orbit"](q)
    period = len(orbit)
    counts = [int(gcd(r, q) == 1) for r in range(q)]
    phi = sum(counts)
    powers = []
    for _ in range(3):
        previous = counts
        counts = [0] * q
        for shift in orbit:
            counts = [x + y for x, y in zip(counts, previous[-shift:] + previous[:-shift])]
        powers.append(counts)
    assert all(profile[r] == F(powers[2][r], phi * period**3)
               - A * F(powers[1][r], phi * period**2)
               - B * F(powers[0][r], phi * period) for r in range(q))


def check_reflection():
    primes = (3, 5, 7, 13, 31)
    q = prod(primes)
    thresholds = RESIDUE["reflection_thresholds"](primes, A, B)
    minimum = F(358414147924122104269, 232190115840000000000)
    assert q == 42315 and min(thresholds) == thresholds[11] == minimum
    profile = RESIDUE["signed_residue_masses"](primes, A, B)
    check_base_profile(primes, profile)
    profile_floor = q * min(profile)
    increment, cache = F(0), {}
    for k in range(4):
        for small_factors in combinations((3, 5, 7), k):
            profile = primitive_profile((*small_factors, 17), cache)
            profile_floor += min(profile)
            increment += primitive_reflection_minimum(profile)
    assert profile_floor > F(".1664")
    assert increment > F(".0005478075")
    return minimum, increment


def main():
    assert BASE["log_two_upper"]() < LOG_UPPER
    assert TRANSFER["log_bounds"](F(2))[0] > OLD["LOG_LOWER"]
    check_grid_and_arcs(F(".85"), F(".539"), F(".465"), F(".9976"), F(".9976"))
    check_grid_and_arcs(F(".841838"), F(".5350001"), F(".465"), F(".9976"), F(".9976"))
    check_grid_and_arcs(F(".8387"), F(".533001"), F(".467"), F(".999"), F(".999"))
    check_phase()
    threshold, increment = check_reflection()
    cr = upper_c0_r0()
    matrix32, _ = TRANSFER["expanded_series_matrix"](32)
    matrix40, count = TRANSFER["expanded_series_matrix"](40)
    assert count == 659
    old = total_energy(F(".85"), major_correction(matrix32, F("1.279")), F("1.279"))
    assert F(".00049728") < old - threshold < F(".00049730")
    correction = major_correction(matrix40, cr)
    assert correction < F(".024225781")
    upper_correction = F(".024225781")
    print("moduli", count, "threshold", threshold, "projected increment", float(increment), flush=True)
    for eta, basic_slack, projected_slack in (
        (F(".85"), F(".00018027"), F(".00072808")),
        (F(".841838"), None, F(".00021127")),
        (F(".8387"), None, F(".00000990")),
    ):
        energy = total_energy(eta, upper_correction, cr)
        if basic_slack is not None:
            assert threshold - energy > basic_slack
        assert threshold + increment - energy > projected_slack
        print("cutoff", eta, "energy <", float(energy),
              "projected slack >", projected_slack, flush=True)


if __name__ == "__main__":
    main()
