"""Exact constants for the shell argument and residue reflection."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


GRID = run_path(str(Path(__file__).with_name("six-power-dyadic-grid-certificate.py")))
BASE = GRID["BASE"]
RESIDUE = GRID["RESIDUE"]
LOG_UPPER = GRID["LOG_UPPER"]
P_EXPONENT = GRID["MAJOR_LOW"]
PRIMES = (3, 5, 7, 13, 31)
EXTRA_17 = [(*factors, 17) for k in range(4) for factors in combinations((3, 5, 7), k)]
EXTRA_73 = [(73,), (7, 73)]


def check_shell_exponents(eta, rho, gamma, delta):
    assert eta * rho > gamma * LOG_UPPER
    assert gamma > F(1, 2) + delta > F(1, 2)
    separation = F(5, 6) - delta
    assert eta < separation and (F(12, 5) + delta) * separation < 2
    assert separation - P_EXPONENT < P_EXPONENT
    near = F("1.48") - gamma
    far = 1 + (F(1, 2) + delta - gamma) / 2
    assert near < 1 and far < 1
    assert 4 - F(15, 2) * F(1, 2) == F(1, 4)
    assert F("2.503") == 3 - F(".497")
    print("cutoff", eta, "rho", rho, "gamma", gamma, "near", float(near),
          "far", float(far), flush=True)


def check_phase(rho, lam, inner, a, b, cap):
    assert inner < lam and BASE["entropy_lower"](inner, 32) > rho
    raw = [("1.039", ".034", ".84118"), ("1.031", ".136", ".83708"),
           ("1.143", ".564", ".96146"), ("1.65", "8.297", "4.15093"),
           ("0", "7.84", "3.6814"), ("-.492", "7.504", "3.48989"),
           ("-.932", "7.079", "3.27957"), ("-2.328", "5.137", "2.50072")]
    planes = [(F(s), F(t), F(c) + rho - F(".435954")) for s, t, c in raw]
    radius = lam**2 / 2
    right = F(".84")
    assert right**2 > radius * (1 + right)
    assert F(1, 25) * (1 + radius + F(1, 5)) < radius
    assert all((abs(s) + abs(t)) / 5 < c for s, t, c in planes)
    BASE["check_shape"](lam, a, b, [(F(1), F(0), right), *planes], cap)
    BASE["check_transfer"](planes, rho, 8192)


def normalized_profile(primes, a, b, cache):
    q = prod(primes)
    if q not in cache:
        cache[q] = [q * mass for mass in RESIDUE["signed_residue_masses"](primes, a, b)]
    return cache[q]


def primitive_profile(primes, a, b, cache):
    d = prod(primes)
    profile = [F(0)] * d
    for k in range(len(primes) + 1):
        for factors in combinations(primes, k):
            values = normalized_profile(factors, a, b, cache)
            sign = (-1) ** (len(primes) - k)
            for r in range(d):
                profile[r] += sign * values[r % len(values)]
    for p in primes:
        modulus = d // p
        assert all(sum(profile[r::modulus]) == 0 for r in range(modulus))
    return profile


def reflection_bounds(a, b, extra):
    q = prod(PRIMES)
    moduli = [prod(factors) for factors in extra]
    assert len(set(moduli)) == len(moduli) and all(q % d != 0 for d in moduli)
    base = min(RESIDUE["reflection_thresholds"](PRIMES, a, b))
    cache = {}
    profile_floor = min(normalized_profile(PRIMES, a, b, cache))
    increments = []
    for factors in extra:
        profile = primitive_profile(factors, a, b, cache)
        profile_floor += min(profile)
        increments.append(GRID["primitive_reflection_minimum"](profile))
    assert profile_floor > 0 and all(term >= 0 for term in increments)
    return base, increments, profile_floor


def major_correction(matrix, cr, a, b):
    weights = (-b, -a, F(1))
    diagonal_caps = (cr - 1, F(".0555"), F(".0136"))
    tail = []
    for i, upper in enumerate(diagonal_caps, 1):
        gap = upper - matrix[i, i]
        assert gap > 0
        bound = F(isqrt(gap * 10**18 // 1) + 1, 10**9)
        assert bound**2 > gap
        tail.append(bound)
    finite = sum(matrix[i, j] * weights[i-1] * weights[j-1]
                 for i in range(1, 4) for j in range(1, 4))
    return finite + sum(abs(w) * root for w, root in zip(weights, tail))**2


def energy_upper(eta, a, b, cap, major, cr):
    assert cap > b**2
    return (2 * (1 - a - b)**2 + 2 * major + cap * F("4.7814") * cr
            + (b**2 * P_EXPONENT + cap * (1 - P_EXPONENT)) * LOG_UPPER / eta)


def check_frozen_budget(cr):
    base, increments, floor = reflection_bounds(GRID["A"], GRID["B"], EXTRA_17)
    assert base == F(358414147924122104269, 232190115840000000000)
    assert floor > F(".1664") and sum(increments) > F(".0005478075")
    old_budget = GRID["total_energy"](F(".8387"), F(".024225781"), cr)
    new_budget = GRID["total_energy"](F(".8"), F(".024225781"), cr)
    extra = new_budget - old_budget
    gap = new_budget - base - sum(increments)
    assert F(".0026133") < extra < F(".0026134")
    assert F(".002603") < gap < F(".002604")
    print("frozen audit", float(floor), "0.8 energy increase", float(extra),
          "fixed-certificate gap", float(gap), flush=True)


def main():
    assert BASE["log_two_upper"]() < LOG_UPPER
    check_shell_exponents(F(".8"), F(".440505"), F(".507"), F(".003"))
    check_shell_exponents(F(".8"), F(".43945"), F(".507"), F(".003"))
    eta, rho, gamma, delta = map(F, (".7887", ".43945", ".50002", ".00001"))
    check_shell_exponents(eta, rho, gamma, delta)
    lam, inner, a, b, cap = map(F, (".8599553", ".8599552", ".2902", ".0901", ".112165"))
    check_phase(rho, lam, inner, a, b, cap)
    cr = GRID["upper_c0_r0"]()
    check_frozen_budget(cr)
    matrix, count = GRID["TRANSFER"]["expanded_series_matrix"](40)
    assert count == 659
    major = major_correction(matrix, cr, a, b)
    base, increments, floor = reflection_bounds(a, b, EXTRA_17 + EXTRA_73)
    threshold = base + sum(increments)
    assert sum(increments[-2:]) > F(".00008")
    print("additional denominators 73 and 511", float(sum(increments[-2:])), flush=True)
    assert floor > F(".12") and threshold > F("1.5605456")
    for exponent, slack in [(F(".8"), F(".00209")), (eta, F(".00127"))]:
        energy = energy_upper(exponent, a, b, cap, major, cr)
        assert threshold - energy > slack
        print("cutoff", exponent, "major correction", float(major), "energy", float(energy),
              "reflection threshold", float(threshold), "margin", float(threshold - energy),
              "positive profile floor", float(floor), flush=True)

    eta, rho, gamma, delta = map(F, (".788295", ".43965", ".5000003", ".0000001"))
    check_shell_exponents(eta, rho, gamma, delta)
    lam, inner, a, b, cap = map(F, (".8601099", ".8601098", ".2905", ".09", ".112239"))
    check_phase(rho, lam, inner, a, b, cap)
    major = major_correction(matrix, cr, a, b)
    base, increments, floor = reflection_bounds(a, b, EXTRA_17 + EXTRA_73)
    threshold = base + sum(increments)
    assert sum(increments[-2:]) > F(".00008")
    assert floor > F(".12") and threshold > F("1.5595776")
    energy = energy_upper(eta, a, b, cap, major, cr)
    assert threshold - energy > F(".00025")
    print("cutoff", eta, "major correction", float(major), "energy", float(energy),
          "reflection threshold", float(threshold), "margin", float(threshold - energy),
          "positive profile floor", float(floor), flush=True)


if __name__ == "__main__":
    main()
