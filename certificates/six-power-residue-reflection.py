"""Exact residue-class reflection and nonzero-lag budget checks."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


F = Fraction
BASE = run_path(str(Path(__file__).with_name("six-power-transfer-refinement.py")))
MIXED = run_path(str(Path(__file__).with_name("six-power-mixed-window-certificate.py")))


def power_orbit(q):
    residues = [1]
    residue = 2 % q
    while residue != 1:
        residues.append(residue)
        residue = 2 * residue % q
    return residues


def signed_residue_masses(primes, a, b):
    q = prod(primes)
    masses = [0] * q
    for d, reverse_mobius in BASE["squarefree_divisors"](primes):
        mobius = reverse_mobius * (-1)**len(primes)
        residues = [0] if d == 1 else power_orbit(d)
        counts = [Counter({0: 1})]
        for _ in range(3):
            next_counts = Counter()
            for x, count in counts[-1].items():
                for y in residues:
                    next_counts[(x + y) % d] += count
            counts.append(next_counts)
        signed = [
            F(counts[3][j], len(residues) ** 3)
            - a * F(counts[2][j], len(residues) ** 2)
            - b * F(counts[1][j], len(residues))
            for j in range(d)
        ]
        for j in range(q):
            masses[j] += mobius * signed[j % d]
    phi = prod(p - 1 for p in primes)
    return [mass / phi for mass in masses]


def reflection_thresholds(primes, a, b):
    q = prod(primes)
    period = len(power_orbit(q))
    denom = 10000 * period**3 * prod(p - 1 for p in primes)
    c = signed_residue_masses(primes, a, b)
    assert min(c) > 0 and sum(c) == 1 - a - b
    coeffs = [mass * denom for mass in c]
    assert all(x.denominator == 1 for x in coeffs)
    coeffs = list(map(int, coeffs))
    # A base larger than every convolution coefficient prevents carries.
    width = (q * max(coeffs)**2).bit_length() // 8 + 1
    packed = int.from_bytes(b"".join(c.to_bytes(width, "little") for c in coeffs), "little")
    convolution = memoryview((packed**2).to_bytes(2 * q * width, "little"))

    def coefficient(j):
        return int.from_bytes(convolution[j * width:(j + 1) * width], "little")

    autocorrelation = sum(c**2 for c in coeffs)
    return [F(2 * q * (autocorrelation + coefficient(j) + coefficient(j + q)), denom**2)
            for j in range(q)]


def energy_bound(eta, a, b, cap, matrix):
    tail = []
    for i, c in enumerate((".279", ".0555", ".0136"), start=1):
        remainder = F(c) - matrix[i, i]
        assert remainder > 0
        root = F(isqrt((remainder * 10**18) // 1) + 1, 10**9)
        assert root**2 > remainder
        tail.append(root)
    weights = (-b, -a, F(1))
    main = MIXED["quad"](matrix, weights) + sum(abs(w) * t for w, t in zip(weights, tail))**2
    main = F(BASE["BASE"]["ceil_fraction"](main * 10**9), 10**9)
    log_bound = F(".693147181")
    assert BASE["BASE"]["log_two_upper"]() < log_bound
    assert cap > b**2
    ell = log_bound / eta
    energy = (2 * (1 - a - b)**2 + 2 * main + b**2 * F(".44") * ell
              + cap * (F("4.7814") * F("1.279") + F(".56") * ell))
    return energy, main


def check_nine_tenths(matrix):
    eta, a, b = F(".9"), F(".3211"), F(".0801")
    old_threshold = 4 * (1 - a - b)**2
    old_gap = F(47794958815548197, 750000000000000000)
    energy, main = energy_bound(eta, a, b, F(".111"), matrix)
    assert main <= F(".025995672")
    assert energy <= old_threshold + old_gap
    thresholds = reflection_thresholds((3, 5, 7), a, b)
    remaining = [n for n in range(0, 105, 3) if thresholds[n] <= old_threshold + old_gap + F(".001")]
    assert remaining == [15, 30, 60]
    a2, b2, cap2 = F(".3479"), F(".0606"), F(".10919")
    BASE["BASE"]["check_shape"](F(".8677"), a2, b2, MIXED["PLANES"], cap2)
    energy2, main2 = energy_bound(eta, a2, b2, cap2, matrix)
    thresholds2 = reflection_thresholds((3, 5, 7), a2, b2)
    extra_margin = min(thresholds2[n] for n in remaining) - energy2
    assert extra_margin > F(".0001")
    print("0.9 for N divisible by 3", extra_margin, float(extra_margin), "second main correction", float(main2))

    gain = min(reflection_thresholds((3, 5, 7, 11, 31), a, b)) - old_threshold
    assert gain > F(".02613")
    assert F(".03759") < old_gap - gain < F(".03760")
    ell = F(".693147181") / eta
    major = old_threshold / 2 + 2 * F(".025995672") + b**2 * F(".44") * ell
    mass = F("4.7814") * F("1.279") + F(".56") * ell
    assert old_threshold + gain - major - F(".0951") * mass - F(".0159") * F("4.17") > F(".00019")
    assert F(".0328") - gain > F(".00666")
    nonzero = F(".111") * F("4.7814") * F("1.279")
    replacement = nonzero - old_gap + gain
    assert F(".64121") < replacement < F(".64122")
    assert F("6.5166") < 2 + replacement / (F(".111") * F("1.279")) < F("6.5167")
    print("0.9 uniform gain", gain, float(gain), "remaining gap", float(old_gap - gain))
    return old_gap - gain


def check_divisible_shift_weight(gap):
    even_orders = {}
    for order in range(1, 17):
        primes = BASE["prime_factors"](2**order - 1)
        for d, _ in BASE["squarefree_divisors"](primes):
            if d > 1 and d % 3 and d not in even_orders:
                even_orders[d] = (order, prod(p - 2 for p in primes if d % p == 0))
    paired_even_weight = sum(F(2, order * weight) for order, weight in even_orders.values()
                             if order % 2 == 0)
    assert paired_even_weight == F(188682713, 750407625)
    fraction = F(2, 3) + paired_even_weight / (3 * F("1.93656"))
    assert fraction == F(309510149354, 435962817081)
    # An improvement for this subfamily only would be sufficient.
    hypothetical_saving = F(".111") * F("1.279") * fraction * (F("6.7814") - F("6.406"))
    assert hypothetical_saving - gap > F(".00024")
    print("weight at 3|h", fraction, float(fraction))


def check_uniform_cutoff(matrix):
    old_rate, eta, rho, lam = map(F, (".435954", ".91675", ".441063", ".86121"))
    a, b, cap = map(F, (".2940", ".0890", ".11222"))
    previous = [
        ("1.039", ".034", ".84118"), ("1.031", ".136", ".83708"),
        ("1.143", ".564", ".96146"), ("1.65", "8.297", "4.15093"),
        ("0", "7.84", "3.6814"), ("-.492", "7.504", "3.48989"),
        ("-.932", "7.079", "3.27957"), ("-2.328", "5.137", "2.50072"),
    ]
    planes = [(s, t, c + rho - old_rate) for s, t, c in map(lambda row: tuple(map(F, row)), previous)]
    assert BASE["BASE"]["entropy_lower"](lam, 32) > rho
    assert eta * rho > F(7, 12) * F(".693147181")
    right = F(".84")
    assert right**2 > lam**2 / 2 * (1 + right)
    BASE["BASE"]["check_shape"](lam, a, b, [(F(1), F(0), right), *planes], cap)
    energy, major = energy_bound(eta, a, b, cap, matrix)
    threshold = min(reflection_thresholds((3, 5, 7, 31), a, b))
    margin = threshold - energy
    assert margin > F(".00019")
    lower_energy_cutoff = F(".916730")
    rational_cutoff = F(".916731")
    assert BASE["log_bounds"](F(2))[0] > F(".693147180")
    assert lower_energy_cutoff * rho < F(7, 12) * F(".693147180")
    assert rational_cutoff * rho > F(7, 12) * F(".693147181")
    energy_at_lower_cutoff, _ = energy_bound(lower_energy_cutoff, a, b, cap, matrix)
    assert threshold - energy_at_lower_cutoff > F(".00019")
    print("uniform cutoff", eta, rho, "major correction", float(major),
          "threshold", threshold, "energy", energy, "margin", margin, float(margin))
    print("certified rational cutoff", rational_cutoff,
          "uniform budget margin near the rate limit", float(threshold - energy_at_lower_cutoff))


def main():
    matrix, moduli = BASE["expanded_series_matrix"](32)
    assert moduli == 289
    assert 1 + matrix[1, 1] > F("1.26664")
    gap = check_nine_tenths(matrix)
    check_divisible_shift_weight(gap)
    check_uniform_cutoff(matrix)


if __name__ == "__main__":
    main()
