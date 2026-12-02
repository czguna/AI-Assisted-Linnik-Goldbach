"""Exact parameter selection for the short-offset six-power stage theorem."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import count
from math import ceil


RHO = F(".440505")
HALF = F(1, 2)
P_STAR = F(4, 9) - F(".0000002")


def log_two_bounds(terms):
    lower = 2 * sum(F(1, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(terms))
    upper = lower + F(9, 4 * (2 * terms + 1) * 3 ** (2 * terms + 1))
    return lower, upper


def choose(eta):
    if not 0 < eta <= F(".8"):
        raise ValueError("eta must be at most 0.8 and strictly above the stage endpoint")
    for terms in count(1):
        lower, upper = log_two_bounds(terms)
        if 2 * eta * RHO <= lower:
            raise ValueError("eta must be strictly above log(2)/(2*rho)")
        if 2 * eta * RHO > upper:
            margin = eta * RHO / upper - HALF
            delta = min(margin / 4, (F(5, 6) - eta) / 4, F(".001"))
            return terms, HALF + 2 * delta, delta, upper


def verify(eta, gamma, delta, log_upper):
    assert HALF + delta < gamma < eta * RHO / log_upper
    assert eta < F(5, 6) - delta
    assert F(5, 6) - delta - 2 * P_STAR < F("-.0555")
    assert 1 + F(5, 6) - delta - 2 * P_STAR < F(".95")
    density_a = F(12, 5) + delta / 2
    theta = F(5, 6) - delta / 2
    gap = 2 - density_a * theta
    assert gap == F(47, 60) * delta + delta * delta / 4 > 0
    assert 2 - density_a / 2 > 0
    near = max(1 + F(".46"), F(".1") + 3 * F(".46")) - gamma
    far = 1 + (HALF + delta - gamma) / 2
    assert near < 1 and far < 1
    return density_a, gap, near, far


def decimal(value):
    with localcontext() as ctx:
        ctx.prec = 25
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eta", type=F, default=F(".786765"))
    args = parser.parse_args()
    eta = args.eta
    lower, upper = log_two_bounds(32)
    assert F(".786764259838078239") < lower / (2 * RHO)
    assert upper / (2 * RHO) < F(".786764259838078240")
    sample_eta, sample_gamma, sample_delta = F(".786765"), F(".5000004"), F(".0000001")
    _, sample_gap, sample_near, sample_far = verify(
        sample_eta, sample_gamma, sample_delta, upper
    )
    sample_margin = sample_eta * RHO / upper - sample_gamma
    assert sample_margin > F("7.03835e-8")
    assert sample_near == F(".9799996") and sample_far == F(".99999985")
    print("reference values", *(decimal(v) for v in (sample_margin, sample_gap, sample_far)))
    try:
        terms, gamma, delta, log_upper = choose(eta)
    except ValueError as exc:
        parser.error(str(exc))
    density_a, gap, near, far = verify(eta, gamma, delta, log_upper)
    density_logs = 14
    c1 = ceil(2 * (16 + density_logs + 5) / gap)
    c2 = ceil(F(16 + density_logs + 5) / (2 - density_a / 2))
    modes = ceil(density_a * c1) + density_logs + 2
    print("eta", eta, "log series terms", terms)
    print("gamma", gamma, "delta", delta)
    print("density gap", decimal(gap), "near exponent", decimal(near), "far exponent", decimal(far))
    print("fixed logarithmic parameters C1, C2, k", c1, c2, 4 * modes + 32)


if __name__ == "__main__":
    main()
