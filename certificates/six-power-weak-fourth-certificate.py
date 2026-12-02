"""Exact constants for the near/far minor-arc proof."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


RESIDUE = run_path(str(Path(__file__).with_name("six-power-residue-reflection.py")))
LOG_UPPER = F(".693147181")
LOG_LOWER = F(".693147180")


def check_arcs(major_low, split, sharp_scale, smoothing, gamma):
    smoothed_cutoff = F(".449")
    assert F(4, 9) < smoothed_cutoff < F(9, 20)
    assert smoothed_cutoff < split < F(1, 2)
    near = max(2 - major_low, F(11, 10) + split) - gamma
    far = (3 - smoothed_cutoff - gamma) / 2
    assert max(near, far, sharp_scale, smoothing) < 1
    buffer_power = 1 + smoothed_cutoff - split
    assert 1 - sharp_scale * (1 - smoothed_cutoff) < split
    assert sharp_scale * smoothing > buffer_power
    assert F(3) - 2 * smoothed_cutoff + F(".03") < 3 - smoothed_cutoff
    assert F(37, 15) < 3 - smoothed_cutoff
    assert 4 - F(15, 2) * smoothed_cutoff > 0
    return near, far


def check_sharper_cutoff(reference, matrix):
    lower, cutoff = F(".874182"), F(".874183")
    a, b, cap, rho, lam = map(F, (".2965", ".0872", ".111576", ".440505", ".86077"))
    selection_loss = F(1, 10**7)
    major_low = F(4, 9) - 2 * selection_loss
    gamma = 1 - major_low + F(1, 10**8)
    assert lower * rho < F(5, 9) * LOG_LOWER
    assert cutoff * rho > gamma * LOG_UPPER
    near, far = check_arcs(major_low, F(".455"), F(".998"), F(".9995"), gamma)
    old_planes = [
        ("1.039", ".034", ".84118"), ("1.031", ".136", ".83708"),
        ("1.143", ".564", ".96146"), ("1.65", "8.297", "4.15093"),
        ("0", "7.84", "3.6814"), ("-.492", "7.504", "3.48989"),
        ("-.932", "7.079", "3.27957"), ("-2.328", "5.137", "2.50072"),
    ]
    delta = rho - F(".435954")
    planes = [(s, t, c + delta) for s, t, c in map(lambda row: tuple(map(F, row)), old_planes)]
    assert all(c + delta - rho == c - F(".435954") for _, _, c in map(
        lambda row: tuple(map(F, row)), old_planes
    ))
    assert reference["BASE"]["entropy_lower"](lam, 32) > rho
    right = F(".84")
    assert right**2 > lam**2 / 2 * (1 + right)
    reference["BASE"]["check_shape"](lam, a, b, [(F(1), F(0), right), *planes], cap)
    threshold = min(RESIDUE["reflection_thresholds"]((3, 5, 7, 31), a, b))
    energy, major = RESIDUE["energy_bound"](lower, a, b, cap, matrix)
    margin = threshold - energy
    assert margin > F(".00026")
    print("sharper cutoff", cutoff, "rho", rho, "near and far exponents", near, far)
    print("main correction", major, "threshold", threshold, "energy bound", energy,
          "uniform margin below limit", margin, float(margin))


def main():
    reference = RESIDUE["BASE"]
    assert reference["BASE"]["log_two_upper"]() < LOG_UPPER
    assert reference["log_bounds"](F(2))[0] > LOG_LOWER
    matrix, moduli = reference["expanded_series_matrix"](32)
    assert moduli == 289
    a, b, cap, rho = map(F, (".2834", ".0917", ".1118", ".435954"))
    threshold = min(RESIDUE["reflection_thresholds"]((3, 5, 7, 31), a, b))
    assert threshold == F(5915770216293878213, 3732480000000000000)
    gamma = F(".5602")
    assert F(".9") * rho > gamma * LOG_UPPER
    near, far = check_arcs(F(".44"), F(".46"), F(".995"), F(".9975"), gamma)
    assert (near, far) == (F(".9998"), F(".9954"))
    energy, _ = RESIDUE["energy_bound"](F(".9"), a, b, cap, matrix)
    assert energy == F(1172257789979614333, 750000000000000000)
    margin = threshold - energy
    assert margin == F(255828776155407308809, 11664000000000000000000)
    assert margin > F(".0219")
    lower, upper, base_rate = F(".890374"), F(".890375"), F(".56")
    assert lower * rho < base_rate * LOG_LOWER
    assert upper * rho > base_rate * LOG_UPPER
    energy_at_lower, _ = RESIDUE["energy_bound"](lower, a, b, cap, matrix)
    assert threshold - energy_at_lower > F(".0213")
    print("eta=0.9", "near and far exponents", near, far, "reflection margin", margin, float(margin))
    print("fixed-certificate cutoff", upper, "budget below limit", float(threshold - energy_at_lower))
    check_sharper_cutoff(reference, matrix)


if __name__ == "__main__":
    main()
