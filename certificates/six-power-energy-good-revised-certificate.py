"""Verify the corrected full-circle and minor-arc reflection budgets."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


SHELL = run_path(str(Path(__file__).with_name("six-power-shell-certificate.py")))
A, B, TAU, CAP = map(F, (".2905", ".09", ".004", ".11293"))
RADIUS = F(".86077")**2/2
RAW_PLANES = (("1.039", ".034", ".84118"), ("1.031", ".136", ".83708"),
              ("1.143", ".564", ".96146"), ("1.65", "8.297", "4.15093"),
              ("0", "7.84", "3.6814"), ("-.492", "7.504", "3.48989"),
              ("-.932", "7.079", "3.27957"), ("-2.328", "5.137", "2.50072"))
PLANES = [(F(a), F(b), F(c)+F(".440505")-F(".435954")) for a,b,c in RAW_PLANES]
SIEVE_FULL = F("6.7814")
SIEVE_MINOR = SIEVE_FULL - 2
FULL_CIRCLE_CAP = F("9.6")
OLD_MINOR_CAP = F("7.1")
BOUNDARY_CAP = F(".115")
ANOMALOUS_COST = F(".278")
MASS_CAP = F(".00213")
PRE_BAND_RESERVE = F(".00060922")


def check_decay_input():
    base = SHELL["BASE"]
    rho = F(".440505")
    inner = F(".8607699")
    assert inner < F(".86077") and base["entropy_lower"](inner, 32) > rho
    assert base["log_two_upper"]() < SHELL["LOG_UPPER"]
    assert F(1, 25)*(1+RADIUS+F(1, 5)) < RADIUS
    assert all((abs(s)+abs(t))/5 < c for s, t, c in PLANES)
    base["check_transfer"](PLANES, rho, 8192)
    SHELL["check_shell_exponents"](F(".786765"), rho, F(".5000004"), F(".0000001"))


def check_cutpoint_windows(count):
    critical = F(4, 9)
    window_min = critical - F(".00000005")
    window_max = critical - F(".000000025")
    old_max = critical - F(".0000001")
    old_min = SHELL["P_EXPONENT"]
    spacing = (window_max - window_min) / (2*count+1)
    selection_loss = spacing / 2
    windows = [
        (window_min + (2*j+1)*spacing, window_min + (2*j+2)*spacing)
        for j in range(count)
    ]
    assert old_min <= old_max < window_min
    assert window_min-old_max == F(".00000005")
    assert len(windows) == count
    for left, right in windows:
        assert window_min < left < right < window_max
        assert left < right-selection_loss <= right <= critical-selection_loss
    for (_, upper), (lower, _) in zip(windows, windows[1:]):
        assert lower-upper == spacing > 0
    # For sufficiently large N these two fixed positive exponent gaps give,
    # respectively, ratios greater than 3 (old cutoff) and 9 (adjacent bands).
    return min(window_min-old_max, spacing)


def squared_range(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo*lo,hi*hi), max(lo*lo,hi*hi))


def envelope(lo, hi, low_u, high_u):
    def evaluate(u):
        x = min(hi,max(lo,A*(B-u)/(4*B)))
        return (1+TAU)*u*u + (A*A+2*B-2*A*x)*u - 4*B*x*x + 2*A*B*x + B*B
    return max(evaluate(low_u),evaluate(high_u))


def certify_interval(lo, hi, test):
    stack = [(lo,hi,0)]
    count = 0
    while stack:
        left,right,depth = stack.pop()
        if test(left,right):
            count += 1
            continue
        assert depth < 25, (float(left), float(right))
        mid = (left+right)/2
        stack.extend(((left,mid,depth+1),(mid,right,depth+1)))
    return count


def good_point(lo, hi, cap):
    low_u, high_x = squared_range(lo,hi)
    y_max = min(max(c-s*lo,c-s*hi)/t for s,t,c in PLANES)
    if y_max < 0:
        return True
    top = min(RADIUS/(1+RADIUS-hi), high_x+y_max*y_max)
    return top < low_u or envelope(lo,hi,low_u,top) < cap


def phase_inequality():
    real_min, real_max, imag_max = map(F, (".8025",".815",".087"))
    assert PLANES[0][2]/PLANES[0][0] < real_max
    assert min((c-s*real_min)/t for s,t,c in PLANES if s>=0) < imag_max
    cap_hot = F(".11473")
    count = certify_interval(-F(1,2),real_max,
                             lambda l,r: good_point(l,r,cap_hot))
    count += certify_interval(-F(1,2),real_min,
                              lambda l,r: good_point(l,r,F(".11292")))
    d, sqrt3 = F(".1304"), F("1.733")
    assert sqrt3**2 > 3
    assert (1+2*real_min)*d+d*d > 1-real_min**2
    assert real_min/2-sqrt3*d/2 > F(".287")
    assert imag_max/2+sqrt3*d/2 < F(".157")
    side = F(".00244")

    def side_test(lo,hi):
        x2, top_x = squared_range(lo,hi)
        top = min(F(1)/(3-2*hi),top_x+F(".157")**2)
        return top < x2 or (CAP-envelope(lo,hi,x2,top))*x2 > side

    count += certify_interval(-F(1,2),-F(".287"),side_test)
    assert 2*(real_max**2+imag_max**2)*(cap_hot-CAP) < side
    def all_points(lo,hi):
        x2, _ = squared_range(lo,hi)
        top = F(1)/(3-2*hi)
        return top < x2 or envelope(lo,hi,x2,top) < F(".388")
    count += certify_interval(-F(1,2),F(1),all_points)
    assert F(".278") - (F(".388")-CAP) > side
    print("three-frequency rational intervals",count)


def energy_exponents():
    a,d,u = map(F,(".2735",".2505",".5"))
    assert (3*u-3*d-F(".6525"))/4 == F(".024")
    assert 2*a+F(".104") == F(".651")
    assert (3*u-3*d-F(".651"))/4 == F(".024375")
    kappa, width = F(".6354"), F(".375")
    assert kappa*SHELL["LOG_UPPER"] < F(".440505")
    density = kappa*width
    assert density == F(".238275")
    assert 3*(u-density) == F(".785175")
    assert 2*(u-density)+F(".104") == F(".62745")
    assert 2*(u-density)+F(".128") == F(".65145")
    assert density-F(".024") == F(".214275")
    saving = (density-F(".143"))/4
    exponent = 1+(F(".02375")-saving)/2
    assert exponent == F(".999965625")
    assert F(".786765")*F(".440505") > F(".5000004")*SHELL["LOG_UPPER"]
    print("two-block count, energy and sample-layer exponent",float(density),float(exponent))


def reflection_budget():
    cr = SHELL["GRID"]["upper_c0_r0"]()
    assert cr == F("1.278444")
    matrix, count = SHELL["GRID"]["TRANSFER"]["expanded_series_matrix"](40)
    assert count == 659
    major = SHELL["major_correction"](matrix,cr,A,B)
    base, increments, floor = SHELL["reflection_bounds"](A,B,SHELL["EXTRA_17"]+SHELL["EXTRA_73"])
    threshold = base+sum(increments)
    assert floor > 0
    budget = SHELL["energy_upper"](F(".75"),A,B,CAP,major,cr)
    slack = threshold-budget+TAU*(4-F("2.0272"))
    assert slack > PRE_BAND_RESERVE
    assert F("2.0272") == 2*(1+F(".0136"))
    assert B*B < CAP and SIEVE_MINOR == F("4.7814")
    full_circle = SIEVE_FULL*cr + SHELL["LOG_UPPER"]/F(".75")
    old_minor = SIEVE_MINOR*cr + SHELL["LOG_UPPER"]/F(".75")
    assert old_minor < OLD_MINOR_CAP < full_circle < FULL_CIRCLE_CAP
    assert check_cutpoint_windows(1024) > 0
    assert check_cutpoint_windows(2048) > 0
    old_boundary = (BOUNDARY_CAP-CAP)*OLD_MINOR_CAP/1024
    boundary = (BOUNDARY_CAP-CAP)*FULL_CIRCLE_CAP/2048
    assert boundary == F(".000009703125") < old_boundary
    certified_reserve = PRE_BAND_RESERVE - boundary - ANOMALOUS_COST*MASS_CAP
    assert certified_reserve == F(".000007376875")
    assert slack - boundary - ANOMALOUS_COST*MASS_CAP > certified_reserve > 0
    print("full circle upper", float(full_circle), "old minor upper", float(old_minor))
    print("pre-band reserve", float(slack), "band cost", float(boundary))
    print("reserve at mass cap", float(slack-boundary-ANOMALOUS_COST*MASS_CAP),
          "uniform rational lower bound", float(certified_reserve))


def mixed_frequency_bound():
    delta, bandwidth, modulus, family = map(F, (".238275", ".375", ".5", ".25"))
    for kappa in (F(0), F(".10"), F(".125"), F(".18"), F(".183"), delta):
        low_count = max(0, kappa+bandwidth-modulus)
        high_count = 2*bandwidth-modulus
        low_norm, high_norm = kappa-3*delta, -2*delta
        mixed = family+low_count+high_count+low_norm+high_norm
        two_low = family+2*low_count+2*low_norm
        assert mixed == kappa-F(".691375")+max(0, kappa-F(".125"))
        if kappa >= F(".125"):
            assert mixed == 2*kappa-F(".816375")
            assert two_low == 4*kappa-F("1.42965")
        assert two_low < mixed
        assert family-2*modulus < mixed
    exponent = 2*F(".183")-F(".816375")
    assert exponent == F("-.450375")
    assert F("-.45")-exponent == F(".000375")
    print("mixed-frequency exponent and strict margin", float(exponent), 0.000375)


if __name__ == "__main__":
    check_decay_input()
    phase_inequality()
    energy_exponents()
    reflection_budget()
    mixed_frequency_bound()
