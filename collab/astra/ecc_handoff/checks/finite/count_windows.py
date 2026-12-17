"""Abstract integer loop counts for the manuscript's affine-window schedules.

No curve, field element, logarithm, or instance-specific input is used.
The displayed logarithms summarize integers computed by exact comparisons.
"""

from math import isqrt, log2, prod


N = 259
REFERENCE_BITS = 128


def ceiling_log(x, base=2):
    assert x > 0 and base > 1
    if base == 2:
        return (x - 1).bit_length()
    k, v = 0, 1
    while v < x:
        v *= base
        k += 1
    return k


def ceiling_root(x, degree):
    a, b = 0, 1
    while b**degree < x:
        b *= 2
    while b - a > 1:
        c = (a + b) // 2
        if c**degree < x:
            a = c
        else:
            b = c
    assert (b - 1)**degree < x <= b**degree
    return b


def ceiling_sqrt_ratio(a, b):
    return 1 + isqrt((a - 1) // b)


def parameters():
    a = ceiling_sqrt_ratio(N, 1)
    lg = ceiling_log(N)
    d1 = ceiling_sqrt_ratio(12 * N, lg)
    d2 = ceiling_sqrt_ratio(2 * N, lg)
    b = 2**(2 * ((N + 2 * a - 1) // (2 * a))) + 1
    assert (a, d1, d2, b) == (17, 19, 8, 65537)
    g1, g2 = ((a + d - 1) // d for d in (d1, d2))
    # Nearest positive integer to sqrt((17/40)*lg/2).
    assert 80 < 4 * 17 * lg < 9 * 80
    gr = 1
    ar = d2 * gr
    br = 2**(2 * ((N + 2 * ar - 1) // (2 * ar))) + 1
    assert (g1, g2, ar, br) == (1, 3, 8, 2**34 + 1)
    return b**g1, b**g2, br**gr


def schedule(lengths, *, appendix=False, precision_bits=0, mass_bits=0):
    axes = len(lengths)
    assert axes > 0 and min(lengths) >= 1
    t0 = precision_bits + mass_bits + axes + 32
    a0 = 1 << ((ceiling_log(4 * t0) + 1) // 2)
    assert (a0 // 2)**2 < 4 * t0 <= a0**2
    scales = [ceiling_log(2 * a0 * L, N if appendix else 2) for L in lengths]
    groups = prod(1 + 2 * j for j in scales)
    base = precision_bits + mass_bits + 5 * axes + ceiling_log(groups)
    if appendix:
        lam = base + 2 * ceiling_log(N) + 40
        l0 = 256 * N**2 * lam
        p = (16 + 2 * ceiling_log(N)) * l0
        short = axes
    else:
        lam = base + 32
        l0 = 1024 * lam
        p = 16 * l0
        short = 2 * axes
    r = p + mass_bits + 20 * axes + 32
    big_j = 8 * r**2
    l1 = 8 * (p + mass_bits + ceiling_log((8 * big_j)**axes) + 32)
    p_min = 64 * big_j + 4 * l1
    # P' ranges from p_min through p_min+l1. This is the smallest
    # half-open upper endpoint of the positive short coordinate.
    b0 = p_min
    w0 = 2 * b0
    a = ceiling_root(w0, 5)
    a += a % 2
    t = a**2 + 1
    h = short * 16 * t**2 // 12
    first = short * b0**2 + 1
    second = h + 1
    # Every table has at least its prescribed range in the full DFT,
    # even after ignoring the factors 8 times the number of tests.
    assert first * second > 2**REFERENCE_BITS
    # Fixed point of W -> 40 W^(3/5) is 40^(5/2).
    floor_w = ceiling_root(40**5, 2)
    assert w0 >= floor_w == 10120
    terminal_cube = (floor_w + 1)**short
    steps = 0
    while 3**steps * ceiling_log(w0) > 5**steps:
        steps += 1
    # Nonzero DFT terms even after trimming trailing zeros of the shell.
    # The origin ball and every one of the mandatory shells are present.
    assert steps >= 8
    active_filters = steps + 1
    robust = (8 * active_filters - 1)**active_filters * first * (16 * short + 1)**steps
    assert robust > 2**190
    calls = groups * 2**axes * (l0 + 1) * (l1 + 1)
    return dict(v=axes, m=short, A0=a0, J=tuple(sorted(set(scales))),
                NG=groups, l0=l0, l1=l1, P=p, Pmin=p_min, first=first, second=second,
                pair=first * second, cube=terminal_cube, nodes=calls, steps=steps,
                active=robust, unpruned=calls * terminal_cube * robust)


def main():
    y1, y2, yr = parameters()
    large = 2**255 + 1
    assert y1**15 <= large <= 2**256 + 2**129 + 1 < y1**16
    assert y2**5 <= large <= 2**256 + 2**129 + 1 < y2**6
    assert yr**7 <= large <= 2**256 + 2**129 + 1 < yr**8
    profiles = [
        ("one_v1", [1], False),
        ("one_app", [1], True),
        ("v1_15", [y1] * 15, False),
        ("main_16", [y2] * 16, False),
        ("main_18", [y2] * 16 + [large, large], False),
        ("main_zero_removed_12", [y2] * 12, False),
        ("app_16", [yr] * 16, True),
        ("app_18", [yr] * 16 + [large, large], True),
    ]
    for name, lengths, appendix in profiles:
        record = schedule(lengths, appendix=appendix)
        print(name, {k: record[k] for k in ('v', 'm', 'A0', 'J', 'NG', 'l0', 'l1', 'P', 'Pmin', 'steps')})
        print("  log2", {k: round(log2(record[k]), 4)
                          for k in ('NG', 'nodes', 'first', 'second', 'pair', 'cube', 'active', 'unpruned')})
        print("  excess", {k: round(log2(record[k]) - REFERENCE_BITS, 4)
                            for k in ('nodes', 'pair', 'cube', 'active', 'unpruned')})
        if not name.startswith('one'):
            assert record['nodes'] > 2**REFERENCE_BITS
        if name == 'one_app':
            assert record['first'] > 2**REFERENCE_BITS
    print("All integer checks passed.")


if __name__ == "__main__":
    main()
