"""Reproduce the Brownian ring bounds with integer arithmetic (Python 3.10+)."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
import json


BEADS = (0, 0, 1, 0, 1, 1)
N = len(BEADS)
SCALE = 10**20


def cells(pairs):
    """Return count, total displacement, forward and reverse integer weights."""
    result = {}
    for start, first in enumerate(BEADS):
        current = {(start, first): (1, 0, 1, 1)}
        for _ in range(pairs):
            following = defaultdict(lambda: [0, 0, 0, 0])
            for (i, word), (number, displacement, forward, reverse) in current.items():
                # In two microscopic steps, a stay has two lifts with equal weights.
                for jump, count, f, r in ((-1, 1, 1, 9), (0, 2, 6, 6), (1, 1, 9, 1)):
                    j = (i + jump) % N
                    entry = following[j, 2 * word + BEADS[j]]
                    entry[0] += count * number
                    entry[1] += count * (displacement + 2 * jump * number)
                    entry[2] += f * forward
                    entry[3] += r * reverse
            current = following
        for (end, word), entry in current.items():
            result[start, end, word] = entry
    return result


def brute(pairs):
    """Independent single-step enumeration without the lazy six-site chain."""
    result = defaultdict(lambda: [0, 0, 0, 0])
    for start, color in enumerate(BEADS):
        for path in product((-1, 1), repeat=2 * pairs):
            pos = 2 * start
            word = color
            for t, step in enumerate(path, start=1):
                pos = (pos + step) % (2 * N)
                if t % 2 == 0:
                    word = 2 * word + BEADS[pos // 2]
            entry = result[start, pos // 2, word]
            right = path.count(1)
            entry[0] += 1
            entry[1] += sum(path)
            entry[2] += 3**right
            entry[3] += 3**(len(path) - right)
    return result


def by_word(full):
    words = defaultdict(lambda: [0, 0, 0, 0])
    for (_, _, word), entry in full.items():
        total = words[word]
        for i, value in enumerate(entry):
            total[i] += value
    return words


def score_bounds(entries, normalizer):
    # Bound the normalized sum of squared conditional mean scores outwards.
    floor_sum = 0
    error = 0
    for number, displacement, _, _ in entries:
        low, remainder = divmod(SCALE * displacement**2, number)
        floor_sum += low
        error += bool(remainder)
    return (Fraction(floor_sum, SCALE * normalizer),
            Fraction(floor_sum + error, SCALE * normalizer))


def log_bounds(x):
    """Rigorous fixed-point bounds on ln(x), by range reduction and atanh."""
    if x == 1:
        return 0, 0
    if x < 1:
        low, high = log_bounds(1 / x)
        return -high, -low
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < (1 << exponent):
        exponent -= 1
    y = x / (1 << exponent)
    low, high = unit_log(y)
    return low + exponent * LOG2[0], high + exponent * LOG2[1]


def unit_log(y):
    # 1 <= y <= 2. With z=(y-1)/(y+1), terms are positive; z <= 1/3.
    z = (y - 1) / (y + 1)
    term = z
    total = 0
    for k in range(23):
        total += (2 * SCALE * term) // (2 * k + 1)
        term *= z * z
    # Dropping <1 per term costs at most 23 scale units. The tail is <1.
    assert 2 * SCALE * Fraction(1, 3)**47 / (47 * (1 - Fraction(1, 9))) < 1
    return total, total + 24


LOG2 = unit_log(Fraction(2))


def divergence_bounds(entries, normalizer, log_cache):
    low = high = 0
    for _, _, forward, reverse in entries:
        ratio = Fraction(forward, reverse)
        if ratio not in log_cache:
            log_cache[ratio] = log_bounds(ratio)
        lo, hi = log_cache[ratio]
        low += forward * lo
        high += forward * hi
    return Fraction(low, normalizer * SCALE), Fraction(high, normalizer * SCALE)


def perron_upper(pairs, full, words):
    # A nonnegative entrywise majorant on a fixed denominator.
    matrix = [[0] * N for _ in range(N)]
    for (i, j, word), (_, _, _, reverse) in full.items():
        _, _, f, r = words[word]
        matrix[i][j] += -((-SCALE * reverse * f) // (16**pairs * r))
    vector = [1] * N
    for _ in range(12):
        update = [sum(a * b for a, b in zip(row, vector)) for row in matrix]
        bound = max(Fraction(y, SCALE * x) for y, x in zip(update, vector))
        vector = update
    return bound


def report():
    for h in (1, 3, 6):
        assert cells(h) == brute(h)
    short = by_word(cells(3))
    # Leading zero is implicit because the word length is fixed at four.
    assert short[int("0101", 2)][2:] == [1089, 361]
    delta = Fraction(short[int("0101", 2)][2] - short[int("1010", 2)][2], N * 16**3)
    assert 6 * delta == Fraction(3, 4)**6 - Fraction(1, 4)**6
    h = 12
    k = 2 * h
    full = cells(h)
    words = by_word(full)
    for w, (n, s, f, r) in words.items():
        reversed_w = int(format(w, f"0{h+1}b")[::-1], 2)
        assert words[reversed_w] == [n, -s, r, f]
    assert sum(x[0] for x in words.values()) == N * 4**h
    assert sum(x[2] for x in words.values()) == N * 16**h
    weak_low, _ = score_bounds(words.values(), N * 4**h * k)
    _, weak_high = score_bounds(full.values(), N * 4**h * k)
    # Log evaluations with a compact exact independent error bound.
    cache = {}
    dl, _ = divergence_bounds(words.values(), N * 16**h, cache)
    _, du = divergence_bounds(full.values(), N * 16**h, cache)
    rho = perron_upper(h, full, words)
    _, rho_log_high = log_bounds(rho)
    finite_low = (dl - Fraction(rho_log_high, SCALE)) / k
    finite_high = du / k
    assert weak_low > Fraction(642, 10000) and weak_high < Fraction(3319, 10000)
    assert finite_low > Fraction(391, 10000) and finite_high < Fraction(1547, 10000)
    return {
        "microscopic_steps_per_block": k,
        "binary_words": len(words),
        "endpoint_word_cells": len(full),
        "direct_path_cross_checks_pairs": [1, 3, 6],
        "four_bit_probability_difference_p_3_4": str(delta),
        "weak_drive_fraction_lower_approx": float(weak_low),
        "weak_drive_fraction_upper_approx": float(weak_high),
        "p_3_4_nats_per_step_lower_approx": float(finite_low),
        "p_3_4_nats_per_step_upper_approx": float(finite_high),
        "certified_by_rational_comparisons": True,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
