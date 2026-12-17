"""Exact distribution checks for Section 2, no large-volume inference."""

from fractions import Fraction as F
from itertools import product
from collections import Counter


def law(values, probabilities):
    mass = F(1)
    for x, p in zip(values, probabilities, strict=True):
        mass *= p if x else 1 - p
    return mass


def check_bernoulli(a, b, wrong=False):
    p = a * b
    A = a / (1 + a)
    B = b / (1 + b)
    if wrong:
        B = b
    pmf = Counter()
    # Exact enumeration of two-by-two bulk with four boundary increments.
    for values in product(range(2), repeat=8):
        prob = law(values, [A, A, B, B, p, p, p, p])
        H = [[0] * 3 for _ in range(3)]
        H[1][0] = values[0]
        H[2][0] = sum(values[:2])
        H[0][1] = values[2]
        H[0][2] = sum(values[2:4])
        for i, j in product([1, 2], repeat=2):
            H[i][j] = max(
                H[i - 1][j],
                H[i][j - 1],
                H[i - 1][j - 1] + values[4 + 2 * (i - 1) + j - 1],
            )
        top = [H[i + 1][2] - H[i][2] for i in range(2)]
        right = [H[2][j + 1] - H[2][j] for j in range(2)]
        pmf[tuple(top + right)] += prob
    return all(pmf[t] == law(t, [A, A, B, B]) for t in product(range(2), repeat=4))


def geometric(a, b):
    # For outputs x,y the bulk increment equals min(x,y), the two
    # boundary increments differ by x-y. Sum their common minimum exactly.
    p = a * b
    for x, y in product(range(13), repeat=2):
        c = min(x, y)
        pair = (1 - a) * (1 - b) * a ** (x - c) * b ** (y - c) / (1 - a * b)
        assert pair * (1 - p) * p**c == (1 - a) * a**x * (1 - b) * b**y
    return 169


def exponents():
    scale = F(1, 100)
    assert 3 - 12 * 5 * scale > 0
    assert 2 * scale < F(1, 12) and 1 - 4 * scale > 0
    assert F(15, 16) < F(99, 100) ** 2
    assert F(1, 7) - F(4, 64) > F(3, 40)
    # Four removed marks, five free coordinates and five inserted
    # marks with two free coordinates each, q=h^2.
    assert -5 + 10 - 2 == 3


if __name__ == "__main__":
    exponents()
    k = 0
    for a, b in [(F(1, 2), F(1, 3)), (F(1, 13), F(4, 7)), (F(1, 1000), F(1, 250))]:
        assert check_bernoulli(a, b)
        assert not check_bernoulli(a, b, True)
        k += geometric(a, b)
    print(
        "Three exact joint Bernoulli frontier laws; three wrong-odds controls rejected"
    )
    print(k, "geometric output masses; scale and interval constants passed")
