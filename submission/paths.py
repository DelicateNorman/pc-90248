"""Finite diagnostics for the structural path assertions. Not a limit test."""

from itertools import combinations
from functools import lru_cache
from heapq import heappush, heappop
from random import Random
from collections import Counter


def all_edges(m):
    return [
        ((i, j), (i + di, j + dj))
        for i in range(m + 1)
        for j in range(m + 1)
        for di, dj in [(1, 0), (0, 1)]
        if max(i + di, j + dj) <= m
    ]


def d(x, y):
    return sum(max(0, a - b) for a, b in zip(x, y))


def optimum(m, F, s=(0, 0), t=None):
    if t is None:
        t = (m, m)
    # Lexicographic Dijkstra: minimize unmarked forward steps then raw length.
    Q = [(0, 0, s)]
    best = {s: (0, 0)}
    prev = {}
    while Q:
        cost, leng, u = heappop(Q)
        if best[u] != (cost, leng):
            continue
        if u == t:
            break
        for i, j in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
            v = u[0] + i, u[1] + j
            if min(v) < 0 or max(v) > m:
                continue
            new = (cost + int(i + j > 0 and (u, v) not in F), leng + 1)
            if v not in best or new < best[v]:
                best[v] = new
                prev[v] = u
                heappush(Q, (*new, v))
    walk = [t]
    while walk[-1] != s:
        walk.append(prev[walk[-1]])
    walk.reverse()
    marks = [(u, v) for u, v in zip(walk, walk[1:]) if (u, v) in F]
    b = sum(d(u, v) for u, v in zip(walk, walk[1:]))
    assert len(set(walk)) == len(walk)
    assert len(marks) - b == sum(t) - sum(s) - best[t][0]
    return len(marks) - b, walk, marks, b


def list_dp(F, s, t):
    # Independent optimization over all subsets, arbitrary endpoint displacements.
    edges = list(F)

    @lru_cache(None)
    def visit(x, mask):
        value = -d(x, t)
        for j, (u, v) in enumerate(edges):
            if not mask >> j & 1:
                value = max(value, 1 - d(x, u) + visit(v, mask | 1 << j))
        return value

    return visit(s, 0)


def directed(m, F):
    val = {(0, 0): 0}
    for step in range(1, 2 * m + 1):
        for i in range(max(0, step - m), min(m, step) + 1):
            j = step - i
            v = i, j
            val[v] = max(
                val[u] + int((u, v) in F) for u in [(i - 1, j), (i, j - 1)] if u in val
            )
    return val[m, m]


def extract(marks):
    k = len(marks)
    candidates = []
    bad = set()
    for axis in range(2):
        x = [u[axis] for u, v in marks]
        y = [v[axis] for u, v in marks]
        intervals = []
        for i in range(k):
            P = B = 0
            for j in range(i + 1, k):
                gap = x[j] - y[j - 1]
                P += max(gap, 0) + (y[j - 1] - x[j - 1] if j > i + 1 else 0)
                B += max(-gap, 0)
                length = j - i
                assert x[j] - y[i] == P - B
                if length >= 2:
                    assert min(P, B) < length - 1
                if P < B:
                    bad.update([i, j])
                if length >= 3 and (P < B or B >= length - 1):
                    intervals.append((i, j))
        end = -1
        for i, j in sorted(intervals, key=lambda ij: (ij[0], -ij[1])):
            if j <= end:
                continue
            end = j
            assert sum(abs(x[z] - x[z - 1]) for z in range(i + 1, j + 1)) <= 4 * (
                j - i + 1
            )
            candidates.append((i, j, axis))
    thrown = set(range(min(k, 3))) | set(range(max(0, k - 3), k))
    chosen = set()
    starts = []
    for i, j, a in sorted(candidates, key=lambda v: v[0] - v[1]):
        indices = set(range(i, j + 1))
        thrown.update(indices)
        if chosen & indices:
            continue
        chosen.update(indices)
        for z in range(i, j - 2, 4):
            if (
                sum(
                    abs(marks[t][0][a] - marks[t - 1][0][a])
                    for t in range(z + 1, z + 4)
                )
                <= 64
            ):
                starts.append(z)
    assert bad <= thrown
    assert len(thrown) <= 6 + 40 * len(starts)
    retained = [e for i, e in enumerate(marks) if i not in thrown]
    assert all(d(x[1], y[0]) == 0 for x, y in zip(retained, retained[1:]))
    return starts


def test():
    stats = Counter()
    E = all_edges(2)
    for k in range(len(E) + 1):
        for F0 in combinations(E, k):
            F = set(F0)
            a, _, marks, b = optimum(2, F)
            extract(marks)
            if a > directed(2, F):
                stats["gain"] += 1
            if k <= 4:
                assert a == list_dp(F, (0, 0), (2, 2))
                stats["dp"] += 1
    assert stats["gain"] == 120
    print(
        "All 4096 side-two fields:",
        stats["gain"],
        "positive gains;",
        stats["dp"],
        "subset comparisons",
    )
    rng = Random(90248)
    for m in (3, 5, 9, 16):
        E = all_edges(m)
        for _ in range(160):
            F = (
                set(rng.sample(E, rng.randint(1, 7)))
                if m == 3
                else {e for e in E if rng.random() < 0.38}
            )
            s, t = [(rng.randrange(m + 1), rng.randrange(m + 1)) for j in range(2)]
            a, path, marks, b = optimum(m, F, s, t)
            if m == 3:
                assert a == list_dp(F, s, t)
            if a >= 0:
                stats["local"] += 1
                extract(marks)
                if any(
                    any(
                        v[i] < min(s[i], t[i]) or v[i] > max(s[i], t[i]) for i in [0, 1]
                    )
                    for v in path
                ):
                    stats["outside"] += 1
    assert stats["outside"] > 0
    print(
        "640 local endpoint cases;",
        stats["local"],
        "nonnegative optima;",
        stats["outside"],
        "leave the endpoint rectangle",
    )


def long_runs():
    for r in [4, 9, 17, 24]:
        m = 2 * r + 4
        for b in range(1, r):
            F = {
                ((x, j), (x, j + 1))
                for j in range(2 * r)
                for x in [b + 1 if j < r else 1]
            }
            score, _, marks, back = optimum(m, F)
            assert directed(m, F) == r
            assert score == 2 * r - b and back == b
            starts = extract(marks)
            if b == 1 and r > 4:
                assert score - r > back and starts
    print("Long paired runs: 50 cases; a one-step retreat gives gain 23")


def edit_test():
    m = 20
    # Empty box [2,8]^2 after the initial anchor, before the paired runs.
    F = {((0, 0), (0, 1))} | {
        ((x, j), (x, j + 1)) for j in range(10, 20) for x in [13 if j < 15 else 12]
    }
    a, _, marks, _ = optimum(m, F)
    starts = extract(marks)
    assert starts
    examples = 0
    for z in starts:
        old = set(marks[z : z + 4])
        for indices in combinations(range(2, 8), 5):
            new = {((j, j), (j + 1, j)) for j in indices}
            modified = (F - old) | new
            gain, _, after, _ = optimum(m, modified)
            assert gain >= a + 1 and set(after) & new
            # The stronger all-optima assertion follows from the score after removing new.
            assert optimum(m, modified - new)[0] < gain
            assert (modified - new) | old == F
            examples += 1
    # Four insertions need not force strict improvement.
    small = set(marks[2:6])
    additions = {((x, x), (x + 1, x)) for x in range(2, 6)}
    val = optimum(m, (F - small) | additions)[0]
    assert val == a
    print("Four insertions vs original:", val, a)
    print(examples, "five-mark edits force visits and admit reconstruction")


if __name__ == "__main__":
    test()
    long_runs()
    edit_test()
