"""Verify connected cospectral cubic graphs with different matching numbers.

Usage: python verify_cospectral_cubic.py --copies 3

Vertices are numbered 32*j + i, where j identifies a copy and 0 <= i < 32.
All checks use exact integers and the Python standard library.
"""

import argparse
from collections import Counter
from itertools import combinations


PORTS = (
    (0, (0, 1)), (0, (0, 1)), (0, (2, 3)), (0, (2, 3)),
    (4, (1, 2)), (4, (0, 2)), (4, (0, 3)), (4, (1, 3)),
)
PLUS_CORE_MATCHING = ((0, 8), (1, 9), (4, 13), (5, 12), (2, 6), (10, 11), (3, 7))
MINUS_CORE_MATCHING = ((1, 5), (2, 8), (3, 9), (4, 12), (7, 13), (10, 11))
LOBE_MATCHING = (
    (14, 21), (17, 19), (18, 20),
    (15, 26), (22, 24), (23, 25),
    (16, 31), (27, 29), (28, 30),
)
BARRIER = (2, 3, 14, 15, 16)
ODD_COMPONENTS = (
    (0, 1, 4, 5, 7, 10, 11, 12, 13),
    (6,), (8,), (9,),
    tuple(range(17, 22)), tuple(range(22, 27)), tuple(range(27, 32)),
)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def make_graph(copies, switched):
    neighbors = [set() for _ in range(32 * copies)]

    def add(u, v):
        check(u != v and v not in neighbors[u], f"Loop or repeated edge at {u}, {v}")
        neighbors[u].add(v)
        neighbors[v].add(u)

    for j in range(copies):
        base = 32 * j
        for i in range(4):
            add(base + i, base + 4 + i)
        for port, (block, half) in enumerate(PORTS, start=8):
            selected = set(range(4)) - set(half) if switched else half
            for i in selected:
                add(base + port, base + block + i)
        for u, v in ((9, 16), (10, 11), (12, 13)):
            add(base + u, base + v)
        # In a single copy this is the original edge 16--8.
        add(base + 16, 32 * ((j + 1) % copies) + 8)
        for i, port in enumerate((14, 15, 16)):
            start = base + 17 + 5 * i
            for u, v in combinations(range(4), 2):
                if (u, v) != (0, 1):
                    add(start + u, start + v)
            add(start, start + 4)
            add(start + 1, start + 4)
            add(start + 4, base + port)
    return neighbors


def components(neighbors, excluded=()):
    remaining = set(range(len(neighbors))) - set(excluded)
    result = set()
    while remaining:
        queue = [remaining.pop()]
        for u in queue:
            new = neighbors[u] & remaining
            queue.extend(new)
            remaining.difference_update(new)
        result.add(frozenset(queue))
    return result


def verify_intertwining(plus, minus):
    # R=2Q has blocks J-2I on the two quartets per copy and entries 2
    # on the remaining diagonal. R is symmetric and R^2=4I.
    rows = []
    for u in range(len(plus)):
        if u % 32 < 8:
            start = u - u % 4
            rows.append({v: -1 if v == u else 1 for v in range(start, start + 4)})
        else:
            rows.append({u: 2})

    for u in range(len(plus)):
        squared = Counter()
        for v, weight in rows[u].items():
            for w, entry in rows[v].items():
                squared[w] += weight * entry
        check(all(value == (4 if w == u else 0) for w, value in squared.items())
              and squared[u] == 4, f"R squared failed in row {u}")

        # Form a row of A_minus R and a row of R A_plus separately.
        difference = Counter()
        for v in minus[u]:
            difference.update(rows[v])
        for v, weight in rows[u].items():
            for w in plus[v]:
                difference[w] -= weight
        check(not any(difference.values()), f"Intertwining failed in row {u}")


def characteristic_polynomial(neighbors):
    """Newton identities applied to traces of positive powers of A."""
    n = len(neighbors)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = []
    coefficients = [1]  # Descending powers, with leading monic coefficient.
    for k in range(1, n + 1):
        power = [[sum(power[v][j] for v in neighbors[i]) for j in range(n)]
                 for i in range(n)]
        traces.append(sum(power[i][i] for i in range(n)))
        numerator = -sum(coefficients[k - j] * traces[j - 1] for j in range(1, k + 1))
        value, remainder = divmod(numerator, k)
        check(remainder == 0, "Nonintegral characteristic coefficient")
        coefficients.append(value)
    return coefficients


def verify_matching(neighbors, copies, core, unmatched):
    used = set()
    for j in range(copies):
        base = 32 * j
        for u, v in core + LOBE_MATCHING:
            u, v = base + u, base + v
            check(v in neighbors[u], f"Missing matching edge {u}, {v}")
            check(u not in used and v not in used, f"Repeated matching vertex in {u}, {v}")
            used.update((u, v))
    expected = {32 * j + v for j in range(copies) for v in unmatched}
    check(set(range(len(neighbors))) - used == expected, "Unexpected unmatched vertices")
    return len(used) // 2


def verify_family(copies):
    plus, minus = (make_graph(copies, switched) for switched in (False, True))
    for graph in (plus, minus):
        check(all(len(row) == 3 for row in graph), "Non-cubic graph")
        check(len(components(graph)) == 1, "Disconnected graph")
    verify_intertwining(plus, minus)
    plus_size = verify_matching(plus, copies, PLUS_CORE_MATCHING, ())
    minus_size = verify_matching(minus, copies, MINUS_CORE_MATCHING, (0, 6))

    barrier = {32 * j + v for j in range(copies) for v in BARRIER}
    expected = {frozenset(32 * j + v for v in part)
                for j in range(copies) for part in ODD_COMPONENTS}
    actual = components(minus, barrier)
    check(actual == expected, "Deleting the barrier produced unexpected components")
    odd_count = sum(len(part) % 2 for part in actual)
    # A matching can cover all vertices of an odd component only by using
    # a distinct barrier vertex. All other odd components lose a vertex.
    upper_bound = (len(minus) - (odd_count - len(barrier))) // 2
    check(upper_bound == minus_size, "Matching and barrier bounds differ")
    print(f"Copies: {copies}. Two connected simple cubic graphs on {len(plus)} vertices.")
    print("Exact identities R^2 = 4I and A_minus R = R A_plus verified")
    print(f"Maximum matching sizes: {plus_size} and {minus_size}")
    print(f"Barrier size: {len(barrier)}. Odd components after deletion: {odd_count}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copies", type=int, default=1, help="number of copies (default: 1)")
    args = parser.parse_args()
    if args.copies < 1:
        parser.error("--copies must be a positive integer")
    verify_family(args.copies)
    plus_base = characteristic_polynomial(make_graph(1, False))
    minus_base = characteristic_polynomial(make_graph(1, True))
    check(plus_base == minus_base, "Base characteristic polynomials differ")
    print("Independent check: all 33 base characteristic coefficients agree.")


if __name__ == "__main__":
    main()
