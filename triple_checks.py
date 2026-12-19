"""Exact tests of the deterministic algorithm with three leaves at a time."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb
from pathlib import Path
from random import Random
import json
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pair_queries as basic
from random_checks import labels
from adaptive_checks import trees, edge


def combine(L, a, b):
    W, K = L
    return (a+b+K*a*b)/(1+W*a*b)


def line(a, t, y):
    # The coordinates are computed from two distinct nonzero increments.
    u, v = [(w-a-b)/(a*b) for b, w in zip(t, y)]
    W = (u-v)/(y[1]-y[0])
    return W, u+W*y[0]


def recover(order, z, read):
    """'read' takes leaf indices and desired individual increments."""
    table = {}
    old = list(order[:len(order) % 2])
    counts = Counter()
    for r in range(len(old), len(order), 2):
        i, j = order[r:r+2]
        t = (z, 2*z)
        d, e = [read({i: z, j: b}) for b in t]
        A = line(z, t, (d, e))
        table[edge(i, j)] = A
        W, K = A
        assert d > 0 and W > 0
        group = {}
        counts['pair'] += 2
        for h in old:
            y = [read({i: z, j: z, h: b}) for b in t]
            assert y[0] < y[1]
            D = ((y[0]-d)/t[0]-(y[1]-d)/t[1])/(y[1]-y[0])
            counts['triple'] += 2
            if D <= W*d:
                B = line(d, t, y)
                assert (B == A) == (D == W*d)
                counts['third child' if B == A else 'outside'] += 1
                table[edge(i, h)] = table[edge(j, h)] = B
            else:
                inner = [(v-z)/(1+K*z-W*v*z) for v in y]
                B = line(z, t, inner)
                assert B[0] > W
                group[h] = B
                counts['side'] += 1
        if group:
            u = next(iter(group))
            b = next(w for w in t if combine(A, z, w) != combine(group[u], z, w))
            counts['decision'] += 1
            counts['second choice'] += int(b != z)
            test = read({i: z, u: b})
            near_i = test != combine(A, z, b)
            assert test == combine(group[u] if near_i else A, z, b)
            for h, B in group.items():
                same = h == u or table[edge(h, u)][0] > W
                table[edge(i, h)], table[edge(j, h)] = (
                    (B, A) if same == near_i else (A, B))
        old.extend((i, j))
    assert len(table) == comb(len(order), 2)
    assert counts['pair']+counts['triple']+counts['decision'] <= len(table)+len(order)-1
    return table, counts


def run_one(law, order, stats):
    p = basic.response(law, {})
    info = {}
    for h in order:
        a = basic.response(law, {h: Q(1)})-p
        b = basic.response(law, {h: Q(2)})-p
        m = a/(2*(b-a))-Q(1, 2)
        info[h] = m, a*(1+m)

    def read(inputs):
        f = {}
        for h, u in inputs.items():
            m, c = info[h]
            f[h] = u/(c-m*u)
            assert abs(f[h]) <= Q(1, 3)
        return basic.response(law, f)-p

    z = min(abs(c) for m, c in info.values())/8
    out, count = recover(order, z, read)
    assert out == labels(len(order), law)
    stats.update(count)
    return count


def check():
    rng = Random(190653)
    stats = Counter()
    runs = 0
    # All orders on the smaller trees. Each call uses the original
    # probability oracle with arbitrary signs on the channels.
    for n in (3, 4):
        leaves = [1<<j for j in range(n)]
        for ch in trees(leaves):
            e = {v: tuple(Q(k, 11) for k in rng.sample(range(1, 11), 2))
                 for row in ch.values() for v in row}
            for order in permutations(leaves):
                run_one((sum(leaves), Q(2, 5), ch, e), order, stats)
                runs += 1
    assert runs == 648
    for n in range(5, 15):
        for i in range(6):
            law = basic.model(n, rng, bool(i % 2))
            if i == 0:
                law = (law[0], Q(1, 2), law[2],
                       {w: (Q(2, 9), Q(7, 9)) for w in law[3]})
            order = [1<<j for j in range(n)]
            rng.shuffle(order)
            run_one(law, order, stats)
            runs += 1
    # Arrange that the first proposed distinguishing strength fails.
    # The smaller interval is specified by its line through the root
    # reading at z. We test both orientations of the same triple.
    root = (Q(4), Q(0))
    z = Q(1, 100)
    fine = (Q(5), combine(root, z, z))
    assert combine(root, z, z) == combine(fine, z, z)
    for side in (1, 2):
        def read(inputs):
            if len(inputs) == 2:
                v = fine if set(inputs) == {0, side} else root
                return combine(v, *inputs.values())
            inner = combine(fine, inputs[side], inputs[0])
            return combine(root, inner, inputs[3-side])
        out, cnt = recover([0, 1, 2], z, read)
        assert out[0, side] == fine and out[0, 3-side] == root
        assert cnt['second choice'] == 1
    assert min(stats[k] for k in ('outside', 'side', 'third child', 'decision')) > 0
    return dict(likelihood_runs=runs, totals=dict(sorted(stats.items())),
                forced_second_choices=2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(check(), indent=2))
