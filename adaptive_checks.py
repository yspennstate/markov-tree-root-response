"""Check the adaptive expected cost and hard cap in Sections 11 and 12.

The finite checks use exact rational arithmetic. They cannot establish the
measure-zero claims. Use Python 3.11 or later, with assertions enabled.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
from random import Random
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pair_queries as basic
from random_checks import labels


def edge(a, b):
    return (a, b) if a < b else (b, a)


def on(point, label):
    d, height = point
    W, K = label
    return height == K - W*d


def infer(order, root, get, rng):
    """Access the input only via get(pair, repeated), a point oracle."""
    n = len(order)
    first, seen, out = {}, set(), {}
    correction, extra = Q(0), 0
    branch = ''

    def sample(x, y):
        e = edge(x, y)
        if e not in first:
            first[e] = get(e, False)
        return first[e]

    def finish(x, y):
        e = edge(x, y)
        assert e in first and e not in seen
        seen.add(e)
        u, v = first[e]
        a, b = get(e, True)
        W = (v-b)/(a-u)
        out[e] = (W, v+u*W)
        return out[e]

    def inside(x, y):
        if on(sample(x, y), root):
            out[edge(x, y)] = root
            return False
        return True

    def insert(old, z, anchor=None):
        nonlocal correction, extra
        k = len(old)

        def cls(x):
            return [y for y in old if y == x or out[edge(x, y)] != root]

        def visit(x):
            P = sample(x, z)
            path = {out[edge(x, u)] for u in old if u != x}
            hit = [line for line in path if on(P, line)]
            if hit:
                assert len(hit) == 1
                out[edge(x, z)] = hit[0]
                return False
            new = finish(x, z)
            for u in old:
                if u != x:
                    # The shallower vertex on the old x path wins.
                    other = out[edge(x, u)]
                    assert other[0] != new[0]
                    out[edge(u, z)] = min(other, new)
            return True

        if anchor is not None:
            block = cls(anchor)
            todo = [anchor] + [y for y in block if y != anchor]
        else:
            pivot = next((x for x in old if len(cls(x)) >= 2), None)
            if pivot is None:
                assert k >= 4
                shuffled = list(old)
                rng.shuffle(shuffled)
                for j, x in enumerate(shuffled, 1):
                    if visit(x):
                        # Exact mean and maximum over every star order.
                        correction += Q(k+1, 2)-j
                        extra += k-j
                        break
                return
            block = cls(pivot)
            if visit(pivot):
                return
            if out[edge(pivot, z)] == root:
                todo = [y for y in old if y not in block]
            else:
                todo = [y for y in block if y != pivot]

        for y in todo:
            if visit(y):
                return
        for y in old:
            out.setdefault(edge(y, z), root)

    pairs = list(combinations(order, 2))
    if n == 3:
        for x, y in pairs:
            if inside(x, y):
                finish(x, y)
                break
        branch = 'three'
        old = list(order)
    else:
        a, b, c, d = order[:4]
        p, q = inside(a, b), inside(c, d)
        old = list(order[:4])
        if p and q:
            if inside(a, c):
                branch = 'one class'
                parents = [(b, a), (c, a), (d, c)]
                for v in order[4:]:
                    if not inside(a, v):
                        old = [a, v]
                        break
                    parents.append((v, a))
                else:
                    raise AssertionError('no root witness')
                for z, x in parents:
                    insert(old, z, x)
                    old.append(z)
            else:
                branch = 'two cherries'
                finish(a, b)
                finish(c, d)
        elif not p and not q:
            branch = 'matching'
            used = set()
            for x, y in ((a, c), (a, d), (b, c), (b, d)):
                if x not in used and y not in used and inside(x, y):
                    finish(x, y)
                    used.update([x, y])
        else:
            if q:
                a, b, c, d = c, d, a, b
            third = next((x for x in (c, d) if inside(a, x)), None)
            line = finish(a, b)
            if third is None:
                branch = 'one cherry'
            elif not on(sample(a, third), line):
                branch = 'two lines'
                other = finish(a, third)
                out[edge(b, third)] = min(line, other)
            else:
                out[edge(a, third)] = line
                if on(sample(b, third), line):
                    branch = 'flat triple'
                    out[edge(b, third)] = line
                else:
                    branch = 'late cherry'
                    finish(b, third)

    for x, y in combinations(old, 2):
        out.setdefault(edge(x, y), root)
    for v in order[len(old):]:
        insert(old, v)
        old.append(v)
    cost = len(first)+len(seen)
    assert len(out) == comb(n, 2)
    assert cost+extra <= comb(n, 2)+1
    return out, cost, cost+correction, cost+extra, branch


def partitions(items):
    if not items:
        yield ()
        return
    x, *rest = items
    for parts in partitions(rest):
        yield ((x,),)+parts
        for i, v in enumerate(parts):
            yield parts[:i]+((x,)+v,)+parts[i+1:]


def trees(items):
    if len(items) == 1:
        yield {}
        return
    for parts in partitions(items):
        if len(parts) == 1:
            continue
        for subtrees in product(*(trees(group) for group in parts)):
            ch = {sum(items): list(map(sum, parts))}
            for sub in subtrees:
                ch.update(sub)
            yield ch


def shape(ch, n):
    sizes = sorted(x.bit_count() for x in ch[(1<<n)-1])
    suffix = ''
    if sizes == [1, 3]:
        suffix = ' resolved' if len(ch) == 3 else ' unresolved'
    return '+'.join(map(str, sizes))+suffix


def direct(law, n, rng):
    # The inference procedure sees likelihood ratios computed without
    # the line formula. The expected labels use moment propagation.
    p = basic.response(law, {})
    cache = {}

    def probe(e, repeat):
        if (e, repeat) not in cache:
            i, j = e
            t = Q(3) if repeat else 1 + Q(rng.randrange(1, 10**12), 10**12)
            a = basic.response(law, {i: Q(1)})-p
            b = basic.response(law, {j: t})-p
            d = basic.response(law, {i: Q(1), j: t})-p
            cache[e, repeat] = (d, (d-a-b)/(a*b))
        return cache[e, repeat]

    return (1/(p*(1-p)), (1-2*p)/(p*(1-p))), probe, labels(n, law)


def abstract(ch, leaves):
    # A separate exact check of all decision branches. At each depth
    # vertices share a line. Positive abscissas avoid the common origin.
    truth = {}

    def visit(v, depth):
        if v in ch:
            for w in ch[v]:
                visit(w, depth+1)
            for e in combinations([x for x in leaves if x & v], 2):
                truth.setdefault(e, (4+depth, 0))

    visit(sum(leaves), 0)

    def probe(e, repeat):
        t = 2 if repeat else 1
        return Q(t), Q(-truth[e][0]*t)

    return (4, 0), probe, truth


def run():
    rng = Random(178294)
    totals, branches = {}, Counter()
    table = {}
    target = {'1+1+1': (Q(3), 3), '1+2': (Q(3), 4),
              '1+1+1+1': (Q(6), 6), '1+1+2': (Q(17, 3), 7),
              '2+2': (Q(6), 7), '1+3 unresolved': (Q(11, 2), 6),
              '1+3 resolved': (Q(35, 6), 7)}
    for n, expected in ((3, 4), (4, 26), (5, 236), (6, 2752)):
        leaves = [1<<i for i in range(n)]
        orders = [list(p)+leaves[4:] for p in permutations(leaves[:4])]
        count = limit = 0
        maxmean = Q(0)
        for ch in trees(leaves):
            count += 1
            if n <= 4:
                # Mix the two signs. The leaves retain their original labels.
                channels = {w: tuple(Q(k, 13) for k in rng.sample(range(1, 13), 2))
                            for row in ch.values() for w in row}
                data = direct((sum(leaves), Q(3, 8), ch, channels), n, rng)
            else:
                data = abstract(ch, leaves)
            top, probe, truth = data
            mean = Q(0)
            high = 0
            for order in orders:
                out, cost, avg, cap, path = infer(order, top, probe, rng)
                assert out == truth
                mean += avg
                high = max(high, cap)
                branches[path] += 1
            mean /= factorial(min(4, n))
            assert mean <= comb(n, 2) and high <= comb(n, 2)+1
            if n <= 4:
                key = shape(ch, n)
                assert (mean, high) == target[key]
                table[key] = [str(mean), high]
            maxmean, limit = max(maxmean, mean), max(limit, high)
        assert count == expected and maxmean == comb(n, 2) and limit == maxmean+1
        totals[n] = dict(trees=count, orders=count*len(orders),
                         largest_mean=str(maxmean), cap=limit)

    assert sorted(table) == sorted(target)
    # Additional likelihood tests, including equal lines on separate branches.
    tested = 0
    for n in range(5, 14):
        for i in range(6):
            law = basic.model(n, rng, i%2 == 0)
            if i == 0:
                law = (law[0], Q(1, 2), law[2],
                       {w: (Q(1, 8), Q(7, 8)) for w in law[3]})
            top, probe, truth = direct(law, n, rng)
            order = [1<<j for j in range(n)]
            for _ in range(3):
                rng.shuffle(order)
                out, _, _, _, _ = infer(order, top, probe, rng)
                assert out == truth
                tested += 1
    return dict(totals=totals, mean_and_maximum=table,
                branches=dict(sorted(branches.items())),
                extra_likelihood_runs=tested)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(run(), indent=2))
