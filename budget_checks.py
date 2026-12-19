"""Independent combinatorial checks for intermediate expected probe budgets.

Only the Python standard library is needed. Each height observation stands
for two oracle responses. The adverse errors here are in estimated height,
as allowed by the deterministic estimate in the paper.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb
from fractions import Fraction as F
import json


@lru_cache(None)
def shapes(n):
    if n == 1:
        return ((),)
    def parts(k, bound):
        if not k:
            yield ()
        for size in range(1, min(bound, k) + 1):
            for a in shapes(size):
                for b in parts(k - size, size):
                    if not b or size != leaf_count(b[0]) or a >= b[0]:
                        yield (a,) + b
    return tuple(parts(n, n - 1))


@lru_cache(None)
def leaf_count(t):
    return sum(map(leaf_count, t)) if t else 1


def number(t, labels):
    if not t:
        return next(labels)
    return tuple(number(a, labels) for a in t)


def restrict(t, keep):
    if isinstance(t, int):
        return t if t in keep else None
    children = [q for a in t if (q := restrict(a, keep)) is not None]
    if len(children) == 1:
        return children[0]
    return tuple(children) if children else None


@lru_cache(16384)
def leaves(t):
    if isinstance(t, int):
        return (t,)
    return sum((leaves(u) for u in t), ())


@lru_cache(16384)
def clades(t):
    if isinstance(t, int):
        return set()
    return {frozenset(leaves(t))}.union(*(clades(u) for u in t))


def generate_heights(t, table, depth=0):
    if isinstance(t, int):
        return
    for u, v in combinations(t, 2):
        for i in leaves(u):
            for j in leaves(v):
                table[i, j] = table[j, i] = 8 * (depth + 1)
    for u in t:
        generate_heights(u, table, depth + 1)


def insert(old, z, table, sign):
    # A cached trial stands for the pair of readings already taken.
    def children_of(t):
        return sorted(t if sign>0 else t[::-1], key=lambda a: -len(leaves(a)))
    readings = {}
    def trial(x):
        if x not in readings:
            readings[x] = table[x, z] + sign * (-1 if x % 2 else 1)
        return readings[x]
    def visit(v):
        if isinstance(v, int):
            trial(v)
            return (v, z)
        children = children_of(v)
        # The stored vertex height is the observation on an old pair.
        i = leaves(children[0])[0]
        j = leaves(children[-1])[-1]
        root = table[i, j] - sign
        for idx, child in enumerate(children):
            x = child
            while not isinstance(x, int):
                x = children_of(x)[0]
            d = trial(x) - root
            if d < -4:
                assert idx == 0
                return (v, z)
            if d > 4:
                children[idx] = visit(child)
                return tuple(children)
        return tuple(children) + (z,)
    return visit(old), len(readings)


def sample_table(t):
    # (chosen leaves, surviving branch points, nonempty children)
    if isinstance(t, int):
        return Counter({(0, 0): 1, (1, 0): 1})
    states = Counter({(0, 0, 0): 1})
    for child in t:
        nxt = Counter()
        for (a, b), mult in sample_table(child).items():
            for (i, j, k), count in states.items():
                nxt[i+a, j+b, k+(a > 0)] += count * mult
        states = nxt
    out = Counter()
    for (i, j, k), mult in states.items():
        out[i, j+(k >= 2)] += mult
    return out


def sample_check(t, n, r):
    s = n // 2
    C, D = comb(n, 2), comb(s, 2)
    raw = sample_table(t)
    assert sum(raw.values()) == 2 ** n
    dist = Counter({j: v for (i, j), v in raw.items() if i == s})
    total = comb(n, s)
    assert sum(dist.values()) == total
    if n <= 8:
        assert dist == Counter(len(clades(restrict(t, S))) for S in combinations(range(n), s))
    # Verify the two moments of X by counting selected neighboring pairs.
    # Children of each vertex occupy consecutive blocks of labels.
    witnesses = []
    def choose(q):
        if isinstance(q, int):
            return
        witnesses.append((leaves(q[0])[-1], leaves(q[1])[0]))
        for u in q:
            choose(u)
    choose(t)
    assert len(set(witnesses)) == r
    assert all(a+1 == b for a, b in witnesses)
    assert max(Counter(j for p in witnesses for j in p).values()) <= 2
    overlap = sum(len(set(a+b)) == 3 for a, b in combinations(witnesses, 2))
    assert overlap <= r
    def probability(k):
        return F(comb(s, k), comb(n, k)) if k <= s else F(0)
    mean = r * probability(2)
    second = mean + 2 * overlap * probability(3)
    second += 2 * (comb(r, 2) - overlap) * probability(4)
    if n >= 4:
        assert 10 * mean >= r
    assert 0 <= second - mean ** 2 <= 3 * r
    assert sum(j*v for j, v in dist.items()) >= mean * total
    # At four deficits, compute expected cost conditional on each sample size.
    largest = F(0)
    for d in [F(1, n*n), F(1, n), F(1, 4), F(1, 2)]:
        prob = d * C / (C - 2 * D)
        assert 0 < prob <= 2 * d <= 1
        threshold = 1 + d * C / (n-s)
        poor = 0
        for j, v in dist.items():
            if j < threshold:
                poor += v
                assert prob * (2*D+C) + (1-prob) * 2*C == (2-d)*C
            else:
                assert 2*C - (n-s) * (j-1) <= (2-d)*C
        largest = max(largest, F(poor*r, total) / (1+n*d))
    return largest



def mixed_check(t, n, heights, truth):
    # All nonhidden vertices have the SAME symbolic label. Hidden
    # vertices alternate two labels, allowing repetitions at distance two.
    I = frozenset(range(n))
    pairs = {p:min((q for q in truth if set(p)<=q), key=len)
             for p in combinations(range(n), 2)}
    parents = {q:min((v for v in truth if q<v), key=len)
               for q in truth if q!=I}
    paths = sorted(truth, key=len, reverse=True)
    count = 0
    for bitmask in range(2**n-1):
        U = frozenset(i for i in I if (bitmask >> i) & 1)
        g, y, w = {}, {}, {}
        for q in paths:
            g[q] = (9-g[parents[q]]) if q<=U else 0
        for (a,b), v in pairs.items():
            noise = 1 if ((a+2*b+bitmask) % 3) else -1
            y[a,b] = y[b,a] = g[v]+noise
            if a not in U or b not in U:
                w[a,b] = w[b,a] = heights[a,b]-noise
        observed = set()
        def components(J, c):
            left = set(J)
            groups = []
            while left:
                piece = {left.pop()}
                frontier = list(piece)
                while frontier:
                    a = frontier.pop()
                    add = {b for b in left if abs(y[a,b]-c)>2}
                    left -= add
                    piece |= add
                    frontier.extend(add)
                groups.append(frozenset(piece))
            return set(groups)
        def split(S):
            if len(S)<=1:
                return
            observed.add(S)
            if S<=U:
                cuts = (components(S, y[p]) for p in combinations(S, 2))
                found = max(cuts, key=len)
            else:
                found = set()
                for a in sorted(S-U):
                    b = min(S-{a}, key=lambda x: w[a,x])
                    child = {a} | {x for x in S-{a} if w[a,x] > w[a,b]+4}
                    found.add(frozenset(child))
                    center = y[a,b]
                found |= components(S.difference(*found), center)
            assert len(found)>1
            assert sum(map(len, found))==len(S) and set().union(*found)==S
            for child in found:
                split(child)
        split(I)
        assert observed==truth
        count += 1
    return count


def cap_check():
    tests = 0
    for n in range(3, 151):
        s = n//2
        C, D = comb(n,2), comb(n-s,2)
        assert 6*D >= C
        size = 2
        for missing in range(1, C//6+1):
            while comb(size, 2) < missing:
                size += 1
            saved = comb(size, 2)
            assert size <= n-s and missing <= saved <= 3*missing
            assert saved*C <= 18*missing*D
            tests += 1
    return tests


def run():
    output = {}
    for n in range(3, 12):
        tight = checks = subsets = 0
        scale = F(0)
        for tree in shapes(n):
            t = number(tree, iter(range(n)))
            truth = clades(t)
            heights = {}
            generate_heights(t, heights)
            if n <= 7:
                subsets += mixed_check(t, n, heights, truth)
            for z in range(n):
                old = restrict(t, set(range(n)) - {z})
                r = len(clades(old))
                for sign in (-1, 1):
                    new, cost = insert(old, z, heights, sign)
                    assert clades(new) == truth
                    saving = n-1-cost
                    assert 2 * saving >= r-1
                    checks += 1
                    tight += (r > 1 and 2*saving == r-1)
            scale = max(scale, sample_check(t, n, len(truth)))
        assert len(shapes(n)) == len(set(shapes(n)))
        assert len(shapes(n)) == [0, 1, 1, 2, 5, 12, 33, 90, 261, 766, 2312, 7068][n]
        output[n] = dict(shapes=len(shapes(n)), insertions=checks,
                         positive_equality=tight, hidden_subsets=subsets,
                         max_scaled_poor_mass=str(scale))
    assert any(v['positive_equality'] for v in output.values())
    return dict(trees=output, integer_caps=cap_check())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
