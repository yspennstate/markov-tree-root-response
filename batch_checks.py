"""Independent verification of the two-batch comparison rule.

The input is a rooted shape with sibling subtrees listed in order of
decreasing leaf count. All simulations use exact integer heights with
unit error and an eight-unit gap along parent-child edges.
"""
from itertools import combinations
from math import comb
from pathlib import Path
import json
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import budget_checks as bc


def witnesses(t, n):
    # Depth-first order. Each pair is a boundary between children.
    chosen = []
    bad = []
    def visit(v):
        if isinstance(v, int):
            return
        groups = [bc.leaves(c) for c in v]
        sizes = list(map(len, groups))
        assert sizes == sorted(sizes, reverse=True)
        a, h = sum(sizes), sizes[0]
        x, y = groups[0][-1], groups[1][0]
        assert y == x+1
        (chosen if 2*(n-a+h) >= n else bad).append((x, y))
        for c in v:
            visit(c)
    visit(t)
    assert len(bad) <= 1
    even = [p for p in chosen if p[0] % 2 == 0]
    odd = [p for p in chosen if p[0] % 2 == 1]
    result = max(even, odd, key=len)
    assert len(set(sum(result, ()))) == 2*len(result)
    assert 2*len(result) >= len(bc.clades(t))-1
    return result, len(bad)


def trial(n, heights, chosen, A):
    Z = sorted(set(range(n))-set(A))
    w = {(x,y):heights[x,y]+(1 if (3*x+7*y) % 5 < 2 else -1)
         for x in A for y in Z}
    inferred = set()
    checks = 0
    for y, b in combinations(Z, 2):
        for x in A:
            a, c = w[x,y], w[x,b]
            if abs(a-c)>4:
                checks += 1
                assert abs(min(a,c)-heights[y,b]) <= 1
                inferred.add((y,b))
            else:
                assert heights[x,y] == heights[x,b]
    used = 0
    for x, y in chosen:
        if x in A and y in Z:
            used += 1
            count = sum(abs(w[x,y]-w[x,b])>4 for b in Z if b!=y)
            assert 4*count >= n
    assert 8*len(inferred) >= n*used
    D = comb(len(Z), 2)
    C = comb(n, 2)
    assert 6*D >= C
    return len(inferred), checks, used


def run():
    results = {}
    for n in range(3,11):
        sizes = tuple(A for k in range(n//4+1)
                      for A in combinations(range(n), k))
        assert sum(7**(n-len(a)) for a in sizes)*2 >= 8**n
        samples = inferences = trials = successes = exceptions = 0
        for shape in bc.shapes(n):
            t = bc.number(shape, iter(range(n)))
            chosen, bad = witnesses(t,n)
            exceptions += bad
            heights = {}
            bc.generate_heights(t, heights)
            for A in sizes:
                count, checks, used = trial(n, heights, chosen, A)
                samples += 1
                inferences += count
                trials += checks
                successes += used
        results[n] = dict(shapes=len(bc.shapes(n)), samples=samples,
                          distinct_inferences=inferences, triple_certificates=trials,
                          witnesses_used=successes, exceptional_vertices=exceptions)
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
