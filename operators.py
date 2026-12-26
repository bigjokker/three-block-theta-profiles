"""A direct check of the small binary pencils.

A linear map is stored as its ordered columns, each coded by its
binary expansion with the first coordinate least significant.
"""
import argparse
from collections import Counter
from itertools import combinations, product


def verify(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def table(cols):
    vals = [0]
    for c in cols:
        vals += [x ^ c for x in vals]
    return tuple(vals)


def orbit_size(s, w):
    """Independent check of equivalence by changing the two bases."""
    b, c = s
    r = len(b)
    maps = tuple(map(table, (b, c, tuple(x ^ y for x, y in zip(b, c)))))
    def ordered_bases(n):
        for cols in product(range(1, 1 << n), repeat=n):
            a = table(cols)
            if len(set(a)) == (1 << n):
                yield cols, a
    changes = [q for v, q in ordered_bases(w)]
    results = set()
    for d, _ in ordered_bases(r):
        for h in changes:
            results.add(tuple(sorted(tuple(h[m[i]] for i in d) for m in maps)))
    return len(results)


def cases():
    counts = Counter()
    reps = {}
    for r, w in product((2, 3), repeat=2):
        # A binary plane has three nonzero elements. Order them once.
        ops = {p: table(p) for p in product(range(1 << w), repeat=r) if any(p)}
        for b, c in combinations(ops, 2):
            d = tuple(u ^ v for u, v in zip(b, c))
            if d <= c:
                continue
            x, y, z = ops[b], ops[c], ops[d]
            if any(not i and not j for i, j in zip(x[1:], y[1:])):
                continue
            if len({i ^ j for i in set(x) for j in set(y)}) < 1 << w:
                continue
            # List all possible columns, then check every vector.
            allowed = [{0, i, j, i ^ j} for i, j in zip(x, y)]
            good = sum(all(v in s for v, s in zip(table(cols), allowed))
                       for cols in product(*(allowed[1 << k] for k in range(r))))
            verify(good in (4, 8, 16), r, w, b, c, good)
            if good > 4:
                ranks = tuple(sorted(len(set(h)).bit_length()-1 for h in (x, y, z)))
                key = r, w, ranks, good // 4
                counts[key] += 1
                reps[key] = b, c
    return counts, reps


def run():
    counts, reps = cases()
    expected = {
        (2, 2, (1, 2, 2), 2): ((1, 0), (2, 1)),
        (2, 2, (2, 2, 2), 4): ((1, 2), (2, 3)),
        (2, 3, (2, 2, 2), 2): ((1, 3), (4, 1)),
        (3, 2, (2, 2, 2), 2): ((3, 2, 0), (2, 0, 1)),
        (3, 3, (2, 3, 3), 2): ((1, 3, 0), (4, 1, 3)),
    }
    verify(counts.keys()==expected.keys(), counts)
    for k in sorted(counts):
        b, c = expected[k]
        x, y = table(b), table(c)
        choices = [{0, i, j, i^j} for i, j in zip(x, y)]
        totals = sum(all(j in q for j, q in zip(v, choices))
                     for v in map(table, product(range(1 << k[1]), repeat=k[0])))
        verify(totals == 4*k[3] and counts[k] == orbit_size((b, c), k[1]), k, counts[k])
        print(k, counts[k])
    print("PASS")


if __name__ == '__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    run()
