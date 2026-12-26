"""Count three-plane flags by reduced rows, then compare their lifts directly.

Python 3.11 or later. No packages. Every low bit and high bit is a
coordinate in F2^6, packed into an integer 0,...,63 in the stated order.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product


def require(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def all_bases(n):
    """Unique row-reduced bases with first pivots, least bit first."""
    for dim in range(n+1):
        for pivots in combinations(range(n), dim):
            rest = [i for i in range(n) if i not in pivots]
            rows = [[(1 << p) + sum(1 << j for j in js)
                     for r in range(len(rest)+1) for js in combinations(rest, r)
                     if all(j > p for j in js)] for p in pivots]
            yield from product(*rows)


def span(rows):
    z = [0]
    for x in rows:
        z += [y ^ x for y in z]
    return tuple(z)


def carries(a):
    """Low residues and high carries when adding the displayed lifts."""
    low = [0]
    carry = [0]
    for x in a:
        carry += [k ^ (y & x) for k, y in zip(carry, low)]
        low += [x ^ y for y in low]
    return low, carry


PLANES = (3, 12, 48)


def projects(a):
    return all(len({x & p for x in a}) == 4 for p in PLANES)


def spectra(a, h):
    """For each joint spectrum collect its actual sign orbits of subgroups.

    A basis row x above low parity has high tag z modulo H. The three
    signs change this tag by x restricted to a plane. Since x belongs
    to H, the central sign acts trivially and four masks suffice.
    """
    masks = (0, 3, 12, 15)
    red = tuple(min(z ^ y for y in h) for z in range(64))
    high = tuple(sorted(set(red)))
    low, carry = carries(a)
    # A key for each orbit of high residues above a fixed low residue.
    keys = [[min(red[z ^ k ^ (x & m)] for m in masks) for z in range(64)]
            for k, x in zip(carry, low)]
    moves = [tuple(red[x & m] for x in a) for m in masks]
    # Iterate over every subgroup and quotient out only actual global signs.
    out = defaultdict(list)
    nsigned = 0
    for t in product(high, repeat=len(a)):
        signed = {tuple(red[u ^ v] for u, v in zip(t, s)) for s in moves}
        if min(signed) == t:
            nsigned += len(signed)
            key = tuple(k[z] for k, z in zip(keys, span(t)))
            out[key].append(t)
    require(nsigned == len(high)**len(a))
    return nsigned, out


def transforms():
    """All 3! * 6^3 permutations preserving the three-plane system."""
    for perm in permutations((0, 1, 2)):
        for maps in product(permutations((1, 2, 3)), repeat=3):
            z = [(0, *p) for p in maps]
            yield tuple(sum(z[i][(x >> (2*i)) & 3] << (2*perm[i]) for i in range(3))
                        for x in range(64))


def pure(a, h, tags):
    """Whether a nonzero parity admits a vector on a single plane."""
    low, carry = carries(a)
    for x, k, y in zip(low[1:], carry[1:], span(tags)[1:]):
        for p in PLANES:
            if x & p == x and any((k ^ y ^ u) & ~p == 0 for u in h):
                return True
    return False


def analyze():
    subs = {frozenset(span(b)): b for b in all_bases(6)}
    direct = {a: b for a, b in subs.items() if projects(a)}
    require((len(subs), len(direct)) == (2825, 928))
    count = Counter()
    multi = {}
    for h in direct:
        for a, basis in direct.items():
            if not a <= h:
                continue
            count["flags"] += 1
            n, spectrum = spectra(basis, h)
            count["lattices"] += n
            count["profiles"] += len(spectrum)
            sizes = {len(terms) for terms in spectrum.values()}
            require(len(sizes) == 1, "sizes", sizes)
            m = sizes.pop()
            require(m in (1, 2, 4), "unexpected multiplicity", m)
            if m == 1:
                continue
            count["multiple flags"] += 1
            count["lattices in multiples"] += n
            count["pairs" if m == 2 else "quartets"] += len(spectrum)
            purity = Counter()
            for terms in spectrum.values():
                p = {pure(basis, h, t) for t in terms}
                require(len(p) == 1)
                purity[p.pop()] += 1
            multi[a, h] = (m, purity[False], purity[True])
    print(dict(count))
    group = tuple(transforms())
    require(len(set(group)) == 1296)
    orbits = []
    while multi:
        a, h = min(multi, key=lambda f: tuple(tuple(sorted(x)) for x in f))
        typ = multi[a, h]
        orbit = {(frozenset(t[i] for i in a), frozenset(t[i] for i in h))
                 for t in group}
        for q in orbit:
            require(multi.pop(q) == typ)
        row = (len(orbit), *typ)
        orbits.append(row)
        print("A", subs[a], "H", subs[h], "flags, size, without/with pure lift", row)
    require(count['flags']==11458 and count['lattices']==630784)
    require(count['multiple flags']==990 and count['lattices in multiples']==44352)
    require((count['pairs'], count['quartets']) == (5400, 72))
    require(sorted(orbits)==[(72,4,1,0), (162,2,4,4), (216,2,8,0),
                             (216,2,8,0), (324,2,2,0)], orbits)
    print("PASS")


if __name__ == '__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    analyze()
