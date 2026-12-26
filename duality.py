"""Check duality and a common subgroup of index two for the 18 models.

Use integer arithmetic on the bases printed by models.py. A sign mask
negates a whole block. Intersections use the finite residue groups after
normalization by a basis of the pure block lattices.
"""
import argparse
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from models import NAMES, check, model, parameters, row_basis
from spectra import group, index, negative, normalize, positions, pure


def dual(a, moduli):
    """Solve a*x=e_j and multiply coordinates by the respective pure periods."""
    n = len(a)
    rows = []
    for j in range(n):
        x = [0]*n
        for i in reversed(range(n)):
            z = int(i == j)-sum(a[i][k]*x[k] for k in range(i+1, n))
            x[i] = Fraction(z, a[i][i])
        v = [t*q for t, q in zip(x, moduli)]
        check(all(x.denominator == 1 for x in v))
        rows.append([x.numerator for x in v])
    b = row_basis(rows)
    check(index(a)*index(b) == prod(moduli))
    return b


def reduce_rows(rows, r):
    """Triangular subgroup image mod r, using only its actual pivot ranges."""
    current = {(0,)*len(rows)}
    for i, row in enumerate(rows):
        check(r % row[i] == 0)
        current = {tuple((x+t*y) % r for x, y in zip(v, row))
                   for v in current for t in range(r//row[i])}
    check(len(current)*index(rows) == r**len(rows))
    return current


def power(count):
    check(count > 0 and count & (count-1) == 0)
    return count.bit_length()-1


def fingerprint(a, widths, r):
    pop = reduce_rows(a, r)
    frame = sum(pure(pop, widths, r), [])
    moduli = tuple(v[i] for i, v in enumerate(frame))
    check(all(not z or i == j for i, row in enumerate(frame) for j, z in enumerate(row)))
    if r == 8:
        check(moduli == (4, 8, 4, 8, 4, 4))
        return ('F',), moduli, frame

    # The small models have no pure odd component.
    check(set(moduli) <= {2, 4})
    binary = {tuple(t % 2 for t in v) for v in pop}
    h = {tuple(t//2 for t in v) for v in pop if all(t % 2 == 0 for t in v)}
    k = {x for x in binary if all(not t or q == 2 for t, q in zip(x, moduli))}
    u = len(a)-power(len(h))
    d = power(len(binary))-power(len(k))
    rows = []
    for b in positions(widths):
        rank = moduli[b.start:b.stop].count(4)
        single = power(len({x[b.start:b.stop] for x in k}))
        rows.append((rank, len(b)-rank-single, single))
    return (d, u, tuple(rows)), moduli, frame


def signature(name):
    if name == 'F':
        return ('F',)
    d, u, ranks = dict(A=(2, 2, (1, 2, 2)), B=(2, 2, (2, 2, 2)),
                       C=(2, 3, (2, 2, 2)), D=(3, 2, (2, 2, 2)),
                       E=(3, 3, (2, 3, 3)))[name[0]]
    c, b = parameters(name)
    return d, u, tuple(zip(ranks, c, b))


def common(groups, widths, r):
    """Fix the first member and try four orientations for each of the others."""
    n = len(groups[0])
    masks = [[t for t, w in zip((0,)+s, widths) for _ in range(w)]
             for s in product((0, 1), repeat=2)]
    other = [[{negative(x, m, r) for x in c} for m in masks] for c in groups[1:]]
    out = []
    for iv in product(range(4), repeat=len(other)):
        same = groups[0].intersection(*(h[i] for h, i in zip(other, iv)))
        if 2*len(same) == n:
            out.append(iv)
    check(out and all(n == len(c) for c in groups))
    return out


def run():
    by_key = {signature(name): name for name in NAMES}
    check(len(by_key) == len(NAMES))
    data = {}
    print("Model   Dual   Common orientations")
    for name in NAMES:
        ex = model(name)
        widths, r = ex['blocks'], ex['period']
        keys = set()
        groups = []
        for a in ex['row_bases']:
            key, moduli, frame = fingerprint(a, widths, r)
            check(key == signature(name))
            b = dual(a, moduli)
            other, mods, _ = fingerprint(b, widths, r)
            if name != 'F':
                d, u, rows = key
                check(other == (u, d, tuple((f, j, i) for f, i, j in rows)))
            check(moduli == mods and dual(b, mods) == a)
            keys.add(other)
            groups.append(group(normalize(a, frame, r), r))
        dest, = keys
        data[name] = by_key[dest]
        matches = common(groups, widths, r)
        print(f"{name:<7} {data[name]:<6} {len(matches):5}    example {matches[0]}")
    check(all(data[data[x]] == x for x in NAMES))
    print("PASS")


if __name__ == '__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    run()
