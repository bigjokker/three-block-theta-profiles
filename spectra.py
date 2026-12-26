"""Check all small models and count a sufficient finite list of eigenvalues.

Use --model NAME to display exact integral Gram matrices. The rows in the
returned bases are lattice vectors. Standard library, Python 3.11 or later.
"""
import argparse
import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from models import NAMES, check, model, row_basis


def positions(widths):
    at = 0
    for w in widths:
        yield range(at, at+w)
        at += w


def index(basis):
    return prod(row[i] for i, row in enumerate(basis))


def group(basis, r):
    n = len(basis)
    current = {(0,)*n}
    for v in basis:
        current = {tuple((x+k*y) % r for x, y in zip(a, v))
                   for a in current for k in range(r)}
    check(len(current)*index(basis) == r**n, "period")
    return current


def negative(a, mask, r):
    return tuple((-x if m else x) % r for x, m in zip(a, mask))


def orbit_data(c, widths, r):
    """Orbit key counts for all residues and the actual sign images."""
    counts = Counter()
    images = set()
    for signs in product((0, 1), repeat=3):
        mask = [s for s, w in zip(signs, widths) for _ in range(w)]
        image = frozenset(negative(a, mask, r) for a in c)
        images.add(image)
        counts.update(image)
    check(len(images) == 4)
    return counts, images


def pure(c, widths, r):
    """Blockwise bases of the pure intersections, including the full periods."""
    n = sum(widths)
    for b in positions(widths):
        check(len({x[b.start:b.stop] for x in c}) == r**len(b))
        e = [[r*int(i == j) for j in b] for i in b]
        on_b = [x[b.start:b.stop] for x in c
                if not any(x[:b.start]) and not any(x[b.stop:])]
        t = row_basis(e + on_b)
        check(index(t)*len(on_b) == r**len(b))
        yield [[0]*b.start+row+[0]*(n-b.stop) for row in t]


def normalize(basis, frame, r):
    """Send the i-th pure basis vector to r times the i-th unit vector."""
    out = []
    for x in basis:
        row = []
        for j in range(len(frame)):
            val = r*x[j]-sum(y*frame[k][j] for k, y in enumerate(row))
            q, t = divmod(val, frame[j][j])
            check(t == 0, "nonintegral normalized row")
            row.append(q)
        out.append(row)
    return row_basis(out)


def length_parameters(widths, r):
    n = sum(widths)
    R = max(4*r*r, r*r*(n+8)//4)
    b = 64*n*R
    entries = [(i, j) for block in positions(widths)
               for i in block for j in block if i <= j]
    M = b**len(entries)
    g = [[M*int(i == j) for j in range(n)] for i in range(n)]
    for j, (u, v) in enumerate(entries):
        g[u][v] += b**j
        g[v][u] = g[u][v]
    check((b-1)*sum(abs(x-M*int(i == j)) for i, row in enumerate(g)
                    for j, x in enumerate(row)) < 2*M)
    return R, b, M, g


def gram(g, a):
    ga = [[sum(x*y for x, y in zip(v, w)) for w in a] for v in g]
    return [[sum(x*y for x, y in zip(v, w)) for w in zip(*ga)] for v in a]


def ball_profile(c, r, R):
    """Count all points up to Euclidean square R by multiplying polynomials."""
    terms = [Counter(x*x for x in range(-isqrt(R), isqrt(R)+1)
                     if x % r == a) for a in range(r//2+1)]

    @lru_cache(None)
    def poly(key):
        if not key:
            return {0: 1}
        ans = Counter()
        for i, u in poly(key[:-1]).items():
            for j, v in terms[key[-1]].items():
                if i+j <= R:
                    ans[i+j] += u*v
        return dict(ans)
    low = Counter(tuple(sorted(min(x, r-x) for x in a)) for a in c)
    total = [0]*(R+1)
    for k, mult in low.items():
        for v, size in poly(k).items():
            total[v] += mult*size
    check(total[0] == 1 and all(a % 2 == 0 for a in total[1:]))
    return total


def check_squares():
    for r in (4, 8):
        for a in range(r//2+1):
            for t in (0, r):
                pairs = {(x, y) for x in range(2*r+1) for y in range(x, 2*r+1)
                         if x*x+y*y == 2*(a*a+t*t)}
                want = {(abs(a-t), a+t)}
                if (t, a) == (8, 1):
                    want.add((3, 11))
                check(pairs == want, a, t, pairs)
        pairs = {(x, y) for x in range(2*r+1) for y in range(x, 2*r+1)
                 if x*x+y*y == 2*r*r}
        check(pairs == {(r, r)})


def check_models(labels):
    for name in labels:
        item = model(name)
        r, widths = item["period"], item["blocks"]
        R, b, M, g = length_parameters(widths, r)
        groups = []
        images = set()
        normalized = []
        bases = []
        grams = []
        for i, a in enumerate(item["row_bases"]):
            c = group(a, r)
            data, orbit = orbit_data(c, widths, r)
            pure_basis = sum(pure(c, widths, r), [])
            if i == 0:
                first, frame = data, pure_basis
            check(first == data and frame == pure_basis, name, "counts")
            check(not images.intersection(orbit), name, "constant sign")
            images.update(orbit)
            groups.append(c)
            mat = normalize(a, frame, r)
            pop = group(mat, r)
            check(index(frame) == item["index"]*len(pop))
            for at in positions(widths):
                check(sum(not any(v[:at.start]) and not any(v[at.stop:])
                          for v in pop) == 1)
            normcounts, _ = orbit_data(pop, widths, r)
            balls = ball_profile(pop, r, R)
            if i == 0:
                profile, hist = normcounts, balls
            check(profile == normcounts and balls == hist, name, "normalization")
            normalized.append(pop)
            bases.append(mat)
            grams.append(gram(g, mat))
        if name == "F":
            # The displayed switch matches both entire residue sets.
            def switch(x):
                i, j = x[:2]
                a = i % 2 and j % 2 == 0
                t = i % 2 and j % 4 != 0
                return negative(x, (a, a, 0, 0, t, t), 8)

            check({switch(x) for x in groups[0]} == groups[1])
            check(all(switch(switch(x)) == x for x in groups[0]))
        yield dict(item, frame=frame, normalized_bases=bases,
                   frame_cosets=len(normalized[0]), R=R, b=b, M=M,
                   H=M*R+M//2, ambient=g, grams=grams,
                   euclidean_square_counts=hist, positive_list_size=sum(hist))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", choices=NAMES)
    args = ap.parse_args()
    check_squares()
    if args.model:
        print(json.dumps(next(check_models([args.model])), indent=2))
        return
    print("Model  Index  Members  Cosets   R    Positive list")
    for x in check_models(NAMES):
        print(f"{x['model']:<5} {x['index']:6} {len(x['grams']):8} "
              f"{x['frame_cosets']:7} {x['R']:3} {x['positive_list_size']:16}")
    print("PASS")


if __name__ == "__main__":
    main()
