"""Verify the moving lengths and the three sharp cutoffs in the companion.

Input to the inverse reader stops at entry 77. Later thresholds and expected
identities are conclusions checked here. All arithmetic is exact.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intervals import centres, read_short, reconstruct
from recover import factor, require, vectors


L = 1281


def shifted(B, s):
    return B[:-1]+(B[-1][:4]+(B[5][4]+s, B[5][5]),)


def det(M):
    if not M:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
               for i, x in enumerate(M[0]) if x)


def determinant(B, s):
    A = shifted(B, s)
    return Q(det([[A[max(i,j)][min(i,j)] for i in range(6)]
                  for j in range(6)]), 64)


def labels(B):
    """Union of both endpoint lists, deduplicated by coefficient vector."""
    lines = {}
    for s in (-32, 32):
        a = factor(shifted(B, s))
        require(a is not None, "endpoint")
        for value, x in vectors(a, L+1):
            k = x[4]*x[5]
            label = (value-k*s, k)
            require(lines.setdefault(x, label) == label, "inconsistent endpoints")
    return Counter(lines.values())


def spectrum(c, t):
    p, q = t.numerator, t.denominator
    return sorted(a*q+b*p for (a, b), n in c.items() if a*q+b*p <= L*q
                  for _ in range(n))


def first_difference(x, y):
    for k, (u, v) in enumerate(zip(x, y)):
        if u != v:
            return 2*k+1
    require(len(x) != len(y), "no distinction through cutoff")
    return 2*min(len(x), len(y))+1


def sweep(data):
    """Supplement to the symbolic proof. Crossings, endpoints and open gaps."""
    h = {(r, e): Counter({(a, e*b): n for (a, b), n in c.items()})
         for r, c in data.items() for e in (-1, 1)}
    lines = set().union(*h.values()) | {(L, 0)}
    events = {Q(0), Q(32)}
    for (a, b), (c, d) in combinations(sorted(lines), 2):
        if b != d:
            t = Q(c-a, b-d)
            if 0 < t < 32:
                events.add(t)
    ends = sorted(events)
    samples = sorted(events | {(u+v)/2 for u, v in zip(ends, ends[1:])})[1:]
    volume = 0
    for t in samples:
        seq = {x: spectrum(c, t) for x, c in h.items()}
        require(all(len(v) <= 87 and v[40] == 1088*t.denominator-t.numerator
                    for v in seq.values()), "81st or size", t)
        last = 0
        for x, y in combinations(seq, 2):
            j = first_difference(seq[x], seq[y])
            if x[1] != y[1]:
                volume = max(volume, j)
                require(j <= 99, "volume", t)
            last = max(last, j)
        require(last == 173, "last distinction", t)
        require(first_difference(seq[144, 1], seq[156, 1]) == 173, "extremal pair")
    require(volume == 99 and
            first_difference(spectrum(h[144, -1], 1), spectrum(h[144, 1], 1)) == 99,
            "volume witness")
    return dict(events=[str(t) for t in ends], positive_tests=len(samples),
                comparisons=len(samples)*28, volume=volume, full=last)


def proof():
    pairs, H = read_short()
    require(H == 1056, "threshold")
    roots = list(centres(reconstruct(pairs, H)))
    require([B[1][0] for B, h in roots] == [144, 148, 152, 156], "angles")
    poly = [4375283518144512, -471272739840, -4989035520]
    data = {}
    for B, h in roots:
        r = B[1][0]
        require(h == 32, "radius")
        # At most quadratic since s enters in only two rows.
        require(all(determinant(B, s) == sum(n*s**i for i, n in enumerate(poly))
                    for s in (-32, 0, 32)), "determinant", r)
        require(poly[2] < 0 and poly[1]-64*poly[2] < 0, "decrease")
        data[r] = labels(B)
        for s in (-33, 33):
            a = factor(shifted(B, s))
            require(a is not None and
                    Counter(y for y, x in vectors(a, H)) == pairs+Counter({1055: 1}),
                    "observation 77", r)

    shared = data[144] & data[148] & data[152] & data[156]
    constants = Counter({a: n for (a, b), n in shared.items() if b == 0})
    moving = sorted((a, b) for a, b in shared.elements() if b)
    require(moving == [(1088, -1), (1088, 1), (1103, 1),
                       (1104, -1), (1141, -1)], "moving list")
    fixed = sorted(constants.elements())
    require(len(fixed) == 77 and max(fixed) < L and
            fixed[:47] == sorted(pairs.elements()) +
            [1056, 1056, 1088, 1088, 1093, 1095, 1100, 1100, 1101]
            and fixed[47] > 1103, "constant list")
    require(all(spectrum(c, 0) == spectrum(data[144], 0) for c in data.values()),
            "centres")
    U = [(1251, -1), (1259, 0), (1267, 0), (1275, -1)]
    V = [(1251, 0), (1259, -1), (1267, -1), (1275, 0)]
    X, Y = [(1281, 0), (1297, 1)], [(1281, 1)]
    extra = {}
    for r, expected in zip((144, 148, 152, 156), (U+X, V+X, V+Y, U+Y)):
        extra[r] = sorted((data[r]-shared).elements())
        require(data[r] == shared+Counter(expected), "residual table", r)
    return dict(ordinary_determinant=poly, constants=fixed, moving=moving,
                differences=extra, sweep=sweep(data))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    data = proof()
    if args.json:
        print(json.dumps(data, indent=2))
        return
    sweep_data = data["sweep"]
    print("Four intervals, common ordinary determinant", *data["ordinary_determinant"])
    print("77 fixed pairs and five moving pairs in common")
    print(sweep_data["positive_tests"], "parameter tests,",
          sweep_data["comparisons"], "comparisons")
    print("Sharp observations 81 for the centre, 99 for volume, 173 for full spectra")


if __name__ == "__main__":
    main()
