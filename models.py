"""Print the small three-block models. Rows of each basis are lattice vectors.

A binary vector is an integer, first coordinate in the least significant bit.
The five rows use columns for the two generators and u for the output rank.
All changes of basis used in the residue construction lift modulo four.
"""
from itertools import product
from math import prod
import argparse
import json

PENCILS = {
    "A": (2, (1, 0), (2, 1)),
    "B": (2, (1, 2), (2, 3)),
    "C": (3, (1, 3), (4, 1)),
    "D": (2, (3, 2, 0), (2, 0, 1)),
    "E": (3, (1, 3, 0), (4, 1, 3)),
}
NAMES = ("A00", "A01", "A10", "A11", "B", "C0", "C1", "C2", "C3",
         "D0", "D1", "D2", "D3", "E00", "E01", "E10", "E11", "F")


def check(cond, *why):
    if not cond:
        raise ArithmeticError(why)


def bits(x, n):
    return [(x >> j) & 1 for j in range(n)]


def table(cols):
    v = [0]
    for c in cols:
        v += [x ^ c for x in v]
    return v


def independent(cols):
    seen = {0}
    for x in cols:
        if x not in seen:
            yield x
            seen |= {x ^ y for y in seen}


def row_basis(gens):
    """Euclidean reduction on integral generators. The index is the pivot product."""
    a = [list(x) for x in gens]
    n = len(a[0])
    for i in range(n):
        for j in range(i+1, len(a)):
            while a[j][i]:
                k = a[i][i] // a[j][i]
                a[i] = [x-k*y for x, y in zip(a[i], a[j])]
                a[i], a[j] = a[j], a[i]
        if a[i][i] < 0:
            a[i] = [-x for x in a[i]]
        check(a[i][i] > 0, "not full rank")
        for j in range(i):
            k = a[j][i] // a[i][i]
            a[j] = [x-k*y for x, y in zip(a[j], a[i])]
    check(not any(map(any, a[n:])))
    return a[:n]


def selectors(b, c):
    """One map in each sign class. Choose its columns and test on all inputs."""
    x, y = table(b), table(c)
    allowed = [{0, i, j, i ^ j} for i, j in zip(x, y)]
    cols = [sorted(allowed[1 << i]) for i in range(len(b))]
    for v in product(*cols):
        if v != min(tuple(i ^ j for i, j in zip(v, g))
                    for g in ((0,)*len(b), b, c, tuple(i ^ j for i, j in zip(b, c)))):
            continue
        if all(u in a for u, a in zip(table(v), allowed)):
            yield v


def parameters(name):
    """Position of the optional extra parity and pure coordinates."""
    k = name[0]
    c = [0, 0, 0]
    b = [0, 0, 0]
    if k in ("A", "E"):
        c[0], b[0] = int(name[1]), int(name[2])
    elif k in ("C", "D"):
        for i in range(int(name[1])):
            (b if k == "C" else c)[i] = 1
    return c, b


def four(name):
    u, p, q = PENCILS[name[0]]
    d = len(p)
    cols = [p, q, tuple(x ^ y for x, y in zip(p, q))]
    extra, pure = parameters(name)
    # Map from the ambient parity coordinates to U. Build the low columns
    # of the domain in these same coordinates, one target block at a time.
    beta = []
    low = [0]*d
    pure_lifts = []
    widths = []
    for i, m in enumerate(cols):
        out = list(independent(m))
        coord = {v: j for j, v in enumerate(table(out))}
        start = len(beta)
        for j, v in enumerate(m):
            low[j] |= coord[v] << start
        beta += out
        if extra[i]:
            zero = [j for j, x in enumerate(table(m)) if not x]
            check(len(zero) == 2)
            j = (zero[1] & -zero[1]).bit_length()-1
            low[j] |= 1 << len(beta)
            beta.append(0)
        if pure[i]:
            missing = next(x for x in range(1 << u) if x not in coord)
            pure_lifts.append((1 << len(beta), missing))
            beta.append(0)
        widths.append(len(beta)-start)
    n = len(beta)
    syndromes = table(beta)
    h = list(independent(x for x, v in enumerate(syndromes) if not v))
    check(len(h) == n-u and not any(syndromes[x] for x in low))
    common = [[2*y for y in bits(x, n)] for x in h]
    common += [[4*y for y in bits(1 << j, n)] for j in range(n)]
    bases = []
    for delta in selectors(p, q):
        lifts = []
        for x, v in list(zip(low, delta)) + pure_lifts:
            high = syndromes.index(v)
            lifts.append([a+2*b for a, b in zip(bits(x, n), bits(high, n))])
        bases.append(row_basis(lifts+common))
    idx = 1 << (n+u-d-len(pure_lifts))
    return widths, idx, bases


def eight():
    bases = []
    for e in (1, 3):
        gens = [[1, 0, 1, 0, e, 1], [0, 1, 0, 1, 0, 1],
                [2, 0, 0, 0, 2, 0], [0, 4, 0, 0, 2, 2],
                [0, 0, 0, 0, 4, 0], [0, 0, 0, 0, 0, 4]]
        bases.append(row_basis(gens))
    return [2, 2, 2], 128, bases


def model(name):
    if name not in NAMES:
        raise ValueError(name)
    widths, idx, bases = eight() if name == "F" else four(name)
    check(len(bases) == (4 if name == "B" else 2))
    for a in bases:
        check(len(a) == sum(widths) and prod(r[i] for i, r in enumerate(a)) == idx)
    return dict(model=name, blocks=widths, period=(8 if name == "F" else 4),
                index=idx, row_bases=bases)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("model", nargs="?", choices=NAMES)
    args = ap.parse_args()
    if args.model:
        print(json.dumps(model(args.model), indent=2))
        return
    print("Model  Blocks  Period  Index  Classes")
    for name in NAMES:
        a = model(name)
        w = "".join(map(str, a["blocks"]))
        print(f"{name:<5}  {w:>6}  {a['period']:6d}  {a['index']:5d}  {len(a['row_bases']):7d}")


if __name__ == "__main__":
    main()
