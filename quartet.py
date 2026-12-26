"""Four flat six-tori. Check existence, the inverse result and sharpness at 81.

All vectors here use the original six ambient coordinates. The inverse
reader has no access to this file. Its only input is prefix.txt.
"""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover


BLOCKS = ((163, -2, 124), (151, 75, 108), (49, 1, 101))
MARKS = ((0, 1), (0, 3), (2, 3), (2, 1))


def need(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def member(w, c, d):
    """Membership by reduction in the six rows of the displayed basis."""
    x, y, z, t, u, v = w
    return (not ((z-x) % 2 or (t-y) % 2)
            and (u-x-c*y-(z-x)-(t-y)) % 4 == 0
            and (v-d*y-(z-x)) % 4 == 0)


def inner(x, y):
    s = 0
    for i, (a, b, c) in zip((0, 2, 4), BLOCKS):
        s += ((a*x[i]+b*x[i+1])*y[i] + (b*x[i]+c*x[i+1])*y[i+1])
    return s


def sign_profile(c, d):
    residue = [w for w in product(range(4), repeat=6) if member(w, c, d)]
    need(len(residue) == 64, "wrong index")
    counts = Counter()
    for v in residue:
        for s in product((-1, 1), repeat=3):
            counts[tuple(a*s[i//2] % 4 for i, a in enumerate(v))] += 1
    return counts


def ambient(H):
    """All nonzero ambient pairs through H. Use G >= mI."""
    m = min(min(a, c)-abs(b) for a, b, c in BLOCKS)
    need(m > 0, "lower bound")

    def extend(v, r):
        if len(v) == 6:
            if any(v):
                t = inner(v, v)
                if t <= H:
                    yield t, v
            return
        b = isqrt(r)
        for x in range(-b if any(v) else 0, b+1):
            yield from extend(v+(x,), r-x*x)

    return list(extend((), H//m))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*det([u[:j]+u[j+1:] for u in rows[1:]])
               for j, x in enumerate(rows[0]) if x)


def check_basis(B, pts, H):
    """Use the unique opposite pairs at the six diagonal entries."""
    vec = []
    for i, row in enumerate(B):
        xs = [x for t, x in pts if 2*t == row[i]]
        need(len(xs) == 1, "distinguished length")
        x = xs[0]
        if i and inner(vec[0], x) < 0:
            x = tuple(-t for t in x)
        vec.append(x)
    need(abs(det(vec)) == 64, "full basis")
    need(all(row[0] > 0 for row in B), "sign convention")
    need(all(2*inner(x, y) == B[i][j] for i, x in enumerate(vec)
             for j, y in enumerate(vec[:i+1])), "matrix equality")

    # Cramer's rule. Vary the last off-diagonal coefficient of twice G.
    moving = []
    for t, w in pts:
        a = det(vec[:4]+[w, vec[5]])
        b = det(vec[:5]+[w])
        if a*b:
            need(t == H and (a*b) % (64*64) == 0, "moving earlier length")
            moving.append(a*b//(64*64))
    need(1 in moving, "no descending pair at H")
    return dict(axes=vec, moving=sorted(moving))


def prove():
    pairs, H = recover.read_list()
    inv = recover.recover(pairs, H)
    grams = inv["grams2"]
    need(len(grams) == 4 and len({B[1][0] for B in grams}) == 4, "four angles")
    need(len(pairs) > 1 and min(pairs.values()) > 0, "positive counts")
    short = ambient(H)
    cases = []
    for c, d in MARKS:
        signs = sign_profile(c, d)
        if not cases:
            first = signs
        need(signs == first, "unequal joint profile")
        pts = sorted((t, x) for t, x in short if member(x, c, d))
        need(Counter(t for t, x in pts) == pairs+Counter({H: 4}), "spectrum")
        t = abs(2*inner(pts[0][1], pts[1][1]))
        B, = [B for B in grams if B[1][0] == t]
        cases.append(dict(c=c, d=d, angle=t, gram2=B, **check_basis(B, pts, H)))
    need(len({x["angle"] for x in cases}) == 4, "missing realization")
    return dict(blocks=BLOCKS, models=cases, prefix_pairs=sorted(pairs.elements()),
                next=H, counts=inv["counts"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    result = prove()
    if args.json:
        print(json.dumps(result, indent=2))
        return
    print(" c  d   doubled inner product    slopes at the next length")
    for x in result["models"]:
        print(f"{x['c']:2} {x['d']:2}   {x['angle']:5}                    {x['moving']}")
    print("PASS  40 opposite pairs below", result["next"],
          "and four pairs there. Four distinct classes.")


if __name__ == "__main__":
    main()
