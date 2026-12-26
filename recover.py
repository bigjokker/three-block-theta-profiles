"""Recover all rank-six competitors from the prescribed prefix.

Only the text file and the standard library are inputs. Lengths are squared.
The stored rows of B are the lower triangle of TWICE the Gram matrix.
Columns t contain twice the inner products with the incoming vector.
"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import argparse


def require(ok, *reason):
    if not ok:
        raise ArithmeticError(reason)


def read_list():
    path = Path(__file__).with_name("prefix.txt")
    seq = [int(x) for line in path.read_text(encoding="ascii").splitlines()
           for x in line.partition("#")[0].split()]
    require(len(seq) == 41 and seq == sorted(seq) and 0 < seq[0]
            and seq[-2] < seq[-1], "prefix")
    return Counter(seq[:-1]), seq[-1]


def factor(B):
    """Complete squares in order. A zero last pivot requires separate analysis."""
    n = len(B)
    a = [[Q(z, 2) for z in row] for row in B]
    for k in range(n):
        p = a[k][k]
        if p < 0:
            return None
        require(p != 0, "unresolved dependence", B)
        for i in range(k+1, n):
            for j in range(k+1, i+1):
                a[i][j] -= a[i][k]*a[j][k]/p
        for i in range(k+1, n):
            a[i][k] /= p
    return a


def vectors(a, H):
    """One per opposite pair of squared length strictly below H."""
    n = len(a)
    x = [0]*n

    def visit(i, room):
        if i < 0:
            if any(x):
                value = H-room
                require(value.denominator == 1, 'unexpected fractional length')
                yield (value.numerator, tuple(x))
            return
        # Square to complete is d*(x_i+c)^2. Pad both ends by one.
        d = a[i][i]
        c = sum(a[j][i]*x[j] for j in range(i+1, n))
        m, b = (-c)//1, isqrt(room//d)+1
        low = m-b if any(x[i+1:]) else 0
        for v in range(low, m+b+1):
            left = room-d*(v+c)**2
            if left > 0:
                x[i] = v
                yield from visit(i-1, left)

    yield from visit(n-1, Q(H))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def test(level, col, q, H, left):
    """Compare the two translates by each old pair supported up to this slot."""
    for a, v in level:
        d = abs(dot(v, col))
        lo, hi = q+a-d, q+a+d
        if lo < q or (lo < H and not left[lo]):
            return False
        if hi < H and left[hi] <= int(hi == lo):
            return False
    return True


def recover(pairs, H):
    stats = {key: [0]*7 for key in
             ("reached", "completed rows", "intervals", "trace exclusions")}
    leaves = []
    intervals = []
    nodes = []

    def walk(B, pts):
        k = len(B)
        left = pairs.copy()
        left.subtract(a for a, v in pts)
        if any(c < 0 for c in left.values()):
            return
        stats["reached"][k] += 1
        q = min((a for a, n in left.items() if n), default=H)
        nodes.append(dict(k=k, row=B[-1] if k else (), q=q,
                          first=tuple(row[0] for row in B[1:]),
                          trace=sum(row[i]//2 for i, row in enumerate(B))))
        if k == 6:
            # Nearest point by independent rounding has cost at most tr(G)/4.
            require(sum(row[i] for i, row in enumerate(B)) < 8*q,
                    "possible proper extension", B)
            if q == H:
                leaves.append(B)
            else:
                stats["trace exclusions"][k] += 1
            return
        require(q < H, "prefix exhausted before full rank")
        levels = [[] for _ in B]
        for a, v in pts:
            j = max(i for i, b in enumerate(v) if b)
            levels[j].append((a, v[:j+1]))

        def append(t):
            j = len(t)
            if j == k:
                stats["completed rows"][k+1] += 1
                C = B + (t+(2*q,),)
                a = factor(C)
                if a is not None:
                    walk(C, list(vectors(a, H)))
                return

            # For vectors ending in 1 take the least squared length for
            # each orientation, before including the new unknown z.
            group = levels[j]
            lines = [(q+a, dot(v, t)) for a, v in group if v[j] == 1]
            plus = min(a+b for a, b in lines)
            minus = min(a-b for a, b in lines)
            # Below H, either minimum has to lie in the unused list.
            choices = {z for a, n in left.items() if n
                       for z in (a-plus, minus-a)}
            lo, hi = H-plus, minus-H
            if lo == hi:
                choices.add(lo)
            elif lo < hi:
                # An interval survives only at the last entry. Both endpoints
                # have the same strict list including coefficient vectors.
                require(k == 5 and j == 4, "premature interval")
                ends = []
                for z in (lo, hi):
                    C = B + (t+(z, 2*q),)
                    a = factor(C)
                    require(a is not None, "indefinite endpoint")
                    ends.append(set(vectors(a, H)))
                require(ends[0] == ends[1], "moving short vector")
                counts = Counter(v for v, x in ends[0])
                missing = min(pairs-counts, default=H)
                require(counts-pairs or (missing < H and
                        sum(row[i] for i, row in enumerate(C)) < 8*missing),
                        "unresolved interval")
                stats["intervals"][6] += 1
                intervals.append(dict(lower=lo, upper=hi, first_missing=missing,
                                      excess=sum((counts-pairs).values()),
                                      trace=sum(row[i]//2 for i, row in enumerate(C))))
            for z in sorted(choices):
                if z < 0 and not any(t):
                    continue  # reverse the incoming vector
                if test(group, t+(z,), q, H, left):
                    append(t+(z,))

        append(())

    walk((), [])
    return dict(grams2=leaves, counts=stats, interval_records=intervals,
                visited=nodes)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    pairs, H = read_list()
    result = recover(pairs, H)
    if args.json:
        print(json.dumps(result, indent=2))
        return
    for name, row in result["counts"].items():
        print(f"{name:22}", *row)
    print("Terminal matrices", len(result["grams2"]))
    for B in result["grams2"]:
        print("  ", *(row[0] for row in B[1:]))
    print("First column below the diagonal of twice each Gram, in basis order.")


if __name__ == "__main__":
    main()
