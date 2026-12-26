"""Reconstruct from the first 77 observations, allowing real products.

Use the 38 initial pairs and one more observation in prefix.txt. The later
entries are ignored. Grams are stored as lower triangles of twice G. A tuple
in an off-diagonal slot denotes an entire closed interval, endpoints included.
"""
import argparse
from collections import Counter
from itertools import islice, product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from recover import factor, require, test, vectors


def read_short():
    with Path(__file__).with_name("prefix.txt").open(encoding="ascii") as f:
        data = [int(x) for x in islice(
            (w for line in f for w in line.partition("#")[0].split()), 39)]
    require(len(data) == 39 and 0 < data[0] and data == sorted(data)
            and data[-2] < data[-1], "short prefix")
    return Counter(data[:-1]), data[-1]


def corners(B):
    rows = [product(*(x if isinstance(x, tuple) else [x] for x in row))
            for row in B]
    return product(*rows)


def reconstruct(target, H):
    """Return all surviving boxes and a record of every completed row."""
    log, leaves = [], []
    counts = {key: [0]*7 for key in (
        "completed", "segments", "rectangles", "excess", "reached", "missing")}

    def visit(B):
        k = len(B)
        dim = sum(isinstance(x, tuple) for row in B for x in row)
        require(dim <= 2, "unexpected dimension")
        info = dict(rank=k, dimension=dim, box=B)
        log.append(info)
        if k:
            counts["completed"][k] += 1
        if dim:
            counts[("segments", "rectangles")[dim-1]][k] += 1

        # The same coefficient vector must have the same length at EVERY
        # corner. Fail closed even if a shorter proof could reject the box.
        points = None
        for end in corners(B):
            a = factor(end)
            require(a is not None, "nonpositive corner", end)
            pts = set(vectors(a, H))
            if points is None:
                points = pts
            require(pts == points, "variable strict list", B)
        occupied = Counter(a for a, v in points)
        if occupied-target:
            info.update(result="excess", extra=sorted((occupied-target).elements()))
            counts["excess"][k] += 1
            return
        counts["reached"][k] += 1
        left = target-occupied
        q = min(left, default=H)
        info["q"] = q
        if k == 6:
            trace2 = sum(row[-1] for row in B)
            require(trace2 < 8*q, "rounding bound", B)
            info["trace"] = trace2//2
            if left:
                counts["missing"][k] += 1
                info["result"] = "missing"
            else:
                info["result"] = "terminal"
                leaves.append(B)
            return

        require(q < H, "list exhausted below full rank")
        info["result"] = "continue"
        levels = [[] for _ in B]
        for a, x in points:
            j = max(i for i, c in enumerate(x) if c)
            levels[j].append((a, x[:j+1]))

        def extend(t):
            j = len(t)
            if j == k:
                visit(B+(t+(2*q,),))
                return
            # Ignore tests that would depend on an earlier open parameter
            # in this row. The basis vector at j is always still available.
            group = [(a, x) for a, x in levels[j]
                     if all(not xi or not isinstance(ti, tuple)
                            for xi, ti in zip(x, t))]
            fixed = tuple(0 if isinstance(v, tuple) else v for v in t)
            lines = [(q+a, sum(i*z for i, z in zip(x, fixed)))
                     for a, x in group if x[j] == 1]
            C = min(a+b for a, b in lines)
            D = min(a-b for a, b in lines)
            lo, hi = H-C, D-H
            choices = {z for y in left for z in (y-C, D-y)}
            if lo < hi:
                extend(t+((lo, hi),))
            elif lo == hi:
                choices.add(lo)
            for z in sorted(choices):
                if z < 0 and not any(t):
                    continue  # orient the incoming pair when no slot is free
                if test(group, fixed+(z,), q, H, left):
                    extend(t+(z,))

        extend(())

    visit(())
    return dict(counts=counts, families=leaves, records=log)


def centres(result):
    """Identify the sole free coordinate and return each midpoint and radius."""
    for B in result["families"]:
        free = [(i, j) for i, row in enumerate(B) for j, x in enumerate(row)
                if isinstance(x, tuple)]
        require(free == [(5, 4)], "free entry", B)
        lo, hi = B[5][4]
        require((hi-lo) % 2 == 0, "nonintegral midpoint")
        last = B[-1][:4]+((lo+hi)//2, B[-1][-1])
        yield B[:-1]+(last,), (hi-lo)//2


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    data = reconstruct(*read_short())
    if args.json:
        print(json.dumps(data, indent=2))
        return
    print("rank         ", *range(7))
    for key, a in data["counts"].items():
        print(f"{key:13}", *a)
    for B, h in centres(data):
        z = B[5][4]
        print(f"angle {B[1][0]}, final product in [{z-h},{z+h}] (doubled)")


if __name__ == "__main__":
    main()
