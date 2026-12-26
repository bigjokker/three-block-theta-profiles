"""Count the multiple profiles of three labelled or unlabelled blocks.

The counts are consequences of the classification in the article.
The optional range is a limit on the displayed table, not on the theorem.
"""
from collections import Counter
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from pathlib import Path
import sys
import argparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from models import NAMES, model, parameters, check

PERMS = tuple(permutations(range(3)))


def permute(p, a):
    return tuple(a[i] for i in p)


def small():
    """Every labelling of the 18 profiles, using its distinguishing data."""
    data = {}
    for name in NAMES:
        obj = model(name)
        c, b = parameters(name)
        widths = obj["blocks"]
        special = [int(name == "F" and i == 2) for i in range(3)]
        signature = tuple(zip(widths, c, b, special))
        for p in PERMS:
            key = name[0], permute(p, signature)
            check(key not in data or data[key] == name)
            data[key] = name
    check(len(data) == 44)
    return tuple(data)


SMALL = small()


@lru_cache(None)
def binary(a, b, c):
    """The eight multiplicities in order singles, missing-one pairs, two triples."""
    out = []
    for h in range(min(a, b, c)+1):
        for u in range(min(b, c)-h+1):
            for v in range(min(a, c-u)-h+1):
                for w in range(min(a-v, b-u)-h+1):
                    ones = (a-v-w-h, b-u-w-h, c-u-v-h)
                    for common in range(h+1):
                        out.append((ones, (u, v, w), common, h-common))
    return tuple(out)


def profiles(dims):
    perms = [p for p in PERMS if permute(p, dims) == dims]
    labels = Counter()
    classes = set()
    for k, attrs in SMALL:
        room = [x-a[0] for x, a in zip(dims, attrs)]
        if min(room) < 0:
            continue
        for ones, pairs, com, triangle in binary(*room):
            labels[k] += 1
            classes.add(min((k, permute(p, attrs), permute(p, ones),
                             permute(p, pairs), com, triangle) for p in perms))
    return labels, Counter(case[0] for case in classes)


def total(count, names="ACDEF"):
    return sum(count[k] for k in names)


def line(dims):
    ordered, kinds = profiles(dims)
    return (total(ordered), ordered["B"], total(kinds), kinds["B"], kinds["F"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--blocks", nargs=3, type=int, help="three positive ranks")
    args = ap.parse_args()
    if args.blocks:
        if min(args.blocks) < 1 or sum(args.blocks) > 24:
            ap.error("please supply positive block sizes summing to at most 24")
        ordered, kinds = profiles(tuple(args.blocks))
        print("Labelled", {k: ordered[k] for k in "ABCDEF"})
        print("Up to permutation", {k: kinds[k] for k in "ABCDEF"})
        return
    print("Blocks       Pairs and quartets    Up to permutation   F pairs")
    for n in range(5, 11):
        for d in combinations_with_replacement(range(1, n), 3):
            if sum(d) != n:
                continue
            a, b, c, e, f = line(d)
            if c+e:
                print(" x ".join(map(str, d)), f"  {a:10} {b:8} {c:10} {e:8} {f:8}")
    check(line((2, 2, 2)) == (14, 1, 6, 1, 1))
    print("PASS")


if __name__ == "__main__":
    main()
