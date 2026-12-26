"""Literal finite spectra for the quartet B and the period-eight pair F.

Only examples.json and the Python 3.11 standard library are needed.
The input bases are rows in upper triangular form. Recover every length
from the member Gram and the integer coefficients of a lattice vector.
"""
from collections import Counter
from math import isqrt
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parent


def require(good, message):
    if not good:
        raise ArithmeticError(message)


def check_basis(a, g, q):
    n = len(a)
    require(len(g) == len(q) == n and all(len(r) == n for r in a+g+q), "shape")
    for i in range(n):
        require(not any(a[i][:i]) and a[i][i] > 0, "basis order")
        for j in range(n):
            z = sum(g[k][l]*a[i][k]*a[j][l] for k in range(n) for l in range(n))
            require(q[i][j] == z == q[j][i], "matrix product")


def vector_list(a, q, bound):
    """All vectors through the Euclidean square bound in the ambient basis."""
    n = len(a)
    coeff = [0]*n
    def extend(i, room, value):
        if i == n:
            yield bound-room, value
            return
        t = isqrt(room)
        x = sum(a[k][i]*coeff[k] for k in range(i))
        m = a[i][i]
        linear = 2*sum(q[k][i]*coeff[k] for k in range(i))
        for v in range(-((t+x)//m), (t-x)//m+1):
            coeff[i] = v
            yield from extend(i+1, room-(x+m*v)**2, value+v*(linear+q[i][i]*v))

    yield from extend(0, bound, 0)


def verify(data):
    n = sum(data["blocks"])
    R, M, H, g = (data[k] for k in ("R", "M", "H", "ambient"))
    upper = R+8
    delta = sum(abs(v-M*(i == j)) for i in range(n) for j, v in enumerate(g[i]))
    # Each of the first upper+1 Euclidean levels lies in its own interval.
    require((2*upper+2)*delta < M and H == M*R+M//2, "separation")
    members = data["grams"]
    require(len(members) == len(data["normalized_bases"]) ==
            {"B": 4, "F": 2}[data["model"]], "members")
    first = None
    for a, q in zip(data["normalized_bases"], members):
        check_basis(a, g, q)
        hist = [0]*(R+1)
        inside = Counter()
        after = []
        for level, val in vector_list(a, q, upper):
            require((val <= H) == (level <= R), "cutoff")
            if level <= R:
                hist[level] += 1
                if level:
                    inside[val] += 1
            else:
                after.append(val)
        require(hist == data["euclidean_square_counts"], "Euclidean levels")
        require(inside.total()+1 == data["positive_list_size"], "index")
        require(after and min(after) > max(inside), "next length")
        terms = tuple(sorted(inside.items())), min(after)
        if first is None:
            first = terms
        require(first == terms, "different lists")
    return first


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", choices=("B", "F"), help="write the first N positive squared lengths as JSON")
    args = ap.parse_args()
    data = json.loads((ROOT/"examples.json").read_bytes())
    require(set(data) == {"B", "F"}, "models")
    for name in ([args.list] if args.list else ["B", "F"]):
        info = data[name]
        require(info["model"] == name, "name")
        terms, next_val = verify(info)
        if args.list:
            print(json.dumps([v for v, k in terms for _ in range(k)]+[next_val]))
            return
        print(name, len(info["grams"]), "members,", len(terms), "distinct below H,",
              info["positive_list_size"], "positive entries with the next one")
    print("PASS")


if __name__ == "__main__":
    main()
