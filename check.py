"""Reproduce the example first. Add --full for the classification checks."""
from pathlib import Path
import argparse
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def run(*args):
    result = subprocess.run([sys.executable, "-I", "-B", *args],
                            cwd=HERE, text=True, stdout=subprocess.PIPE,
                            check=True)
    return result.stdout


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    print(run("audit.py").strip(), flush=True)
    first = json.loads(run("recover.py", "--json"))
    need(first["counts"]["reached"] == [1, 1, 6, 6, 4, 14, 7], "row counts")
    need(first["counts"]["completed rows"] == [0, 1, 6, 7, 4, 22, 28], "finite")
    need(len(first["visited"]) == 39, "visited")
    iv = first["interval_records"]
    need(len(iv) == 10 and all((r["lower"], r["upper"]) == (-8, 8) for r in iv),
         "closed intervals")
    need(sorted(r["excess"] for r in iv) == [0]*2+[1]*4+[2]*4, "excess")
    need(sorted(r["first_missing"] for r in iv) == [829]*9+[936], "missing")
    need(all(r["trace"] == 2820 for r in iv), "interval traces")
    need([x["q"] for x in first["visited"] if x["k"] == 6].count(837) == 3,
         "trace exclusions")
    print("PASS inverse, 39 nodes, 10 intervals, 4 matrices", flush=True)
    fixture = json.loads(run("quartet.py", "--json"))
    cases = sorted(fixture["models"], key=lambda a: a["angle"])
    need([a["gram2"] for a in cases] == first["grams2"], "match")
    need([a["angle"] for a in cases] == [144, 148, 152, 156], "classes")
    need(all(a["moving"] == [-1, 1] for a in cases), "slopes")
    need(len(fixture["prefix_pairs"]) == 40 and fixture["next"] == 1088,
         "first 81")
    print("PASS quartet, four distinct angles, cutoff 81", flush=True)
    short = json.loads(run("intervals.py", "--json"))
    expected = {"completed": [0,1,6,10,20,29,49], "reached": [1,1,6,9,16,21,23],
                "segments": [0,0,0,0,0,2,34], "rectangles": [0,0,0,0,0,0,6],
                "excess": [0,0,0,1,4,8,26], "missing": [0,0,0,0,0,0,19]}
    need(short["counts"] == expected and len(short["records"]) == 116, "short tree")
    finals = [w for w in short["records"] if w["rank"] == 6 and w["result"] != "excess"]
    need(len(finals) == 23 and all(w["trace"] <= 2820 and w["q"] >= 829 for w in finals)
         and sorted(w["dimension"] for w in finals if w["result"] == "missing")
         == [1]*14+[2]*5, "trace")
    need(len(short["families"]) == 4, "interval count")
    for b, g in zip(short["families"], first["grams2"]):
        z = g[5][4]
        need(b[5][4] == [z-32, z+32], "last product")
        b[5][4] = z
        need(b == g, "midpoint")
    print("PASS 77 entries, four complete intervals and four matching centres", flush=True)
    lengths = json.loads(run("distinguish.py", "--json"))
    sweep = lengths["sweep"]
    need(len(lengths["constants"]) == 77 and len(lengths["moving"]) == 5 and
         [sweep[a] for a in ("positive_tests", "comparisons", "volume", "full")]
         == [68, 1904, 99, 173], "comparisons")
    print("PASS 1904 comparisons, sharp cutoffs 99 and 173", flush=True)
    if not args.full:
        return
    for file in ("operators", "planes", "duality", "census", "spectra", "lengths"):
        output = run(file+".py")
        need(output.endswith("PASS\n"), file)
        print("PASS", file, flush=True)
    bank = json.loads((HERE/"examples.json").read_bytes())
    for name in ("B", "F"):
        item = json.loads(run("spectra.py", "--model", name))
        need(item == bank[name], "stored "+name)
        need(json.loads(run("models.py", name))["row_bases"] == item["row_bases"],
             "basis "+name)
        lengths = json.loads(run("lengths.py", "--list", name))
        need(len(lengths) == item["positive_list_size"] and lengths == sorted(lengths)
             and lengths[-2] <= item["H"] < lengths[-1], "endpoint "+name)
    print("PASS two integral examples and their finite lists")


if __name__ == "__main__":
    main()
