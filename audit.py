"""Check the file list and SHA-256 payloads without trusting the other programs."""
import argparse
from hashlib import sha256
from pathlib import Path
import re

here = Path(__file__).resolve().parent


def verify():
    seen = set()
    for line in (here/"SHA256SUMS").read_text("ascii").splitlines():
        h, name = line.split("  ", 1)
        if not re.fullmatch(r"[0-9a-f]{64}", h) or name in seen:
            raise ValueError("Malformed digest or repeated entry")
        if not re.fullmatch(r"(?:LICENSES/)?[A-Za-z0-9.][A-Za-z0-9._-]*", name):
            raise ValueError("Malformed package path")
        obj = here/name
        if not obj.is_file() or not obj.resolve().is_relative_to(here):
            raise ValueError("Missing or invalid file " + name)
        if sha256(obj.read_bytes()).hexdigest() != h:
            raise ValueError("Changed file " + name)
        seen.add(name)
    required = set("""audit.py check.py .gitattributes census.py models.py operators.py planes.py spectra.py lengths.py duality.py
                      recover.py quartet.py intervals.py distinguish.py examples.json prefix.txt paper.tex paper.pdf eighty-one.tex eighty-one.pdf
                      LICENSE.md LICENSES/CC-BY-4.0.txt LICENSES/MIT.txt README.md SOURCES.md CITATION.cff VERIFY.md""".split())
    if seen != required:
        raise ValueError("Incomplete or unexpected file list")
    print("PASS", len(seen), "file hashes")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    verify()
