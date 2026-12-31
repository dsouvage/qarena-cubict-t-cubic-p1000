"""Replay the QArena cubict certificate from source using an offline C++20 compiler."""

from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import shlex
from subprocess import run, PIPE
import sys
from tempfile import TemporaryDirectory
from time import monotonic

BASE = Path(__file__).resolve().parent
C = BASE / "census"
EXPECTED = {
    "supports.txt": "b6f9864016efa53f3f40662077c0864117121bdcf403f0dc5559bfc8e3da1b2a",
    "orbits.txt": "4807b47022c7024c19f02c58df79ac2b39c8d057341cea9f704135edeee23d91",
    "screened.txt": "3f502b6e9e429ba18158889f4a32094a565a86547b8f80a47e69f83bfbbc0e23",
    "search.txt": "d2b4102a21f5d7b092ea06a6662d7f174d1c9f77f331e70543305aaa392d805c",
    "projections.txt": "2ebb163f93c6606b26b7c8e4c99bc82c4347a25f45ced86f2b5b966f3d707b9b",
}
BINS = ("supports", "orbits", "screen", "screen-direct", "phases")


def compile_programs(outdir):
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    for name in BINS:
        src = name.split("-")[0] + ".cpp"
        flags = ["-DDIRECT_FACES"] if name == "screen-direct" else []
        run([*compiler, "-std=c++20", "-O3", *flags, C / src, "-o", outdir / name],
            check=True)


def replay(outdir):
    def check(name, data, expected, *args):
        start = monotonic()
        raw = run([outdir / name, *args], input=data, stdout=PIPE, check=True).stdout
        if raw != (C / expected).read_bytes():
            raise RuntimeError(f"{name} did not reproduce {expected}")
        print(f"{name} reproduced {expected} in {monotonic()-start:.1f} s.", flush=True)
        return raw

    def python_check(path, *files):
        run([sys.executable, "-I", "-B", path, *files], check=True, cwd=BASE)

    for f, digest in EXPECTED.items():
        if sha256((C / f).read_bytes()).hexdigest() != digest:
            raise RuntimeError(f"Incorrect digest for {f}")
    python_check(BASE / "check.py")
    python_check(C / "controls.py", *(outdir / f for f in BINS[2:]))
    supports = check("supports", b"", "supports.txt")
    check("orbits", supports, "orbits.txt")
    python_check(C / "masses.py", C / "orbits.txt")
    families = check("screen", supports, "screened.txt")
    check("screen-direct", supports, "screened.txt")
    check("phases", families, "projections.txt", "--plan")
    python_check(C / "projections.py", C / "screened.txt", C / "projections.txt", C / "search.txt")
    check("phases", families, "search.txt")
    print("PASS. All 47,750,070 blocks excluded. The 15-input witness passes.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python optimization disabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, help="use existing compiled executables in this directory")
    args = parser.parse_args()
    if args.bin:
        replay(args.bin.resolve())
    else:
        with TemporaryDirectory(prefix="cubict-") as d:
            compile_programs(Path(d))
            replay(Path(d))


if __name__ == "__main__":
    main()
