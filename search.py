"""Recompute both extension enumerations and compare every point set."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory
import argparse
import json
import os
import subprocess

ROOT = Path(__file__).resolve().parent
FORMS = json.loads((ROOT / "sections.json").read_text())


def compile_program(program, work):
    binary = Path(work) / program
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++20", "-O3",
                    "-Wall", "-Wextra", str(ROOT / (program + ".cpp")),
                    "-o", str(binary)], check=True)
    return binary


def read_rows(form):
    f = ROOT / "ref" / (form["name"] + ".txt")
    lines = f.read_text().splitlines() if f.exists() else []
    rows = [tuple(map(int, line.split())) for line in lines]
    h = len(form["points"])
    if rows != sorted(set(rows)) or len(rows) != form["count"]:
        raise ValueError(f"Wrong reference size or repeats in {f}")
    digest = sha256()
    for row in rows:
        if len(row) != 21 - h or row[0] != 0 or row[-1] >= 1024 or tuple(sorted(set(row))) != row:
            raise ValueError(f"Malformed reference row in {f}")
        digest.update(pack(f"<{21 - h}H", *row))
    if digest.hexdigest() != form["sha256"]:
        raise ValueError(f"Wrong sorted reference digest for {f}")
    return rows


def execute(binary, form):
    result = subprocess.run([str(binary)], text=True, check=True, capture_output=True,
                            input=" ".join(map(str, form["points"])) + "\n")
    lines = result.stdout.splitlines()
    status, count, nodes = lines.pop().split()
    rows = sorted(tuple(map(int, s.split())) for s in lines)
    if status != "EXHAUSTED" or int(count) != len(rows) or int(nodes) < 1:
        raise ValueError(f"Incomplete search in {form['name']}")
    if rows != read_rows(form):
        raise ValueError(f"Disagreement in {binary.name} on {form['name']}")
    return f"{binary.name:17s} {form['name']:5s} {status} {int(count):3d} {int(nodes):10d}"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jobs", type=int, default=2)
    args = cli.parse_args()
    with TemporaryDirectory() as temp:
        programs = [compile_program(s, temp) for s in ("enumerate", "enumerate_affine")]
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            work = [pool.submit(execute, program, form)
                    for form in sorted(FORMS, key=lambda f: -len(f["points"]))
                    for program in programs]
            for job in work:
                print(job.result(), flush=True)
    print("Two independent searches agree with every reference row.")


if __name__ == "__main__":
    main()
