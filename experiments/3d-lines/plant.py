#!/usr/bin/env python3
"""Test the tests: plant one bug at a time in a copy of a source file, link it into its test, and see the test fail.

  bin/dev cmake --build build && bin/dev python3 experiments/3d-lines/plant.py [WORD...]

The list is planted.txt, beside this file. With words, only the bugs of the tests or sources they name, or whose description holds one. Nothing in src/ is touched. A bug that is caught fails the
test, by a check or by an exception; the tests must pass without it. One that the test lets through is printed as MISSED, and the exit code is 1.
"""
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BUILD = ROOT / "build"


def bugs():
    """(source, test, what is wrong, the text, what it becomes): blocks of the list, parted by empty lines."""
    for block in (HERE / "planted.txt").read_text().split("\n\n"):
        lines = [l for l in block.strip().splitlines() if not l.startswith("#")]
        if lines:
            where, old, new = lines
            source, test, what = (w.strip() for w in where.split("|"))
            yield source, test, what, old[2:], new[2:]


def sh(command, cwd=BUILD, limit=600):
    return subprocess.run(command, shell=True, cwd=cwd, capture_output=True, text=True, timeout=limit)


def main():
    compile_of = {Path(c["file"]).name: c for c in json.loads(sh("ninja -t compdb").stdout) if c["file"].endswith(".C") and " -c " in c["command"]}

    def run(numbered):
        k, (source, test, what, old, new) = numbered
        text = (ROOT / "src" / source).read_text()
        if text.count(old) != 1:
            return f"BAD ENTRY: {what}: its text is {text.count(old)} times in {source}", False
        work = BUILD / "planted" / str(k)
        work.mkdir(parents=True, exist_ok=True)
        (work / source).write_text(text.replace(old, new))
        entry = compile_of[source]
        made = sh(entry["command"].replace(entry["output"], f"{work}/bug.o").replace(entry["file"], f"{work}/{source}"))
        if made.returncode:
            return f"DOES NOT COMPILE: {what}: {made.stderr[-600:]}", False
        target = f"test/cxx/test_{test}"
        link = sh(f"ninja -t commands {target}").stdout.strip().splitlines()[-1].replace(f"-o {target}", f"{work}/bug.o -o {work}/run")
        made = sh(link)
        if made.returncode:
            return f"DOES NOT LINK: {what}: {made.stderr[-600:]}", False
        try:
            ran = sh("./run", work)
        except subprocess.TimeoutExpired:
            return f"caught  {source:12} {what} (it does not end)", True
        first = next((l.strip() for l in ran.stderr.splitlines() if "FAILED" in l), f"exit code {ran.returncode}")
        first = first.split("/")[-1].removeprefix("FAILED: ")
        return (f"caught  {source:12} {what}  [{first[:90]}]", True) if ran.returncode else (f"MISSED  {source:12} {what}", False)

    chosen = [b for b in bugs() if len(sys.argv) < 2 or any(w in (b[0], b[1]) or w in b[2] for w in sys.argv[1:])]
    if not chosen:
        sys.exit("plant.py: no such bug")
    with ThreadPoolExecutor(int(os.environ.get("AT_ONCE", "8"))) as pool:
        tests = sorted({b[1] for b in chosen})
        for test, ran in zip(tests, pool.map(lambda t: sh(f"./test_{t}", BUILD / "test/cxx"), tests)):
            if ran.returncode:
                sys.exit(f"plant.py: test_{test} fails with no bug planted, and would catch anything")
        results = list(pool.map(run, enumerate(chosen)))
    for line, _ in results:
        print(line)
    print(f"{sum(good for _, good in results)} of {len(results)} caught")
    return 0 if all(good for _, good in results) else 1


if __name__ == "__main__":
    sys.exit(main())
