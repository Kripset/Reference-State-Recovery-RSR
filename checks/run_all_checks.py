"""Rerun every check script of Paper 1 and compare what it writes with the committed output.

Usage: python run_all_checks.py [--skip-slow] [--figures]

The scripts are run in a temporary copy of checks/ (and of paper/, which some of them read), so the committed
files are never overwritten. For each script the runner compares
  - every file the script writes (JSON, CSV) with the committed file of the same name, byte for byte;
  - its standard output with <script>_output.txt, where that file exists (the committed record of the run).
Every script uses fixed seeds or no randomness at all, so a difference means the code, the data or the
installed numerical libraries have changed. checks_rebuild.py takes about 7 minutes; --skip-slow leaves it
out. The figure scripts are run only with --figures, and their PNG files are not compared, because fonts make
them differ by a few pixels between machines.

length3_resolve.wl needs Wolfram Language and is not run here. length3_exact.py decides the same 288
(class, signature) pairs in exact rational arithmetic and checks its counts against the committed output of
length3_resolve.wl, so the result of the .wl script is reproduced in Python.

Exit status 0 when everything matches. Writes nothing into checks/.
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

SCRIPTS = [
    # (script, slow, figure)
    ("checks_paper1.py", False, False),
    ("checks_audit8b.py", False, False),
    ("checks_diagrams.py", False, False),
    ("checks_rebuild.py", True, False),
    ("checks_sign_trees_phase.py", False, False),
    ("checks_chains_phase.py", False, False),
    ("checks_length4_search.py", False, False),
    ("checks_referee.py", False, False),
    ("checks_gaps.py", False, False),
    ("checks_excluded_point.py", False, False),
    ("checks_signs_exact.py", False, False),
    ("length3_witnesses.py", False, False),
    ("length3_exact.py", False, False),
    ("length4_exact.py", False, False),
    ("figures_paper1.py", False, True),
    ("figure_route_diagrams_split.py", False, True),
]


def digest(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def snapshot(folder):
    return {f: digest(os.path.join(folder, f)) for f in os.listdir(folder)
            if os.path.isfile(os.path.join(folder, f))}


def main():
    skip_slow = "--skip-slow" in sys.argv
    figures = "--figures" in sys.argv
    committed = snapshot(HERE)
    tmp = tempfile.mkdtemp(prefix="rsr_checks_")
    ok_all = True
    try:
        shutil.copytree(HERE, os.path.join(tmp, "checks"), ignore=shutil.ignore_patterns("__pycache__"))
        if os.path.isdir(os.path.join(REPO, "paper")):
            shutil.copytree(os.path.join(REPO, "paper"), os.path.join(tmp, "paper"))
        work = os.path.join(tmp, "checks")
        for script, slow, fig in SCRIPTS:
            if (slow and skip_slow) or (fig and not figures):
                print(f"SKIP  {script}")
                continue
            before = snapshot(work)
            t0 = time.time()
            res = subprocess.run([sys.executable, script], cwd=work, capture_output=True, text=True)
            dt = time.time() - t0
            after = snapshot(work)
            problems = []
            if res.returncode != 0:
                problems.append(f"exit status {res.returncode}: {res.stderr.strip().splitlines()[-1:]}")
            for f, h in sorted(after.items()):
                if before.get(f) == h or f.endswith(".png") or f.endswith(".pyc"):
                    continue
                if f not in committed:
                    problems.append(f"writes {f}, which is not committed")
                elif committed[f] != h:
                    problems.append(f"{f} differs from the committed copy")
            rec = script[:-3] + "_output.txt"
            if rec in committed and not any(after.get(rec) != before.get(rec) for _ in [0]):
                # the script does not write its record itself: compare its standard output with it
                if res.stdout != open(os.path.join(HERE, rec), encoding="utf-8").read():
                    problems.append(f"standard output differs from {rec}")
            status = "OK  " if not problems else "FAIL"
            ok_all &= not problems
            print(f"{status}  {script}  ({dt:.0f} s)" + "".join("\n        " + p for p in problems))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("All outputs match the committed copies." if ok_all else "Some outputs differ: see FAIL lines above.")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
