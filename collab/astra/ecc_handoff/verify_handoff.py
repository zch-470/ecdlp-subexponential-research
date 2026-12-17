"""Check the baseline snapshot. Python 3.9+, no network or package installation."""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import os
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
CORE = (("projection", 24), ("finite", 20))
OTHER = ("general", "remainder", "neon_cm")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_files():
    # Check only archived files, so that separate follow-up notes are allowed.
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    seen = set()
    for item in manifest:
        digest, name = item.split("  ", 1)
        p = PurePosixPath(name)
        if name in seen or p.is_absolute() or ".." in p.parts or "\\" in name:
            raise ValueError("Invalid file entry " + name)
        seen.add(name)
        path = ROOT.joinpath(*p.parts)
        if not path.is_file() or sha(path) != digest:
            raise ValueError("Missing or modified file " + name)
    print("SHA-256 checks passed for %d archived files." % len(seen), flush=True)
    for name in [n for n, _ in CORE] + list(OTHER):
        path = ROOT / "outputs" / (name + "_checks.zip")
        if path.relative_to(ROOT).as_posix() not in seen:
            raise ValueError("Missing verification archive " + name)
        with zipfile.ZipFile(path) as z:
            members = z.namelist()
            if len(members) != len(set(members)) or z.testzip() is not None:
                raise ValueError("Invalid archive " + name)
            for key in members:
                parts = PurePosixPath(key).parts
                if name == "neon_cm" and parts[0] == "neon_cm_checks":
                    parts = parts[1:]
                if len(parts) != 1 or parts[0] in ("..", "/") or "\\" in key:
                    raise ValueError("Unexpected archive path " + key)
                local = ROOT / "checks" / name / parts[0]
                if local.relative_to(ROOT).as_posix() not in seen or local.read_bytes() != z.read(key):
                    raise ValueError("Unpacked check differs " + key)
    print("All five extracted check directories match the original archives.", flush=True)


def run_core():
    if sys.version_info < (3, 9):
        raise RuntimeError("Use Python 3.9 or later.")
    for name, n in CORE:
        src = ROOT / "checks" / name
        with tempfile.TemporaryDirectory(prefix="research-") as tmp:
            d = Path(tmp)
            for item in src.iterdir():
                if item.is_file() and item.suffix == ".py":
                    (d/item.name).write_bytes(item.read_bytes())
            print("Running %d checks in %s..." % (n, name), flush=True)
            proc = subprocess.run([sys.executable, "-B", "verify.py"], cwd=d,
                                  env=dict(os.environ, PYTHONUTF8="1", PYTHONOPTIMIZE="0"),
                                  stdout=subprocess.PIPE, encoding="utf-8", errors="replace")
            if proc.returncode:
                print(proc.stdout[-2000:], file=sys.stderr)
                raise SystemExit(proc.returncode)
            lines = proc.stdout.splitlines()
            if sum(line.startswith("=== ") and line.endswith(".py ===") for line in lines) != n:
                raise RuntimeError("Unexpected check count " + name)
            if not lines or not lines[-1].startswith("All %d " % n):
                raise RuntimeError("Expected completion marker not found " + name)
            same = lines == (src/"results.txt").read_text(encoding="utf-8").splitlines()
            print(lines[-1], "Reference output matched." if same else
                  "Printed output differs from the reference. Inspect the local run before relying on it.",
                  flush=True)
    print("Completed 44 fixed mathematical checks. This does not certify a general proof.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", action="store_true",
                        help="Also run 24 projection and 20 finite-scale checks in temporary directories.")
    args = parser.parse_args()
    verify_files()
    if args.core:
        run_core()
