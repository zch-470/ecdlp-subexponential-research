"""Repeat the finite checks from round 1. No downloads. Optional --reviews also needs mpmath and numpy."""
from pathlib import Path
import hashlib
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
TOPICS = ('coupling','jets','shell','factor','transfer','kiltz','surface')

def main():
    if not __debug__ or sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10+ with assertions enabled.")
    tex=ROOT/'kiltz'/'fourfold.tex'
    assert hashlib.sha256(tex.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='6d532673a20e8e4c3a2ac0d881f4bae1f1be11fb068c49c64cedf1b8a5c493b7'
    topics=TOPICS if "--reviews" not in sys.argv else tuple(sorted(p.name for p in ROOT.glob("review*") if p.is_dir()))
    scripts=[p for d in topics for p in sorted((ROOT/d).glob('check_*.py'))]
    assert all(any(p.parent.name==d for p in scripts) for d in topics)
    for path in scripts:
        print(f"### {path.relative_to(ROOT).as_posix()}",flush=True)
        # Ignore PYTHONOPTIMIZE in children. Keep each helper's sibling imports local.
        run=subprocess.run([sys.executable,'-E','-B','-X','utf8',path.name],
                           cwd=path.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(run.stdout.decode('utf-8').replace('\r\n','\n').rstrip(),flush=True)
        run.check_returncode()
    for d in topics+('round1',):
        for p in (ROOT/d).glob('*.md'):
            for href in re.findall(r'\]\(([^)\s]+)\)',p.read_text(encoding='utf-8')):
                if '://' in href or href.startswith('#') or not href.split('#')[0].endswith(('.md','.tex','.py','.txt','/')):
                    continue
                dest=(p.parent/href.split('#')[0]).resolve()
                if dest.is_relative_to(ROOT):
                    assert dest.exists(), (p,href)
    print(f"PASS: {len(scripts)} finite verification programs. No end-to-end solver tested.")

if __name__=='__main__': main()
