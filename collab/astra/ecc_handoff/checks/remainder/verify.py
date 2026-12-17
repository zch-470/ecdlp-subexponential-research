"""Run the five fixed mathematical checks."""
from pathlib import Path
import sys
import subprocess

if not __debug__:
    raise SystemExit("Run without -O or -OO")
for name in ("budget","directions","e8","bivariate","timing_gaussian"):
    filename=Path(__file__).with_name("check_"+name+".py")
    print("\n"+filename.name,flush=True)
    subprocess.run([sys.executable,"-B","-E",str(filename)],check=True)
print("\nAll five fixed checks passed.")

