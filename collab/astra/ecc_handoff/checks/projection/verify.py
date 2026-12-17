"""Run the fixed, standalone mathematical checks. No external packages."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("This check requires assertions")
root=Path(__file__).resolve().parent
checks=["check_lift_area.py","check_lift_phase.py","check_second_lift.py","check_resonance.py",
        "check_window_sqrt.py","check_critical_gap.py","check_direction_stability.py","check_formal_07b.py","finite_certificate.py","area_certificate.py","polygon_certificate.py",
        "fixed_profile.py","moving_profile.py","small_checks.py",
        "saturated_check.py","check_vectors.py","large_h.py","check_window_integral.py","check_family_arcs.py","moving_checks.py",
        "check_three_aux.py",
        "check_six_aux.py",
        "check_critical_paths.py",
        "check_five_aux.py"]
for name in checks:
    print("===",name,"===",flush=True)
    subprocess.run([sys.executable,"-E","-B",str(root/name)],check=True,cwd=root)
print("All",len(checks),"offline checks passed.")

