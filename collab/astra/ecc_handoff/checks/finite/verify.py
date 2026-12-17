"""Offline driver. Run with a standard Python interpreter, assertions enabled."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
root=Path(__file__).resolve().parent
files = ["count_windows.py","check_finite_counts.py","check_budget.py",
         "check_readonly.py","check_stream_review.py","check_branch_stream.py",
         "check_entropy_stream.py","check_entropy_adaptive.py","check_two_hits.py","check_joint_budget.py","check_zero_error_capacity.py",
        "check_adaptive_many.py",
        "check_adaptive_rank.py",
        "check_adaptive_chain.py",
        "check_adaptive_power.py","check_adaptive_power_all.py",
        "check_chain_power.py",
        "check_formal_f17.py",
        "check_replay_pass_power.py",
        "check_local_replay_finite.py"]
for filename in files:
    print("===",filename,"===",flush=True)
    subprocess.run([sys.executable,"-E","-B",str(root/filename)],check=True,cwd=root)
print("All",len(files),"fixed checks passed.")

