"""Run the fixed, finite algebra checks. Never use Python's -O flag."""
from pathlib import Path
import subprocess
import sys

def main():
    if not __debug__:
        raise SystemExit("Run without -O so that all assertions are enabled.")
    scripts = ['check_pairing_boundary', 'check_gauss', 'check_chart_lift', 'check_synthetic', 'check_huge_trace',
               'check_trace_support', 'check_radix_pole', 'check_trace_shear', 'check_asymmetric',
               'check_asymmetric_complex', 'check_weights']
    for name in scripts:
        print(f'\n### {name}.py', flush=True)
        subprocess.run([sys.executable, '-E', '-B', str(Path(__file__).with_name(name+'.py'))],check=True)
    print("\nAll fixed Python checks passed.",flush=True)

if __name__=='__main__':
    main()
