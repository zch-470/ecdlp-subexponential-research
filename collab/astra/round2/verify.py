"""Reproduce the bounded experiments. Use --partner for separate read-only audit replays."""
from pathlib import Path
from hashlib import sha256
import platform
import re
import subprocess
import sys
from urllib.parse import unquote

ROOT=Path(__file__).resolve().parent
COLLAB=ROOT.parent.parent
PARTNER=("audit_040_recovery_compiler","audit_048_power_window_and_frontierC",
         "audit_051_windows_unrestricted","audit_054_amplify_and_frontierC",
         "audit_063_odd_embedding_triple","audit_065_tree","audit_069_clusters",
         "audit_069_residue_stream_rough")
def check_links():
    count=0
    for path in sorted(ROOT.rglob("*.md")):
        for ref in re.findall(r'\]\(([^)\s]+)\)',path.read_text(encoding="utf-8-sig")):
            rel=unquote(ref.split('#')[0])
            if not rel or '://' in rel:continue
            if not rel.endswith((".md",".txt",".py",".tex",".log","/")):continue
            tgt=(path.parent/rel).resolve()
            if not tgt.is_file() and not tgt.is_dir():raise ValueError((str(path),rel))
            count+=1
    print("Verified local link targets",count)
def main():
    if not __debug__ or sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10+ with assertions enabled.")
    if sys.argv[1:] not in ([],["--partner"]):raise SystemExit("Optional flag --partner only.")
    partner=len(sys.argv)>1
    print("Python",platform.python_version())
    scripts=[COLLAB/"neon"/"audits"/(s+".py") for s in PARTNER] if partner else sorted(
        path for path in ROOT.rglob("*.py") if path != Path(__file__).resolve())
    assert scripts
    for path in scripts:
        before=sha256(path.read_bytes()).hexdigest()
        print("###",path.relative_to(COLLAB).as_posix(),before[:16],flush=True)
        proc=subprocess.run([sys.executable,"-E","-B","-X","utf8",str(path)],
                            cwd=COLLAB,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(proc.stdout.decode("utf-8").replace("\r\n","\n").strip(),flush=True)
        proc.check_returncode()
        assert sha256(path.read_bytes()).hexdigest()==before
    if not partner:check_links()
    print("PASS",len(scripts),"bounded programs. No full-scale ECDLP solver or timing benchmark.")
if __name__=="__main__":main()
