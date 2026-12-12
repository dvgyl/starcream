"""Repeat the sixth-round calculations without modifying the archive.
Run with Python -IB and the project root. NumPy and Astropy are required.
"""
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Keep checks enabled.")
root=Path(sys.argv[1]).resolve()
lab=root/"pre-hackathon-research/sixth-round"
code=lab/"research-only"
records=lab/"records"
tests=["signed_rows","oblique","order","localization","mixtures","measurement","disjoint","direct","relocate"]
with TemporaryDirectory(prefix="starcream-verify-") as temp:
    scratch=Path(temp)
    for name in tests:
        copyfile(code/(name+".py"),scratch/(name+".py"))
    for name in ("projections","measurement-weights","disjoint-weights"):
        copyfile(records/(name+".json"),scratch/(name+".json"))
    for name in tests:
        output=scratch/(name+".json")
        cmd=[sys.executable,"-IB",str(scratch/(name+".py")),str(root),str(output)]
        if name=="measurement":
            cmd+=["--theorem",str(scratch)]
        subprocess.run(cmd,cwd=scratch,check=True,stdout=subprocess.DEVNULL)
        original=records/output.name
        result=output.read_bytes()
        if result!=original.read_bytes():
            raise ValueError("Different result for "+name)
        print(sha256(result).hexdigest(),original.name,flush=True)
