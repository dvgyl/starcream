"""Collect verified outer-law bounds."""
from pathlib import Path
import os,json
from importlib.util import module_from_spec, spec_from_file_location
spec=spec_from_file_location("outer",Path("outer_check.py"))
m=module_from_spec(spec)
spec.loader.exec_module(m)
root=Path(os.environ["ROOT"])
m.v.read(root)
m.validate_formulas()
tests=m.allowed(root)
def family(a,w,keys):
    return dict(first=a,mass=w,ranges=[json.loads(Path("unknown_"+k+".json").read_bytes()) for k in keys])
families=[family("1.7","2.075","AB")]
if Path("unknown_C.json").is_file():families.append(family("1.95","1.995","C"))
doc=dict(scale=str(m.S),files=m.v.FILES,examples=tests,
         checker_sha256=m.v.digest(Path("outer_check.py")),common_sha256=m.v.digest(Path("check.py")),
         families=families)
Path("outer.json").write_text(json.dumps(doc,indent=1)+'\n')
