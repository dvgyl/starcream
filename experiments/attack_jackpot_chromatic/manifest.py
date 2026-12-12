"""Write or check the release hashes, reference inputs and size limit."""
import argparse
import hashlib
import json
from pathlib import Path

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
PREV=OUT.parent/"attack_jackpot_4band"
DIRECT=ROOT/"datasets/jackpot/multiband"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def inventory():
    refs=[*sorted(DIRECT.glob("*.fits")),PREV/"registration.json",PREV/"hst.json",
          PREV/"calibrated_bounds.json",*(PREV/"calibration"/(b+".xml") for b in ("F336W","F438W","F814W","F160W"))]
    files=sorted(p for p in OUT.rglob("*") if p.is_file() and p!=OUT/"manifest.json")
    return dict(schema="JackpotChromaticManifest/v1",algorithm="SHA-256",
             files={p.relative_to(OUT).as_posix():{"bytes":p.stat().st_size,"sha256":digest(p)} for p in files},
             external_inputs={p.relative_to(ROOT).as_posix():digest(p) for p in refs},
             byte_limit=25000000,
             external_calibration_sources={
              "calibration/12088.pdf":"https://www.stsci.edu/jwst/phase2-public/12088.pdf",
              "calibration/visit.xml":"https://www.stsci.edu/jwst-program-info/visits/?program=12088&download=",
              "calibration/{Ell2,Ell5}_template_norm.sed":"https://www.iasf-milano.inaf.it/~polletta/templates/data/swire_library.tar.gz",
              "calibration/JWST_filter_curves":"https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/NIRCam.F115W",
              "calibration/uvis_ee.csv":"https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration/uvis-encircled-energy",
              "calibration/ir_ee.txt":"https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration/ir-encircled-energy",
              "calibration/acs_ee.txt":"https://www.stsci.edu/hst/instrumentation/acs/data-analysis/aperture-corrections",
              "calibration/he_figure1.png":"https://arxiv.org/html/2506.07978v1/normalized_residuals.png"})
def main():
    arg=argparse.ArgumentParser();arg.add_argument("--check",action="store_true");args=arg.parse_args()
    m=inventory();path=OUT/"manifest.json"
    if args.check:
        if json.loads(path.read_text())!=m:raise ValueError("Release inventory or SHA-256 digest differs")
    else:path.write_text(json.dumps(m,sort_keys=True,indent=2)+"\n")
    total=path.stat().st_size+sum(v["bytes"] for v in m["files"].values())
    if total>=m["byte_limit"]:raise ValueError("Release exceeds the file size budget")
    print(f"{len(m['files'])+1} files, {total} bytes, {len(m['external_inputs'])} external inputs.")
if __name__=="__main__":main()

