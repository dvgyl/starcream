"""Admit the acoustic contrast bound using only the Python standard library."""
import ast
import hashlib
import json
import math
import struct
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "cosmology_breakthrough" / "plik.npz"
SHA = "86dea2d35eaf39a39e807cd63ec853a6f59d58b5e2ac2645e08b94ca8d487b49"
UNIT = 10**8


def require(ok, message):
    if not ok:
        raise ValueError(message)


def array(archive, name, shape):
    raw = archive.read(name + ".npy")
    require(raw[:8] == b"\x93NUMPY\x01\x00", "Unknown NumPy format.")
    length = struct.unpack_from("<H", raw, 8)[0]
    head = ast.literal_eval(raw[10:10+length].decode("ascii"))
    require(head == {"descr": "<f8", "fortran_order": False, "shape": shape},
            "Unexpected data type or dimension.")
    count = math.prod(shape)
    values = struct.unpack(f"<{count}d", raw[10+length:])
    if len(shape) == 1:
        return values
    return [values[i:i+shape[1]] for i in range(0, count, shape[1])]


def support(row):
    return [i for i, v in enumerate(row) if v != 0]


def ingest():
    require(hashlib.sha256(DATA.read_bytes()).hexdigest() == SHA, "Plik input hash mismatch.")
    with ZipFile(DATA) as archive:
        win = array(archive, "win", (215,2509))
        low = array(archive, "low_win", (2,2509))[0]
        y = array(archive, "data", (613,))
        L = array(archive, "chol", (613,613))
        low_y = F(array(archive, "low_data", (2,))[0])
        low_s = F(array(archive, "low_err", (2,))[0])
    require(support(low) == list(range(2,16)), "Unexpected large-angle window.")
    idx = [i for i,row in enumerate(win) if min(support(row)) >= 150 and max(support(row)) <= 250]
    require(idx == list(range(20,30)), "Unexpected acoustic peak windows.")
    # Normalize each window to unit response for a constant D_ell.
    low_scale = sum(map(F, low))
    weights = {i: 1/(len(idx)*sum(map(F, win[i]))) for i in idx}
    peak = sum(w*F(y[i]) for i,w in weights.items())
    var_peak = sum(sum(w*F(L[i][j]) for i,w in weights.items())**2 for j in range(max(idx)+1))
    require(all(all(v == 0 for v in L[i][i+1:]) for i in idx), "Invalid Cholesky factor.")
    return low_y/low_scale, (low_s/low_scale)**2, peak, var_peak


def projected_model(ratio=1):
    require(type(ratio) is int and ratio in (1,400),"Unknown temperature contrast.")
    large, var_large, peak, var_peak = ingest()
    # The predicted ratio times the peak minus the large-angle band is nonpositive.
    # Round the positive measured contrast down and its variance up.
    datum = math.floor(UNIT*(ratio*peak-large))
    covariance = math.ceil(UNIT**2*(ratio**2*var_peak+var_large))
    require(datum > 0 and covariance > 0, "Invalid projected measurement.")
    domain="Planck-PR3-temperature-large-angle-at-least-first-peak"
    if ratio!=1:
        domain="Planck-PR3-temperature-large-angle-at-least-400-times-first-peak"
    return {"kind":"lifted-linear-v1", "domain":domain,
            "input_sha256":SHA, "data_unit_denominator":str(UNIT), "A":[["1"]], "v":["0"],
            "d":[str(datum)], "C":[[str(covariance)]], "B":[["1"]], "g":["0"],
            "nonnegative":[False], "epsilon":"0", "error_set":"ellipsoid"}


def admit(model,ratio=1):
    """Admit the measured contrast for skies with L at least ratio times P."""
    expected = projected_model(ratio)
    require(json.dumps(model, sort_keys=True) == json.dumps(expected, sort_keys=True),
            "The model differs from the physical projection of the measured bands.")


def verify(ratio=1):
    name="peak" if ratio==1 else "peak400"
    raw = (ROOT/f"{name}_model.json").read_bytes()
    model = json.loads(raw)
    admit(model,ratio)
    cert = json.loads((ROOT/f"{name}_certificate.json").read_bytes())
    require(set(cert) == {"schema","kind","model_sha256","claim","w","multipliers"},
            "Unexpected certificate fields.")
    require(cert["model_sha256"] == hashlib.sha256(raw).hexdigest(), "Model hash mismatch.")
    require(cert["schema"] == "StarcreamCertificate/v1" and cert["kind"] == "distance",
            "Unknown certificate.")
    require(cert["w"] == ["1"] and cert["multipliers"] == ["1"], "Invalid contrast witness.")
    nums = cert["claim"]
    require(isinstance(nums, list) and len(nums)==2 and
            all(isinstance(s, str) and s.isascii() and s.isdecimal() and str(int(s))==s for s in nums),
            "Invalid rational bound.")
    n, d = map(int, nums)
    require(d > 0 and int(model["d"][0])**2*d >= n*int(model["C"][0][0]), "Bound is too large.")
    return F(n,d)


def generate(ratio=1):
    name="peak" if ratio==1 else "peak400"
    model = projected_model(ratio)
    raw = (json.dumps(model, separators=(",",":"))+"\n").encode()
    exact = F(int(model["d"][0])**2, int(model["C"][0][0]))
    claim = F(math.floor(exact*10**8),10**8)
    cert = {"schema":"StarcreamCertificate/v1", "kind":"distance",
            "model_sha256":hashlib.sha256(raw).hexdigest(), "w":["1"], "multipliers":["1"],
            "claim":[str(claim.numerator),str(claim.denominator)]}
    (ROOT/f"{name}_model.json").write_bytes(raw)
    (ROOT/f"{name}_certificate.json").write_text(json.dumps(cert,indent=2)+"\n")
    print(verify(ratio))


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--generate"]:
        for ratio in (1,400):
            generate(ratio)
    else:
        for ratio in (1,400):
            print(verify(ratio))

