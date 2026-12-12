"""Zero-dependency physical admitters for Planck Plik primary contrast and affine neutrino response.

1. `planck_plik_contrast`: Independently reads raw hashed `plik.npz` (standard library only, no NumPy)
   and rebuilds exact-integer primary-CMB temperature contrast models (`L >= P` -> chi^2 >= 2526.87;
   `L >= 400 P` -> chi^2 >= 11583.92).
2. `camb_affine_neutrino_response`: Independently reads hashed `affine_samples.npz`, `plik.npz`,
   `lens_response.npz`, and DESI `mean.txt`/`cov.txt`, verifies all exact piecewise-quadratic active
   sets across tau in [0.04, 0.14], and rebuilds the exact IO-floor projection at tau = 0.060.
"""

from __future__ import annotations

import ast
from fractions import Fraction as F
import functools
import hashlib
import json
import math
from pathlib import Path
import struct
from typing import Any
from zipfile import ZipFile

from ..schema import check

PLIK_SHA = "86dea2d35eaf39a39e807cd63ec853a6f59d58b5e2ac2645e08b94ca8d487b49"
LENS_SHA = "6900f6fa26a1413e5145b11d6becc49eab43d7357b10fa33e289715a2e3fed01"
AFFINE_SHA = "99b919ace7878e9c90b235993680ff82d3009a2534744f6729f2546dcff4097e"
MEAN_SHA = "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585"
COV_SHA = "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"

PEAK_UNIT = 10**8
RESP_UNIT = 10**7
TAU_IDX = 5
FLOORS = ("zero", "NO", "IO")
FREE = (0, 1, 2, 3, 4, 6)
SHAPES = tuple(range(7, 16))
LO, HI = F(".04"), F(".14")


def _npy_array(archive: ZipFile, name: str, shape: tuple[int, ...]):
    raw = archive.read(name + ".npy")
    check(raw[:8] == b"\x93NUMPY\x01\x00", "Unknown NumPy format in archive")
    length = struct.unpack_from("<H", raw, 8)[0]
    head = ast.literal_eval(raw[10 : 10 + length].decode("ascii"))
    check(head == {"descr": "<f8", "fortran_order": False, "shape": shape}, f"Unexpected array shape/dtype for {name}")
    count = math.prod(shape)
    values = struct.unpack(f"<{count}d", raw[10 + length :])
    if len(shape) == 1:
        return values
    return [values[i : i + shape[1]] for i in range(0, count, shape[1])]


def _support(row) -> list[int]:
    return [i for i, v in enumerate(row) if v != 0]


@functools.lru_cache(maxsize=4)
def _ingest_plik(plik_path_str: str):
    plik_path = Path(plik_path_str)
    check(plik_path.is_file(), f"Missing plik.npz at {plik_path}")
    check(hashlib.sha256(plik_path.read_bytes()).hexdigest() == PLIK_SHA, "plik.npz SHA-256 mismatch")
    with ZipFile(plik_path) as archive:
        win = _npy_array(archive, "win", (215, 2509))
        low = _npy_array(archive, "low_win", (2, 2509))[0]
        y = _npy_array(archive, "data", (613,))
        L = _npy_array(archive, "chol", (613, 613))
        low_y = F(_npy_array(archive, "low_data", (2,))[0])
        low_s = F(_npy_array(archive, "low_err", (2,))[0])
    check(_support(low) == list(range(2, 16)), "Unexpected large-angle window")
    idx = [i for i, row in enumerate(win) if min(_support(row)) >= 150 and max(_support(row)) <= 250]
    check(idx == list(range(20, 30)), "Unexpected acoustic peak windows")
    low_scale = sum(map(F, low))
    weights = {i: 1 / (len(idx) * sum(map(F, win[i]))) for i in idx}
    peak = sum(w * F(y[i]) for i, w in weights.items())
    var_peak = sum(sum(w * F(L[i][j]) for i, w in weights.items()) ** 2 for j in range(max(idx) + 1))
    check(all(all(v == 0 for v in L[i][i + 1 :]) for i in idx), "Invalid Cholesky factor")
    return low_y / low_scale, (low_s / low_scale) ** 2, peak, var_peak


def admit_planck_plik_contrast(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit Planck PR3 Plik temperature contrast bounds (L >= P or L >= 400 P)."""
    domain = model_dict.get("domain")
    if domain == "Planck-PR3-temperature-large-angle-at-least-first-peak":
        ratio = 1
    elif domain == "Planck-PR3-temperature-large-angle-at-least-400-times-first-peak":
        ratio = 400
    else:
        raise ValueError(f"Unexpected Planck contrast domain: {domain!r}")

    plik_path = data_dir / "plik.npz"
    large, var_large, peak, var_peak = _ingest_plik(str(plik_path.resolve()))
    datum = math.floor(PEAK_UNIT * (ratio * peak - large))
    covariance = math.ceil(PEAK_UNIT**2 * (ratio**2 * var_peak + var_large))
    check(datum > 0 and covariance > 0, "Invalid projected Planck contrast")
    expected = {
        "kind": "lifted-linear-v1",
        "domain": domain,
        "input_sha256": PLIK_SHA,
        "data_unit_denominator": str(PEAK_UNIT),
        "A": [["1"]],
        "v": ["0"],
        "d": [str(datum)],
        "C": [[str(covariance)]],
        "B": [["1"]],
        "g": ["0"],
        "nonnegative": [False],
        "epsilon": "0",
        "error_set": "ellipsoid",
    }
    check(json.dumps(model_dict, sort_keys=True) == json.dumps(expected, sort_keys=True), "Planck Plik contrast model mismatch")


def _dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def _solve_linear(matrix, y):
    a = [[F(q) for q in row] + [F(z)] for row, z in zip(matrix, y, strict=True)]
    for i in range(len(a)):
        piv = a[i][i]
        check(piv > 0, "Active normal matrix has nonpositive pivot")
        for j in range(i + 1, len(a)):
            m = a[j][i] / piv
            for k in range(i + 1, len(a) + 1):
                a[j][k] -= m * a[i][k]
    sol = [F(0)] * len(a)
    for i in reversed(range(len(a))):
        sol[i] = (a[i][-1] - _dot(a[i][i + 1 : -1], sol[i + 1 :])) / a[i][i]
    return sol


def admit_camb_affine_neutrino_response(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit the 648-residual affine CAMB+Plik+ACT+DESI IO-floor projection at tau = 0.060."""
    cert_dir = Path(__file__).resolve().parents[2] / "certificates" / "cosmology_cmb"
    checks = [
        (cert_dir / "affine_samples.npz", AFFINE_SHA),
        (data_dir / "plik.npz", PLIK_SHA),
        (data_dir / "lens_response.npz", LENS_SHA),
        (data_dir / "mean.txt", MEAN_SHA),
        (data_dir / "cov.txt", COV_SHA),
    ]
    for path, digest in checks:
        check(path.is_file(), f"Missing affine response input {path}")
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"Hash mismatch on {path.name}")

    with ZipFile(cert_dir / "affine_samples.npz") as arc:
        center = _npy_array(arc, "center", (16,))
        xs = _npy_array(arc, "coordinates", (26, 16))
        raw = _npy_array(arc, "residuals", (26, 648))
    check(all(tuple(row) == center for row in xs[:3]) and all(v == 0 for v in center[7:]), "Bad affine reference coordinates")

    cols = []
    ptr = 3
    for i in range(16):
        left = ptr + 1 if i < 7 else 1
        for k in range(16):
            if k != i:
                check(xs[ptr][k] == center[k] == xs[left][k], "Wrong response direction")
        step = F(xs[ptr][i]) - F(xs[left][i])
        check(abs(step - (F(".36") if i < 7 else F(".075"))) < F("1e-13"), "Wrong response step")
        cols.append([round(RESP_UNIT * (F(a) - F(b)) / step) for a, b in zip(raw[ptr], raw[left], strict=True)])
        ptr += 2 if i < 7 else 1
    rs = [[round(RESP_UNIT * F(v)) for v in row] for row in raw[:3]]

    g_mat = [[_dot(a, b) for b in cols] for a in cols]
    c_tau = F(center[TAU_IDX])
    time_coord = lambda tau: (tau - F(".055")) / F(".007") - c_tau
    phys_tau = lambda t: F(".055") + F(".007") * (t + c_tau)

    curve_obj = json.loads((cert_dir / "affine_curve.json").read_text())
    check(set(curve_obj) == set(FLOORS), "Missing mass branch in affine_curve.json")

    io_pieces = []
    for branch, rows_c in curve_obj.items():
        r_vec = rs[FLOORS.index(branch)]
        h_vec = [_dot(a, r_vec) for a in cols]
        rr = _dot(r_vec, r_vec)
        edge = LO
        for row in rows_c:
            active = tuple(row["active"])
            check(tuple(sorted(set(active))) == active and set(active) <= set(SHAPES), "Invalid active shapes")
            idx = FREE + active
            gram_a = [[g_mat[i][j] for j in idx] for i in idx]
            h0 = [h_vec[i] for i in idx]
            h1 = [g_mat[i][TAU_IDX] for i in idx]
            s0, s1 = _solve_linear(gram_a, [-v for v in h0]), _solve_linear(gram_a, [-v for v in h1])
            ilo, ihi = time_coord(LO), time_coord(HI)
            lines = [(s0[k], s1[k]) for k, i in enumerate(idx) if i in SHAPES]
            for i in SHAPES:
                if i not in idx:
                    r_sub = [g_mat[i][j] for j in idx]
                    lines.append((h_vec[i] + _dot(r_sub, s0), g_mat[i][TAU_IDX] + _dot(r_sub, s1)))
            for c_val, b_val in lines:
                if b_val > 0:
                    ilo = max(ilo, -c_val / b_val)
                elif b_val < 0:
                    ihi = min(ihi, -c_val / b_val)
                else:
                    check(c_val >= 0, "Active set violates optimality")
            check(ihi >= ilo, "Empty optimality interval")
            a_end, b_end = phys_tau(ilo), phys_tau(ihi)
            cf = [
                (rr + _dot(h0, s0)) / RESP_UNIT**2,
                (2 * h_vec[TAU_IDX] + _dot(h0, s1) + _dot(h1, s0)) / RESP_UNIT**2,
                (g_mat[TAU_IDX][TAU_IDX] + _dot(h1, s1)) / RESP_UNIT**2,
            ]
            check(a_end == edge and b_end > a_end and (str(a_end), str(b_end)) == tuple(row["interval"]), "Interval gap/mismatch")
            check(list(map(str, cf)) == row["coefficients"], "Response polynomial mismatch")
            if branch == "IO":
                io_pieces.append((a_end, b_end, cf, (idx, s0, s1)))
            edge = b_end
        check(edge == HI, "Incomplete tau range")

    tau = F(".06")
    cf, (idx, s0, s1) = next((cf_p, sol_p) for a_p, b_p, cf_p, sol_p in io_pieces if a_p <= tau <= b_p)
    t = time_coord(tau)
    x = [a + t * b for a, b in zip(s0, s1, strict=True)]
    d_vec = [-F(v) - t * j for v, j in zip(rs[2], cols[TAU_IDX], strict=True)]
    u = [d_vec[k] - _dot([cols[i][k] for i in idx], x) for k in range(len(d_vec))]
    den = math.lcm(*(v.denominator for v in u))
    w = [int(v * den) for v in u]
    cd = math.gcd(*w)
    w = [v // cd for v in w]
    check(all(_dot(w, cols[i]) == 0 for i in FREE), "Free nuisance affects contrast")
    check(all(_dot(w, cols[i]) <= 0 for i in SHAPES), "Canonical response raises contrast")
    ob = _dot(w, d_vec)
    var = RESP_UNIT**2 * _dot(w, w)
    check(ob > 0 and ob**2 / var == cf[0] + t * (cf[1] + t * cf[2]), "Projected bound differs from profile minimum")

    expected = {
        "kind": "lifted-linear-v1",
        "domain": "Affine-canonical-IO-floor-at-tau-0.060",
        "input_sha256": AFFINE_SHA,
        "scale": str(RESP_UNIT),
        "A": [["1"]],
        "B": [["1"]],
        "g": ["0"],
        "v": ["0"],
        "nonnegative": [False],
        "d": [str(ob.numerator)],
        "C": [[str(var * ob.denominator**2)]],
        "epsilon": "0",
        "error_set": "ellipsoid",
    }
    check(json.dumps(model_dict, sort_keys=True) == json.dumps(expected, sort_keys=True), "Affine neutrino response model mismatch")
