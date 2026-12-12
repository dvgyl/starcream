"""Zero-dependency physical admitter for the coupled 4-band HST chromatic lensing bounds
on SDSS J0946+1006 ("The Jackpot", Attack 3).

Hardens against spoofing by verifying hard-coded SHA-256 hashes of BOTH the 4 raw HST
FITS cutouts AND all 4 calibration/fit artifact files (`aperture_weights.u32.zlib`,
`photometry.json`, `forward.json`, `jwst_12088_preregistration.json`), plus independently
replaying the 512x512 FFT PSF-matching aperture operator and exact dyadic pixel sums.
"""

from __future__ import annotations

import cmath
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
import struct
import zlib
from pathlib import Path
from typing import Any

from ..schema import check, parse_int

BANDS = ("F336W", "F438W", "F814W", "F160W")
INSTS = ("wfc3_uvis", "wfc3_uvis", "acs_wfc", "wfc3_ir")
RAW_FITS_SHA256 = (
    "ca71c150410d3e2dc73b2ddc988e00c0e0be1265b5c6eab5d6fcf1bc5aafa7d3",
    "555948aacd5ed7832f8c8cc6fbeaf5b851042bd8c7620871d387417b9cae4ed6",
    "32241ecfcdc437cfc65508978713cf97ff6278072064a14deb59735202e68bd2",
    "48d6f82b087819dd24e9a396162b6073fc7008c1d7225362b7712a3539317e7d",
)
# Hard-coded SHA-256 digests of the verified fit/calibration outputs (fixes Defect 2).
PINNED_ARTIFACTS_SHA256 = {
    "aperture_weights.u32.zlib": "a04d3c7774f6fc529ba6a632e87af777115125b7c959c49da3bc52729a7f318d",
    "photometry.json": "211a637bcefcace670234219f9ca7d468c00d54f865c02b2d38da0ec9b1c28c7",
    "forward.json": "faf19e240d1069fb5d2f841b79d6eaa61a24ad502b7c69eab51a109bdee3705f",
    "jwst_12088_preregistration.json": "f71b326c810d300a1255e55d004df0b203bbe21753da2dea05ada52e143003da",
}

UNIT = 10**6
RATIO = 1000
WEIGHT = 10**9
PAIRS = ((2, 1), (2, 0), (3, 2), (3, 1))
GROUPS = ("foreground", "colour", "forward", "coupled")
DEFAULT_ARTIFACTS_DIR = Path(__file__).resolve().parents[2] / "certificates" / "jackpot_chromatic"


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _strict_json(p: Path) -> Any:
    def obj(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        d = dict(pairs)
        check(len(pairs) == len(d), f"Duplicate JSON key in {p.name}")
        return d

    def invalid(s: str) -> Any:
        raise ValueError(f"Invalid JSON constant {s!r} in {p.name}")

    return json.loads(p.read_text(), object_pairs_hook=obj, parse_constant=invalid)


def _frac(x: Any) -> F:
    return F(str(x))


def _lower(x: Any, scale: int = UNIT) -> int:
    return math.floor(_frac(x) * scale)


def _upper(x: Any, scale: int = UNIT) -> int:
    return math.ceil(_frac(x) * scale)


def _raw_hdus(path: Path) -> list[tuple[dict[str, str], bytes]]:
    data = path.read_bytes()
    at = 0
    result = []
    while at < len(data):
        h: dict[str, str] = {}
        while True:
            card = data[at : at + 80].decode("ascii")
            at += 80
            k = card[:8].strip()
            if k == "END":
                break
            if card[8:10] != "= ":
                continue
            s = card[10:].strip()
            h[k] = s[1 : s.index("'", 1)].strip() if s.startswith("'") else s.split("/")[0].strip()
        at = (at + 2879) // 2880 * 2880
        axes = [int(h[f"NAXIS{i + 1}"]) for i in range(int(h["NAXIS"]))]
        check(int(h.get("PCOUNT", 0)) == 0 and int(h.get("GCOUNT", 1)) == 1, "Unexpected FITS groups")
        size = (math.prod(axes) if axes else 0) * abs(int(h["BITPIX"])) // 8
        result.append((h, data[at : at + size]))
        at += (size + 2879) // 2880 * 2880
    check(at == len(data) and len(result) == 3, "Unexpected FITS layout")
    return result


def _check_aperture_operator(photo: dict[str, Any], art_dir: Path) -> None:
    size = 512
    bitrev = [int(f"{i:09b}"[::-1], 2) for i in range(size)]
    roots = [cmath.exp(-2j * math.pi * i / size) for i in range(size // 2)]

    def fft(x: list[complex]) -> list[complex]:
        y = [x[j] for j in bitrev]
        stride = 1
        while stride < size:
            step = size // (2 * stride)
            for start in range(0, size, 2 * stride):
                for j in range(stride):
                    k = start + j
                    v = y[k + stride] * roots[j * step]
                    y[k + stride] = y[k] - v
                    y[k] += v
            stride *= 2
        return y

    def fft2(arr: list[list[complex]]) -> list[tuple[complex, ...]]:
        return list(zip(*(fft(list(row)) for row in zip(*(fft(r) for r in arr)))))

    def interpolate(arr: list[list[float]], x: float, y: float) -> float:
        i, j = math.floor(x), math.floor(y)
        s = 0.0
        for dy in (0, 1):
            for dx in (0, 1):
                if 0 <= j + dy < len(arr) and 0 <= i + dx < len(arr[0]):
                    s += arr[j + dy][i + dx] * (1 - abs(x - i - dx)) * (1 - abs(y - j - dy))
        return s

    def plane() -> list[list[complex]]:
        return [[0.0] * size for _ in range(size)]

    cx, cy = photo["marker_xy"]
    ap = plane()
    for y in range(int(cy) - 10, int(cy) + 11):
        for x in range(int(cx) - 10, int(cx) + 11):
            ap[y][x] = (
                sum(
                    (x - cx + (i + 0.5) / 6 - 0.5) ** 2 + (y - cy + (j + 0.5) / 6 - 0.5) ** 2 <= 8.5**2
                    for i in range(6)
                    for j in range(6)
                )
                / 36
            )
    af = fft2(ap)
    ks = []
    for desc, (ox, oy) in zip(photo["psf_calibration"], photo["offsets_xy"]):
        px, py = ox - round(ox), oy - round(oy)
        half = 51
        side = 2 * half + 1
        s = desc["sigma_arcsec"]
        a = desc["weights"]
        check(all(v > 0 for v in s) and all(v >= 0 for v in a) and abs(sum(a) - 1) < 1e-8, "Invalid flight PSF")

        def value(i: int, j: int) -> float:
            r2 = ((i - half - px) * 0.04) ** 2 + ((j - half - py) * 0.04) ** 2
            return sum(z * math.exp(-0.5 * r2 / w**2) / w**2 for w, z in zip(s, a)) if r2 <= 4 else 0.0

        raw = [[value(i, j) for i in range(side)] for j in range(side)]
        aligned = [[interpolate(raw, i + px, j + py) for i in range(side)] for j in range(side)]
        total = sum(map(sum, aligned))
        kernel = plane()
        for j, row in enumerate(aligned):
            for i, z in enumerate(row):
                kernel[(j - half) % size][(i - half) % size] = z / total
        ks.append(fft2(kernel))

    packed = zlib.decompress((art_dir / "aperture_weights.u32.zlib").read_bytes())
    for k, (ox, oy) in enumerate(photo["offsets_xy"]):
        others = [ks[j] for j in range(4) if j != k]
        prod = [[(v.conjugate() * b * c * d) for v, b, c, d in zip(*rows)] for rows in zip(af, *others)]
        conv = fft2(prod)
        cropped = [[conv[j][i].real / size**2 for i in range(150)] for j in range(150)]
        reference = struct.unpack_from("<22500I", packed, k * 22500 * 4)
        worst = max(
            abs(w - round(max(0.0, interpolate(cropped, i - ox, j - oy)) * WEIGHT))
            for (j, i), w in zip(((j, i) for j in range(150) for i in range(150)), reference)
        )
        check(worst <= 1, "Independent PSF and aperture reconstruction failed")


def _replay_pixels(data_dir: Path, art_dir: Path) -> tuple[list[int], list[list[str]]]:
    packed = zlib.decompress((art_dir / "aperture_weights.u32.zlib").read_bytes())
    check(len(packed) == 4 * 22500 * 4, "Invalid aperture operator size")
    obs = []
    fractions = []
    for k, (band, inst, expected) in enumerate(zip(BANDS, INSTS, RAW_FITS_SHA256)):
        name = f"hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_{inst}_{band.lower()}.fits"
        p = data_dir / name
        check(p.is_file(), f"Missing raw HST cutout {name} in {data_dir}")
        check(_sha(p) == expected, f"Raw SHA-256 mismatch for {band}")
        (ph, _), (sh, science), (wh, weight) = _raw_hdus(p)
        check(ph["FILTER"] == band and ph["D001KERN"] == "square", "Unexpected filter or drizzle kernel")
        check(sh["EXTNAME"] == "SCI" and wh["EXTNAME"] == "WHT" and sh["BUNIT"] == "ELECTRONS/S", "Wrong science units")
        for h in (sh, wh):
            check(
                h["BITPIX"] == "-32"
                and h["NAXIS1"] == h["NAXIS2"] == "150"
                and _frac(h.get("BSCALE", 1)) == 1
                and _frac(h.get("BZERO", 0)) == 0,
                "Wrong image sampling",
            )
        check(all(math.isfinite(v) and v > 0 for v, in struct.iter_unpack(">f", weight)), "Unobserved pixel")
        x = struct.unpack(">22500f", science)
        w = struct.unpack_from("<22500I", packed, k * 22500 * 4)
        check(
            all(math.isfinite(v) for v in x) and max(w) <= WEIGHT and 218 * WEIGHT < sum(w) < 229 * WEIGHT,
            "Invalid science values or aperture area",
        )
        pairs = [v.as_integer_ratio() for v in x]
        denom = max(d for _, d in pairs)
        accum = sum(wi * num * (denom // d) for wi, (num, d) in zip(w, pairs))
        cal = _frac(sh["PHOTFLAM"]) * _frac(sh["PHOTPLAM"]) ** 2 * 10**29 / F(2997924580000000000)
        val = F(accum, denom * WEIGHT) * cal
        obs.append(round(val * UNIT))
        fractions.append([str(val.numerator), str(val.denominator)])
    return obs, fractions


def _resolve_artifacts_dir(data_dir: Path) -> Path:
    if all((data_dir / name).is_file() for name in PINNED_ARTIFACTS_SHA256):
        return data_dir
    check(
        all((DEFAULT_ARTIFACTS_DIR / name).is_file() for name in PINNED_ARTIFACTS_SHA256),
        f"Missing pinned Jackpot chromatic artifacts in {data_dir} or {DEFAULT_ARTIFACTS_DIR}",
    )
    return DEFAULT_ARTIFACTS_DIR


@lru_cache(maxsize=4)
def _build_context_cached(data_dir_str: str, art_dir_str: str) -> dict[str, Any]:
    data_dir = Path(data_dir_str)
    art_dir = Path(art_dir_str)
    p = _strict_json(art_dir / "photometry.json")
    f = _strict_json(art_dir / "forward.json")
    _check_aperture_operator(p, art_dir)
    obs, exact = _replay_pixels(data_dir, art_dir)
    for k in range(4):
        check(abs(F(obs[k], UNIT) - _frac(p["observed"][0][k])) < F(3, 10**6), "Aperture replay mismatch")
        check(p["meta"][BANDS[k]]["sha256"] == RAW_FITS_SHA256[k], "Wrong exposure in model fit")
    hs = list(p["host_cases"].values())
    ps = p["stress"]
    nom = ps["nominal"]
    cols = [v["ratios"] for v in [*hs, *ps.values()]]
    grad = [[_lower(min(c[i][0] for c in cols), RATIO), _upper(max(c[i][2] for c in cols), RATIO)] for i in range(4)]
    for idx in p["target_training"]["sample_rows"]:
        point = p["training_xy"][idx]
        marker = p["marker_xy"]
        check(math.dist(point, marker) * 0.04 > 0.85, "Target enters the counter-arc training set")
        vals = p["training_flux_uJy"][idx]
        for j, (red, blue) in enumerate(PAIRS):
            check(vals[blue] > 0, "Undefined training ratio")
            ratio = vals[red] / vals[blue]
            if ratio >= 0:
                check(grad[j][0] <= ratio * RATIO <= grad[j][1], "Colour interval omits training data")
    blank = [_upper(max(h["blank_max"][k] for h in hs)) for k in range(4)]
    host = [
        [max(0, _lower(min(h["target_host"][k] for h in hs)) - blank[k]), _upper(max(h["target_host"][k] for h in hs)) + blank[k]]
        for k in range(4)
    ]
    psf = []
    reg = []
    wings = []
    forward = []
    errors: dict[str, list[int]] = {}
    for k in range(4):
        def differences(is_reg: bool) -> list[F]:
            return [
                abs(_frac(z["net"][k]) - _frac(nom["net"][k]))
                for name, z in ps.items()
                if name.startswith("registration_") == is_reg
            ]

        psf.append(_upper(max(differences(False))))
        reg.append(_upper(max(differences(True))))
        rel = max(abs(_frac(z["EE034_if_true_PSF_differs"][k]) / _frac(nom["common_EE034"]) - 1) for z in ps.values())
        wings.append(_upper(rel * (abs(_frac(nom["net"][k])) + F(blank[k], UNIT))))
        intervals = []
        for name, model in f["families"].items():
            pred = model["predictions"][k]
            err = max(abs(_frac(pred[j]) - _frac(p["observed"][j][k])) for j in range(1, 9))
            errors.setdefault(name, []).append(_upper(err))
            intervals.append([_lower(_frac(pred[0]) - err), _upper(_frac(pred[0]) + err)])
        forward.append([max(0, min(x[0] for x in intervals)), max(x[1] for x in intervals)])
    transfer = [
        [_lower(min(e["native_to_matched"][j] for e in p["aperture_transfer"]), RATIO), _upper(max(e["native_to_matched"][j] for e in p["aperture_transfer"]), RATIO)]
        for j in (0, 1)
    ]
    truth = {}
    for idx in (0, 5):
        row = next(v for v in p["injections"] if v["position"] == 0 and v["template"] == idx and v["F814W_uJy"] == 0.65)
        truth["red" + str(idx)] = [round(_frac(v) * UNIT) for v in row["truth_matched"]]
    return dict(
        raw_sha256=list(RAW_FITS_SHA256),
        observed_pJy=obs,
        observed_exact_uJy=exact,
        components=["satellite_matched_4", "inner_arc_field_matched_4", "effective_foreground_4", "satellite_native_F814W_F160W"],
        host_pJy=host,
        off_ring_max_pJy=blank,
        PSF_operator_pJy=psf,
        PSF_wings_pJy=wings,
        registration_pJy=reg,
        rounding_pJy=3,
        arc_ratios_per_1000=grad,
        satellite_blue_max_per_1000=[160, 350],
        native_ratio_per_1000=transfer,
        forward_background_pJy=forward,
        control_max_pJy=errors,
        fixed_red_pJy=truth,
        aperture_radius_arcsec="0.34",
        operator_scale=WEIGHT,
        input_sha256=dict(PINNED_ARTIFACTS_SHA256),
    )


def _rebuild_model(ctx: dict[str, Any], group: str, idx: int, side: str, scale: int, scene: str) -> dict[str, Any]:
    check(group in GROUPS and idx in (2, 3, 12, 13) and side in ("upper", "lower", "feasible"), "Unknown flux claim")
    check(type(scale) is int and 1 <= scale <= 10**60, "Invalid objective multiplier")
    check(scene in ("", "dark", "red0", "red5") and bool(scene) == (side == "feasible"), "Invalid scene")
    n = 14
    A = []
    B = []
    g = []
    labels = []

    def row(pairs: list[tuple[int, int]]) -> list[int]:
        x = [0] * n
        for j, val in pairs:
            x[j] = val
        return x

    def bound(label: str, pairs: list[tuple[int, int]], limit: int) -> None:
        B.append(row(pairs))
        g.append(limit)
        labels.append(label)

    def box(label: str, j: int, low: int, high: int) -> None:
        bound(label + "/max", [(j, 1)], high)
        bound(label + "/min", [(j, -1)], -low)

    for k in range(4):
        A.append(row([(k, 1), (k + 4, 1), (k + 8, 1)]))
        if group != "forward":
            box("foreground/" + BANDS[k], k + 8, *ctx["host_pJy"][k])
        if group in ("forward", "coupled"):
            lo, hi = ctx["forward_background_pJy"][k]
            bound("lens background/max/" + BANDS[k], [(k + 4, 1), (k + 8, 1)], hi)
            bound("lens background/min/" + BANDS[k], [(k + 4, -1), (k + 8, -1)], -lo)
    if group in ("colour", "coupled"):
        for (i, j), (lo, hi) in zip(PAIRS, ctx["arc_ratios_per_1000"]):
            tag = "arc/" + BANDS[i] + "/" + BANDS[j]
            bound(tag + "/max", [(i + 4, RATIO), (j + 4, -hi)], 0)
            bound(tag + "/min", [(i + 4, -RATIO), (j + 4, lo)], 0)
    for k, lim in enumerate(ctx["satellite_blue_max_per_1000"]):
        bound("satellite blue/" + BANDS[k], [(k, RATIO), (2, -lim)], 0)
    for k, (lo, hi) in enumerate(ctx["native_ratio_per_1000"]):
        bound("profile/max/" + BANDS[k + 2], [(12 + k, RATIO), (k + 2, -hi)], 0)
        bound("profile/min/" + BANDS[k + 2], [(12 + k, -RATIO), (k + 2, lo)], 0)
    if scene:
        vals = [0] * 4 if scene == "dark" else ctx["fixed_red_pJy"][scene]
        for k, val in enumerate(vals):
            box("fixed/" + BANDS[k], k, val, val)
        val = 0 if scene == "dark" else 650000
        box("fixed/native_F814W", 12, val, val)
    v = [0] * n
    v[idx] = {"upper": -scale, "lower": scale, "feasible": 0}[side]
    band = BANDS[idx] if idx < 4 else BANDS[idx - 10]
    area = "matched" if idx < 4 else "native"
    name = f"{group}_{area}_{band}_{side}" if not scene else "coupled_scene_" + scene
    errors = [x + y + z + ctx["rounding_pJy"] for x, y, z in zip(ctx["PSF_operator_pJy"], ctx["PSF_wings_pJy"], ctx["registration_pJy"])]
    tostr = lambda vec: [str(x) for x in vec]
    return dict(
        kind="lifted-linear-v1",
        domain=name,
        physical=dict(
            group=group,
            index=idx,
            side=side,
            scale=str(scale),
            scene=scene,
            admission=ctx,
            constraint_labels=labels,
            unit="pJy",
        ),
        epsilon="0",
        error_set="box",
        nonnegative=[True] * n,
        primal_exact=True,
        v=tostr(v),
        A=list(map(tostr, A)),
        d=tostr(ctx["observed_pJy"]),
        radii=tostr(errors),
        B=list(map(tostr, B)),
        g=tostr(g),
    )


def admit_jackpot_chromatic_4band(model: dict[str, Any], data_dir: Path) -> None:
    """Physically admit a coupled 4-band HST chromatic lensing model for SDSS J0946+1006."""
    art_dir = _resolve_artifacts_dir(data_dir)
    # ALWAYS re-verify SHA-256 of ALL 4 raw FITS cutouts and ALL 4 pinned fit/calibration files.
    for band, inst, expected in zip(BANDS, INSTS, RAW_FITS_SHA256):
        name = f"hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_{inst}_{band.lower()}.fits"
        p = data_dir / name
        check(p.is_file(), f"Missing raw HST cutout {name} in {data_dir}")
        check(_sha(p) == expected, f"Raw FITS SHA-256 mismatch for {band}")
    for fname, expected in PINNED_ARTIFACTS_SHA256.items():
        p = art_dir / fname
        check(p.is_file(), f"Missing pinned Jackpot chromatic artifact {fname} in {art_dir}")
        check(_sha(p) == expected, f"Pinned artifact SHA-256 mismatch for {fname}")

    phys = model.get("physical")
    check(isinstance(phys, dict), "Jackpot chromatic model missing physical metadata")
    group = phys.get("group")
    idx = phys.get("index")
    side = phys.get("side")
    scale = parse_int(phys.get("scale"))
    scene = phys.get("scene")
    check(isinstance(group, str) and type(idx) is int and isinstance(side, str) and isinstance(scene, str), "Invalid physical claim fields")

    ctx = _build_context_cached(str(data_dir.resolve()), str(art_dir.resolve()))
    expected_model = _rebuild_model(ctx, group, idx, side, scale, scene)
    check(
        json.dumps(model, sort_keys=True, separators=(",", ":"))
        == json.dumps(expected_model, sort_keys=True, separators=(",", ":")),
        f"Jackpot chromatic 4-band physical replay mismatch for {model.get('domain')!r}",
    )
