"""Zero-dependency physical admitters for 4-band Hubble Jackpot photometry and JWST finite-field PSF cure.

1. `jackpot_hst_4band`: Independently rebuilds and admits all 44 four-band Hubble
   (F336W, F438W, F814W, F160W) satellite-flux certificates for SDSS J0946+1006 directly from
   raw drizzled HST FITS files + foreground template coefficients.
2. `jwst_finite_field`: Independently rebuilds and admits the 98 finite-support PSF-cure
   pre-PSF aperture flux bounds (`m25_dual`) and equal-colour witnesses (`m25_equal`) across
   all 7 high-SNR COWLS M25 JWST lenses (F150W and F277W), proving c_min > 0 on every
   exposed footprint (removing the signed-PSF positive-nullspace mode).
"""

from __future__ import annotations

import array
from fractions import Fraction as F
import functools
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import sys
from typing import Any
import zlib

from ..schema import check
from .rawfits import read as read_fits, sha as sha_file

LENSES = (
    "COSJ095920+015851",
    "COSJ095921+020638",
    "COSJ095953+023319",
    "COSJ100018+022138",
    "COSJ100025+015245",
    "COSJ100028+021928",
    "COSJ100119+014849",
)
BANDS = ("F150W", "F277W")
HST_CFG = {
    "F336W": ("wfc3_uvis", [72, 79], [58, 105]),
    "F438W": ("wfc3_uvis", [72, 79], [58, 105]),
    "F814W": ("acs_wfc", [67, 82], [53, 108]),
    "F160W": ("wfc3_ir", [68, 82], [54, 108]),
}
HOSTS = ("circular", "elliptical", "m34", "m134")
Q = 10**6
D_SCALE = 10**5
PQ = 10**8


def _vec(v) -> list[str]:
    return [str(x) for x in v]


def _medal(arr) -> int:
    s = sorted(arr)
    return s[(len(s) - 1) // 2]


def _contains(r, y: int, x: int) -> bool:
    return r[0] <= y < r[1] and r[2] <= x < r[3]


def _format_model(key, phys, v, rows, observed, radii, constraints, limits, pos, primal=False):
    m = {
        "kind": "lifted-linear-v1",
        "domain": key,
        "physical": phys,
        "epsilon": "0",
        "error_set": "box",
        "v": _vec(v),
        "A": [_vec(t) for t in rows],
        "d": _vec(observed),
        "radii": _vec(radii),
        "B": [_vec(t) for t in constraints],
        "g": _vec(limits),
        "nonnegative": pos,
    }
    if primal:
        m["primal_exact"] = True
    return m


def _circle(c):
    return [(y, x) for y in range(c[1] - 8, c[1] + 9) for x in range(c[0] - 8, c[0] + 9) if 4 * ((x - c[0]) ** 2 + (y - c[1]) ** 2) <= 289]


@functools.lru_cache(maxsize=8)
def _hst_band_state(band: str, data_dir_str: str, fg_path_str: str):
    inst, center, target = HST_CFG[band]
    data_dir = Path(data_dir_str)
    base = data_dir / "multiband" if (data_dir / "multiband").is_dir() else data_dir
    p = base / f"hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_{inst}_{band.lower()}.fits"
    check(p.is_file(), f"Missing Jackpot HST cutout {p}")
    hd = read_fits(p)
    ph = hd[0][0]
    sh, shape, raw = hd[1]
    wh, ws, wht = hd[2]
    check(shape == ws == (150, 150) and sh["EXTNAME"] == "SCI" and wh["EXTNAME"] == "WHT", "Invalid HST image planes")
    check(all(v == "square" for k, v in ph.items() if re.fullmatch(r"D[0-9]{3}KERN", k)) and ph["D001KERN"] == "square", "Signed drizzle kernel")
    check(ph["FILTER"] == band and sh["BUNIT"] == "ELECTRONS/S" and all(t > 0 for t in wht) and all(map(math.isfinite, raw)), "Invalid HST data")
    check(sh["CTYPE1"] == "RA---TAN" and sh["CTYPE2"] == "DEC--TAN" and F(sh["CRPIX1"]) == 99155 and F(sh["CRPIX2"]) == -10408, "Unexpected HST grid")
    check(abs(F(sh["CD1_1"]) * 3600 + F(1, 25)) < F(1, 10**12) and abs(F(sh["CD2_2"]) * 3600 - F(1, 25)) < F(1, 10**12), "Wrong HST sampling")

    fc = F(sh["PHOTFLAM"]) * F(sh["PHOTPLAM"]) ** 2 * 10**29 / F(2997924580000000000)
    rates = [round(i * Q) for i in raw]
    cx, cy = center
    ap = _circle(target)
    n = len(ap)
    data = sum(rates[y * 150 + x] for y, x in ap)
    edge = sorted(rates[y * 150 + x] for y in range(150) for x in range(150) if 65**2 <= (x - cx) ** 2 + (y - cy) ** 2 <= 75**2)
    shot = F(max(rates[y * 150 + x] for y, x in ap) * Q, 1) / F(ph["EXPTIME"])
    shotceil = math.isqrt(shot.numerator // shot.denominator)
    if shotceil**2 < shot:
        shotceil += 1
    sig = max((edge[(len(edge) - 1) * 84 // 100] - edge[(len(edge) - 1) * 16 // 100] + 1) // 2, shotceil)
    err = n * (6 * sig + 1)

    hold = []
    for rr in (15, 67):
        for k in range(8):
            q_pt = [round(cx + rr * math.cos(k * math.pi / 4)), round(cy + rr * math.sin(k * math.pi / 4))]
            if all(9 <= i <= 140 for i in q_pt):
                hold.append(_circle(q_pt))

    desc = json.loads(Path(fg_path_str).read_text())[band]
    check(desc["center_xy"] == center, "Unregistered HST host center")
    host_range = {}
    for name in HOSTS:
        atoms = desc["models"][name]["atoms"]
        for width, axis, pa, m_mode, phase, amp in atoms:
            check(math.isfinite(amp) and amp >= 0 and width in (0, 0.07, 0.16, 0.32, 0.60, 1.05, 1.8, 3.2), "Invalid foreground atom")
            check((axis, pa) in ((1.0, 0.0), (0.68, -30.0), (0.84, 35.0), (0.98, 0.0)), "Invalid foreground ellipse")
            check(m_mode in {"circular": (0,), "elliptical": (0,), "m34": (0, 3, 4), "m134": (0, 1, 3, 4)}[name], "Invalid harmonic")
            if name == "circular":
                check(axis == 1.0, "Noncircular atom")
            if m_mode:
                check(axis == 0.84 and phase in (0, 90, 180, 270), "Invalid harmonic phase")

        def prediction(y, x, _atoms=atoms):
            dx = (x - cx) / 25
            dy = (y - cy) / 25
            theta = math.atan2(dy, dx)
            z = 0.0
            for width, q_ax, pa, m_mode, phase, amp in _atoms:
                if width == 0:
                    z += amp
                    continue
                ang = math.radians(pa)
                u = dx * math.cos(ang) + dy * math.sin(ang)
                v = dy * math.cos(ang) - dx * math.sin(ang)
                g_val = math.exp(-0.5 * (u * u + (v / q_ax) ** 2) / width**2)
                if m_mode:
                    g_val *= 1 + 0.35 * math.cos(m_mode * theta - math.radians(phase))
                z += g_val * amp
            return round(Q * z)

        pred = sum(prediction(y, x) for y, x in ap)
        deviation = max(abs(sum(rates[y * 150 + x] - prediction(y, x) for y, x in region)) for region in hold)
        host_range[name] = (pred - deviation, pred + deviation)
    return sha_file(p), center, target, n, data, sig, err, fc, host_range


def admit_jackpot_hst_4band(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit a 4-band Hubble SDSS J0946+1006 satellite-flux model from raw drizzled FITS."""
    phys = model_dict.get("physical")
    check(isinstance(phys, dict) and phys.get("experiment") == "hst", "Expected HST Jackpot physical metadata")
    assert isinstance(phys, dict)
    band = phys.get("band")
    group = phys.get("foreground")
    side = phys.get("side")
    check(band in HST_CFG, f"Unknown HST band: {band!r}")
    check(group in ("free", "host_union", *HOSTS), f"Unknown foreground group: {group!r}")

    # Locate foreground.json in certificates/jackpot_and_psf_cure/ or data_dir
    fg_candidates = [
        data_dir / "foreground.json",
        Path(__file__).resolve().parents[2] / "certificates" / "jackpot_and_psf_cure" / "foreground.json",
    ]
    fg_path = next((c for c in fg_candidates if c.is_file()), None)
    check(fg_path is not None, "Missing foreground.json for Jackpot HST admission")
    assert fg_path is not None

    f_sha, center, target, n, data, sig, err, fc, host_range = _hst_band_state(band, str(data_dir.resolve()), str(fg_path.resolve()))
    floor = -n * sig
    ceiling = None
    if group == "host_union":
        floor = max(floor, min(t[0] for t in host_range.values()))
        ceiling = max(t[1] for t in host_range.values())
    elif group in HOSTS:
        low, ceiling = host_range[group]
        floor = max(floor, low)

    key = f"jackpot_{band}_{group}_{side}"
    exp_phys = {
        "experiment": "hst",
        "band": band,
        "foreground": group,
        "side": side,
        "sha256": f_sha,
        "center_xy": center,
        "target_xy": target,
        "radius_half_pixels": 17,
        "micro_per_rate": Q,
        "rate_to_uJy": _vec([fc.numerator, fc.denominator]),
    }
    v = [1, 0, 0] if side != "upper" else [-1, 0, 0]
    if side == "excess_lower":
        v = [1, 1, 0]
    b = [] if ceiling is None else [[0, 0, 1]]
    g = [] if ceiling is None else [ceiling - floor]
    if side == "red_feasible":
        test = round(F({"F336W": 182, "F438W": 267, "F814W": 676, "F160W": 1786}[band] * Q, 1000) / fc)
        b.extend([[1, 0, 0], [-1, 0, 0]])
        g.extend([test, -test])
    elif side == "dark_feasible":
        b.append([1, 0, 0])
        g.append(0)
    primal = side.endswith("_feasible")
    expected = _format_model(key, exp_phys, v, [[1, 1, 1]], [data - floor], [err - 2 * n if primal else err], b, g, [True] * 3, primal)
    check(model_dict == expected, f"Jackpot HST physical model mismatch for {key}")


def _prefix_table(values, n: int):
    table = [[0] * (n + 1)]
    for y in range(n):
        last = table[-1]
        acc = 0
        row = [0]
        for x in range(n):
            acc += values[y * n + x]
            row.append(acc + last[x + 1])
        table.append(row)
    return table


def _aperture_plan(m25_dir: Path, lens: str, band: str, foot, n: int):
    p = m25_dir / lens
    data = json.loads((p / "positions.json").read_text(), parse_float=F)
    pts = data if isinstance(data, list) else data["arguments"]["values"]["array"]
    pairs = list(itertools.combinations(pts, 2))
    selected = max(pairs, key=lambda k: sum((u - v) ** 2 for u, v in zip(*k)))
    scale = F(3 if band == "F150W" else 6, 100)
    cell = F(15, 1000)
    m = n // 2
    rad = min(12, max(abs(u - v) for u, v in zip(*selected)) // (3 * cell))
    result = (p / band / "result/sie_model.results").read_text().rsplit("instances", 1)[-1]
    delta = []
    for i in (0, 1):
        match = re.search(r"grid_offset_" + str(i) + r"\s+(\S+)", result)
        delta.append(F(match[1]) if match else F(0))
    rect = [tuple(foot)]
    aps = []
    for pp in selected:
        center = [round(v / cell) for v in pp]
        intervals = {"whole": [], "touch": []}
        for k, s in zip(center, delta):
            left = (k - rad) * cell
            right = (k + rad) * cell
            for typ in intervals:
                indices = []
                for j in range(n):
                    low = (j - m - F(1, 2)) * scale - max(s, 0)
                    high = (j - m + F(1, 2)) * scale - min(s, 0)
                    if (left <= low and high <= right) if typ == "whole" else (high > left and low < right):
                        indices.append(j)
                intervals[typ].extend([min(indices), max(indices) + 1])
        aps.append(intervals)
        y, x = [round((v * cell + s / 2) / scale) for v, s in zip(center, delta)]
        for a, b in ((y, x), (-y, -x)):
            for h in (65, 105, 145, 190, 240, 310):
                w = round(F(h, 1000) / scale)
                rect.append((m + a - w, m + a + w + 1, m + b - w, m + b + w + 1))
    rect += [(m - h, m + h + 1, m - h, m + h + 1) for h in (2, 5, 9, 15)]
    return list(dict.fromkeys(rect)), aps


class _FiniteFieldCtx:
    def __init__(self, m25_dir: Path, lens: str, band: str):
        self.lens = lens
        self.band = band
        folder = m25_dir / lens / band
        names = ("data.fits", "noise_map.fits", "mask_extra_galaxies.fits", "psf_71x71.fits", "psf.fits", "result/sie_model.results")
        self.hashes = {f: sha_file(folder / f) for f in names}
        self.hashes["positions.json"] = sha_file(folder.parent / "positions.json")
        inputs = [read_fits(folder / name)[0] for name in names[:4]]
        n = inputs[0][1][0]
        self.n = n
        check(all(z[1] == (n, n) for z in inputs[:3]), "Discovery image shape mismatch")
        factor = 3 if band == "F150W" else 6
        check(F(read_fits(folder / "psf.fits")[0][0]["PIXSCALE"]) == F(factor, 100), "Invalid native sampling")
        raw, noise, mask, kernel = [t[2] for t in inputs]
        coverage = [math.isfinite(v) and math.isfinite(e) and v != -99 and e > 0 for v, e in zip(raw, noise)]
        ys, xs = zip(*(divmod(i, n) for i, flag in enumerate(coverage) if flag))
        self.foot = (min(ys), max(ys) + 1, min(xs), max(xs) + 1)
        fy, hy, fx, hx = self.foot
        check((hy - fy) * (hx - fx) == sum(coverage), "Coverage has holes")
        self.rect, self.ap = _aperture_plan(m25_dir, lens, band, self.foot, n)
        self.mask = mask
        data = [round(v * Q) for v in raw]
        mid = n // 2
        outer = [flag and m == 0 and 400**2 <= ((i // n - mid) ** 2 + (i % n - mid) ** 2) * factor**2 <= 570**2 for i, (flag, m) in enumerate(zip(coverage, mask))]
        stamps = []
        for y in range(2, n - 2, 5):
            for x in range(2, n - 2, 5):
                pix = [j * n + k for j in range(y - 2, y + 3) for k in range(x - 2, x + 3)]
                if all(outer[i] for i in pix):
                    stamps.append(sum(data[i] for i in pix) // 25)
        check(len(stamps) >= 150, "Insufficient sky sample")
        self.sky = _medal(stamps)
        self.rho = math.ceil(F(44478, 10000) * _medal(abs(t - self.sky) for t in stamps)) + 2
        edge = [d for d, o in zip(data, outer) if o]
        med = _medal(edge)
        sig = math.ceil(F(14826, 10000) * _medal(abs(x - med) for x in edge)) + 2
        ns = [max(sig, math.floor(v * Q) + 2) for v in noise]
        self.sigmas = ns
        self.counts = data
        self.coverage = coverage
        self.rows = []
        for y0, y1, x0, x1 in self.rect:
            check(fy <= y0 < y1 <= hy and fx <= x0 < x1 <= hx, "Rectangle outside exposure")
            count = (y1 - y0) * (x1 - x0)
            val = sum(sum(data[y * n + x0 : y * n + x1]) for y in range(y0, y1))
            var = sum(sum(t * t for t in ns[y * n + x0 : y * n + x1]) for y in range(y0, y1))
            rad = (27 * (math.isqrt(var) + 1) + 1) // 2 + count
            self.rows.append((count, val - self.sky * count, rad))
        side = math.isqrt(len(kernel))
        check(side * side == len(kernel) and side % 2 == 1, "Invalid native kernel")
        self.side = side
        ratios = [float(t).as_integer_ratio() for t in kernel]
        den = max(d for _, d in ratios)
        taps = [v * (den // d) for v, d in ratios]
        self.taps = taps
        positive = [max(v, 0) for v in taps]
        pt = sum(positive)
        total = sum(taps)
        check(pt > total > 0, "Expected normalized signed PSF")
        coarse = [v * PQ // pt for v in positive]
        self.mass = sum(coarse)
        self.tv = math.ceil(F((pt - total) * self.mass, total)) + PQ - self.mass + 2
        self.prefix = _prefix_table(coarse, side)
        self.primal_k = {k: (_prefix_table(s, side), sum(s)) for k, s in (("signed", taps), ("optical", positive))}
        self.host_radius = 10 if band == "F150W" else 5
        core = [raw[y * n + x] for y in range(mid - 1, mid + 2) for x in range(mid - 1, mid + 2)]
        self.host_peak = max(1, (round(_medal(core) * Q) - self.sky) // 8)
        glob = self.projection([1] + [0] * (len(self.rect) - 1), lower=True)
        self.floor = min(glob[y * n + x] for y in range(fy, hy) for x in range(fx, hx))
        check(self.floor > 0, "Field allows a positive invisible mode")

    def indices(self, a: int, b: int, k: int) -> tuple[int, int]:
        n = self.side
        h = n // 2
        return min(n, max(0, a - k + h)), min(n, max(0, b - k + h))

    def projection(self, weights, lower=False):
        n = self.n
        side = self.side
        h = side // 2
        out = [0] * (n * n)
        fy, hy, fx, hx = self.foot
        P = self.prefix
        for amp, (y0, y1, x0, x1) in zip(weights, self.rect):
            if not amp:
                continue
            start = max(fx, x0 - h)
            end = min(hx, x1 + h)
            xc = [self.indices(x0, x1, x) for x in range(start, end)]
            adjustment = (-1 if lower else 1) * abs(amp) * self.tv
            for y in range(max(fy, y0 - h), min(hy, y1 + h)):
                i, j = self.indices(y0, y1, y)
                up, down = P[i], P[j]
                idx = y * n + start
                for l, r in xc:
                    value = down[r] - down[l] - up[r] + up[l]
                    out[idx] += amp * value + (adjustment if 0 < (j - i) * (r - l) < side**2 else 0)
                    idx += 1
        return out


@functools.lru_cache(maxsize=16)
def _get_field_ctx(m25_str: str, lens: str, band: str) -> _FiniteFieldCtx:
    return _FiniteFieldCtx(Path(m25_str), lens, band)


def admit_jwst_finite_field(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit a finite-support JWST COWLS M25 PSF-cure dual flux bound or equal-colour witness."""
    m25_dir = data_dir / "M25" if (data_dir / "M25").is_dir() else data_dir
    phys = model_dict.get("physical")
    check(isinstance(phys, dict), "Missing physical metadata")
    assert isinstance(phys, dict)
    exp = phys.get("experiment")
    lens = phys.get("lens")
    band = phys.get("band")
    check(lens in LENSES and band in BANDS, f"Unexpected M25 lens/band: {lens}/{band}")
    ctx = _get_field_ctx(str(m25_dir.resolve()), lens, band)

    if exp == "m25_dual":
        side = phys["side"]
        weights = phys["weights"]
        check(len(weights) == len(ctx.rect) and all(type(x) is int and abs(x) < 10**8 for x in weights), "Bad detector weights")
        key = f"{lens}_{band}_{side}"
        exp_phys = {
            "experiment": "m25_dual",
            "lens": lens,
            "band": band,
            "side": side,
            "raw_sha256": ctx.hashes,
            "native_flux_scale": Q * D_SCALE,
            "weights": weights,
        }
        sign = 1 if side.endswith("lower") else -1
        if any(weights):
            g_proj = ctx.projection(weights)
            fy, hy, fx, hx = ctx.foot
            n = ctx.n
            mid = n // 2
            ap = ctx.ap[0] if side[0] == "A" else ctx.ap[1]
            for y in range(fy, hy):
                for x in range(fx, hx):
                    k = y * n + x
                    if side == "field_upper":
                        t = -1
                    elif sign == 1:
                        t = int(_contains(ap["whole"], y, x) and ctx.mask[k] == 0)
                    else:
                        t = -int(_contains(ap["touch"], y, x))
                    check(g_proj[k] <= D_SCALE * ctx.mass * t, "Source adjoint exceeds target " + key)
                    ry = 2 * mid - y
                    rx = 2 * mid - x
                    if side != "field_upper" and _contains(ctx.foot, ry, rx):
                        check(g_proj[k] + g_proj[ry * n + rx] <= 0, "Foreground adjoint is positive " + key)
        else:
            check(sign > 0, "An upper bound needs detector weights")
        data = sum(w * s[1] for w, s in zip(weights, ctx.rows))
        error = sum(abs(w) * s[2] for w, s in zip(weights, ctx.rows)) + ctx.rho * abs(sum(w * s[0] for w, s in zip(weights, ctx.rows)))
        expected = _format_model(key, exp_phys, [sign, 0], [[sign, -1]], [data], [error], [], [], [True, True])
        check(model_dict == expected, "JWST finite-field dual mismatch " + key)
        return

    check(exp == "m25_equal", f"Unsupported finite-field experiment: {exp!r}")
    kind = phys["psf"]
    coords = phys["point_yx"]
    ratio = phys["ratio"]
    p_r, q_r = ratio
    check(type(p_r) is int and type(q_r) is int and min(p_r, q_r) > 0, "Invalid equal-colour ratio")
    check(len(set(map(tuple, coords))) == len(coords), "Duplicate source pixel")
    n = ctx.n
    mid = n // 2
    categories = []
    for y, x in coords:
        check(_contains(ctx.foot, y, x) and ctx.mask[y * n + x] == 0, "Invalid source support")
        g_cat = 0
        for i, ap in enumerate(ctx.ap, 1):
            if _contains(ap["whole"], y, x):
                g_cat = i
            elif _contains(ap["touch"], y, x):
                raise ValueError("Feasible point straddles an aperture")
        categories.append(g_cat)
    pf, norm = ctx.primal_k[kind]
    R = ctx.host_radius
    host = []
    for y in range(-R + 1, R):
        for x in range(-R + 1, R):
            u = R**2 - y * y - x * x
            if u > 0:
                host.append((mid + y, mid + x, (ctx.host_peak * u * u + R**4 // 2) // R**4))
    A = []
    obs = []
    rad = []
    for rect, (count, d_val, r_val) in zip(ctx.rect, ctx.rows):
        def entry(y, x, _rect=rect):
            i, j = ctx.indices(*_rect[:2], y)
            l, k = ctx.indices(*_rect[2:], x)
            return pf[j][k] + pf[i][l] - pf[j][l] - pf[i][k]

        A.append([entry(y, x) for y, x in coords] + [norm * count])
        obs.append(norm * d_val - sum(v * entry(y, x) for y, x, v in host))
        rad.append(norm * (r_val - 2 * count))
    plus = [0] * len(coords) + [1]
    rat_row = [{0: 0, 1: q_r, 2: -p_r}[i] for i in categories] + [0]
    B = [plus, [-v for v in plus], rat_row, [-v for v in rat_row], [-int(g_c == 2) for g_c in categories] + [0]]
    G = [ctx.rho, ctx.rho, 0, 0, -Q // 10]
    key = f"{lens}_{band}_equal_{kind}"
    exp_phys = {
        "experiment": "m25_equal",
        "lens": lens,
        "band": band,
        "psf": kind,
        "raw_sha256": ctx.hashes,
        "point_yx": coords,
        "ratio": ratio,
        "host_peak_micro": ctx.host_peak,
        "host_radius_pix": R,
        "native_flux_scale": Q,
    }
    expected = _format_model(key, exp_phys, [0] * len(plus), A, obs, rad, B, G, [True] * len(coords) + [False], True)
    check(model_dict == expected, "JWST finite-field equal-colour mismatch " + key)


def _convolve_rows(scene, taps, n: int, side: int):
    """Exact integer 2D convolution via row-polynomial packing (zero floating-point FFT)."""
    width = max(1, ((max(scene) * sum(abs(v) for v in taps)).bit_length() + 7) // 8)

    def pack(vals):
        return int.from_bytes(b"".join(int(v).to_bytes(width, "little") for v in vals), "little")

    rows = [pack(scene[y * n : (y + 1) * n]) for y in range(n)]
    kp = [pack(max(0, v) for v in taps[y * side : (y + 1) * side]) for y in range(side)]
    km = [pack(max(0, -v) for v in taps[y * side : (y + 1) * side]) for y in range(side)]
    size = (n + side - 1) * width
    h = side // 2
    for y in range(n):
        pos = neg = 0
        for i in range(max(0, y + h - n + 1), min(side, y + h + 1)):
            val = rows[y + h - i]
            pos += val * kp[i]
            neg += val * km[i]
        a = pos.to_bytes(size, "little")
        b = neg.to_bytes(size, "little")
        yield [int.from_bytes(a[k : k + width], "little") - int.from_bytes(b[k : k + width], "little") for k in range(h * width, (h + n) * width, width)]


def admit_jwst_dense_pixels(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit a full-pixel JWST M25 equal-colour witness via exact integer 2D convolution."""
    m25_dir = data_dir / "M25" if (data_dir / "M25").is_dir() else data_dir
    phys = model_dict.get("physical")
    check(isinstance(phys, dict) and phys.get("experiment") == "m25_pixels", "Expected m25_pixels physical metadata")
    assert isinstance(phys, dict)
    lens = phys["lens"]
    band = phys["band"]
    kind = phys["psf"]
    check(lens in LENSES and band in BANDS and kind in ("signed", "optical"), "Unexpected dense pixel target")
    ctx = _get_field_ctx(str(m25_dir.resolve()), lens, band)

    scene_candidates = [
        Path(__file__).resolve().parents[2] / "certificates" / "jackpot_and_psf_cure" / "dense_scenes" / f"{lens}_{band}.u32le.zlib",
        data_dir / "dense_scenes" / f"{lens}_{band}.u32le.zlib",
    ]
    scene_path = next((c for c in scene_candidates if c.is_file()), None)
    check(scene_path is not None, f"Missing dense scene archive for {lens}_{band}")
    assert scene_path is not None
    encoded = scene_path.read_bytes()
    source = array.array("I")
    source.frombytes(zlib.decompress(encoded))
    if sys.byteorder != "little":
        source.byteswap()
    n = ctx.n
    m = n // 2
    check(source.itemsize == 4 and len(source) == n * n, "Incomplete dense sky")
    check(all(source[i] == 0 for i, flag in enumerate(ctx.coverage) if not flag), "Exterior flux in dense witness")

    sky = phys["sky_micro"]
    check(type(sky) is int and abs(sky - ctx.sky) <= ctx.rho, "Sky outside allowed interval")

    coords = json.loads((m25_dir / lens / "positions.json").read_text(), parse_float=F)
    if isinstance(coords, dict):
        coords = coords["arguments"]["values"]["array"]
    a_pt, b_pt = max(itertools.combinations(coords, 2), key=lambda k: sum((u - v) ** 2 for u, v in zip(*k)))
    cell = F(15, 1000)
    half = min(12, max(abs(u - v) for u, v in zip(a_pt, b_pt)) // (3 * cell))
    step = 2 if band == "F150W" else 4
    flux = []
    for loc in (a_pt, b_pt):
        centers = [round(v / cell) for v in loc]

        def overlap(index, k_val):
            lo = (2 * (index - m) - 1) * step
            return max(0, min(2 * (k_val + half), lo + 2 * step) - max(2 * (k_val - half), lo))

        ty = [(i, overlap(i, centers[0])) for i in range(n) if overlap(i, centers[0])]
        tx = [(i, overlap(i, centers[1])) for i in range(n) if overlap(i, centers[1])]
        check(all(ctx.mask[yy * n + xx] == 0 for yy, _ in ty for xx, _ in tx), "Extra object within dense aperture")
        flux.append(sum(ay * ax * source[yy * n + xx] for yy, ay in ty for xx, ax in tx))

    p_r, q_r = phys["ratio"]
    check(all(type(x) is int and x > 0 for x in (p_r, q_r)), "Invalid dense colour ratio")
    defect = q_r * flux[0] - p_r * flux[1]
    check(defect == 0 and min(flux) > 0, "Dense colour equality failed")

    scene = list(source)
    R = ctx.host_radius
    for yy in range(-R + 1, R):
        for xx in range(-R + 1, R):
            u = R**2 - yy**2 - xx**2
            if u > 0:
                scene[(m + yy) * n + m + xx] += (ctx.host_peak * u * u + R**4 // 2) // R**4

    taps = ctx.taps if kind == "signed" else [max(0, v) for v in ctx.taps]
    norm = sum(taps)
    best_num = -1
    best_den = 1
    bank = [0] * len(ctx.rows)
    pix = (0, 0)
    vals = [0, 0, 0]
    for y, computed in enumerate(_convolve_rows(scene, taps, n, ctx.side)):
        prefix = [0]
        acc = 0
        for x, value in enumerate(computed):
            v_pix = value + sky * norm
            acc += v_pix
            prefix.append(acc)
            idx = y * n + x
            if not ctx.coverage[idx] or ctx.mask[idx] != 0:
                continue
            d_pix = ctx.counts[idx] * norm
            e_pix = (6 * ctx.sigmas[idx] - 1) * norm
            dist = abs(v_pix - d_pix)
            check(dist <= e_pix, "Native pixel residual exceeds allowance")
            if dist * best_den > best_num * e_pix:
                best_num, best_den = dist, e_pix
                pix = (y, x)
                vals = [v_pix, d_pix, e_pix]
        for j, (y0, y1, x0, x1) in enumerate(ctx.rect):
            if y0 <= y < y1:
                bank[j] += prefix[x1] - prefix[x0]

    ratios = []
    allvals = []
    for observed, (count, data_val, rad_val) in zip(bank, ctx.rows):
        d_rec = (data_val + count * ctx.sky) * norm
        r_rec = (rad_val - 2 * count) * norm
        check(abs(observed - d_rec) <= r_rec, "Dense witness misses detector rectangle")
        ratios.append(F(abs(observed - d_rec), r_rec))
        allvals.append([observed, d_rec, r_rec])

    j_max = max(range(len(bank)), key=ratios.__getitem__)
    ret = [vals, allvals[j_max]]
    key = f"{lens}_{band}_pixels_{kind}"
    exp_phys = {
        "experiment": "m25_pixels",
        "lens": lens,
        "band": band,
        "psf": kind,
        "raw_sha256": ctx.hashes,
        "scene_sha256": hashlib.sha256(encoded).hexdigest(),
        "sky_micro": sky,
        "ratio": [p_r, q_r],
        "retained_pixel_yx": list(pix),
        "retained_rectangle": j_max,
    }
    expected = _format_model(
        key,
        exp_phys,
        [0],
        [[row[0]] for row in ret],
        [row[1] for row in ret],
        [row[2] for row in ret],
        [[1], [-1], [defect], [-defect], [-flux[1]]],
        [1, -1, 0, 0, -1],
        [True],
        True,
    )
    check(model_dict == expected, "Dense pixel witness model mismatch " + key)
