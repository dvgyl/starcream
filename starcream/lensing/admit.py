"""Zero-dependency physical admitters for JWST COWLS strong-lensing and PSF-nullspace proofs.

Rebuilds exact integer models directly from raw hashed JWST FITS files (standard library only):
1. `jwst_cosj100018_f277w`: Continuous affine (b, gamma_1) box exclusions, explicit feasible
   nonnegative source witnesses, and image-plane MSD-invariant peak surface brightness P* on
   COSJ100018+022138 (F277W).
2. `jwst_psf_nullspace`: Exact sign-bracket proofs that every signed COWLS M25 PSF (F150W and
   F277W across all 7 SNR>=10 lenses) admits a strictly positive exponential sky image with zero
   detector response.
"""

from __future__ import annotations

import array
from fractions import Fraction as F
import functools
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys
from typing import Any

from ..schema import check, parse_int

UNIT = 10**9
WS = 10**10
H = 1 << 35
NATIVE = 1 << 38
SIG = [0.02 * (6 / 0.02) ** (j / 12) for j in range(13)]

TRUSTED_COSJ100018 = {
    "info.json": "7ce741e39ed4a2ca50307ad2d20acc212b98582e27526f404d523c5ddb152934",
    "positions.json": "bf7b3c6b3faf0896dc1eb7da57df3e6c22e21359c77ed99e32e315ee7b8c4bb2",
    "F115W/result/sie_model.results": "a1096e5f07058f3fe0f34af6ef1d92ba8c518c79f144d36ecf4cf9cd51f755f4",
    "F277W/result/sie_model.results": "b98fad83274230c7a260df71a948a22a0955835614d1b1f9bcaeb63167684ff9",
    "F277W/data.fits": "9633efb1b40df349972b8a6b1036a2b9630a732d726aff272eb809685505ea6c",
    "F277W/noise_map.fits": "183a6efe134b63b0999957f2d57cfb617faef1fc7f3bf37b61aed3f4231d333b",
    "F277W/mask_extra_galaxies.fits": "7e20b820561b5af57818dcd2c67f2f2c12ae91c2e74df6b24c2d8510152e467e",
    "F277W/psf_71x71.fits": "8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59",
    "F277W/psf.fits": "bae18482fbf3eae99cdc5eac84da41a4d556cf644c42b5b170d07b9843c0a721",
    "F277W/result/lens_light.fits": "0a764edddb5bdb89b693aa4579d775e03a025d0dda238ccd0b5b462439557d49",
}

BANK_SHA256 = "6ef265ecb43372cecdccb6cd5ee3aa88fad86c4b194302ea4be4a53986530c59"

PSF_HASHES = {
    "COSJ095920+015851": {
        "F150W": "fa4a5a3294309732a1c28ba6c7ee4e5c6b2acbc48eda0629a5b0f3a1e602976d",
        "F277W": "811748d3f5db420e80b5659d688f1f352b1e44fcf168f39df165c0439adb2ba3",
    },
    "COSJ095921+020638": {
        "F150W": "48258ed48262cd0b1db9c9e94264d22c2057b62d188ee6cf8b86ef98ab0a8a5c",
        "F277W": "2c9df512efe832f04bb406759407c9809fe3e1a7db8aa064cf1ea2c3966c7e6d",
    },
    "COSJ095953+023319": {
        "F150W": "0db09f7ac8f416999926485cd3b1050a8079c67036119507a9f5c8c125ed31cf",
        "F277W": "d1e848d11f08bea447125130cc852564a2ba6db8e2f726568aac8e88dbc5f49c",
    },
    "COSJ100018+022138": {
        "F150W": "498a4f67b4a287ecfc8b2c08443898b95f4ef0a4d154cd1c95ab54f46dc9f272",
        "F277W": "8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59",
    },
    "COSJ100025+015245": {
        "F150W": "34eed514cf922a19beb918e68744948c197c5b0cec2f8ed648481a5320bb2391",
        "F277W": "1bc3b2b4e64d4506a3c9a2a5ffa689a33bff582bff2d8e5b76be84dbd83289c1",
    },
    "COSJ100028+021928": {
        "F150W": "20c7108a7529ec21ddd53960fddd27bb7757cfe4b5f203dfe67d9566b63276f1",
        "F277W": "f0b62e854e6b60fdcf99c995fe2fdd5e469a4f04148988eb66f73986f1ba4bf8",
    },
    "COSJ100119+014849": {
        "F150W": "fd8b95323fc5b1da7e0e1f5e76fe9bb05032eea8c4c8503e58775393a523f0df",
        "F277W": "75858649f4002b3f28c6d2e5600d39a1749383aace95c2b58549e69be20b41c5",
    },
}


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _fits_2d_f64(p: Path) -> list[array.array]:
    data = p.read_bytes()
    h: dict[str, str] = {}
    off = 0
    for off in range(0, len(data), 80):
        card = data[off : off + 80].decode("ascii")
        key = card[:8].strip()
        if key == "END":
            break
        if card[8:10] == "= ":
            h[key] = card[10:].split("/")[0].strip()
    pos = ((off + 80 + 2879) // 2880) * 2880
    nr, nc = int(h["NAXIS2"]), int(h["NAXIS1"])
    check(
        h.get("BITPIX") == "-64" and h.get("NAXIS") == "2" and "BSCALE" not in h and "BZERO" not in h,
        f"Unsupported FITS representation in {p.name}",
    )
    a = array.array("d")
    a.frombytes(data[pos : pos + 8 * nr * nc])
    if sys.byteorder == "little":
        a.byteswap()
    return [a[i * nc : (i + 1) * nc] for i in range(nr)]


def _ceildiv(n: int, d: int) -> int:
    return -((-n) // d)


def _sqrt_ceil(x: F) -> int:
    y = math.isqrt(x.numerator // x.denominator)
    return y + int(y * y < x)


def _ratio_bounds(value: F, scale: int) -> tuple[int, int]:
    x = F(value) * scale
    return math.floor(x), math.ceil(x)


def _dot(x: list[int], y: list[int]) -> int:
    check(len(x) == len(y), "Unequal vector lengths")
    return sum(a * b for a, b in zip(x, y))


def _stamp_stats(d: list[array.array], valid: list[list[bool]]) -> tuple[F, F]:
    n = len(d)
    mid = n // 2

    def outer(i: int, j: int) -> bool:
        return valid[i][j] and ((i - mid) ** 2 + (j - mid) ** 2) * 0.06**2 > 3.5**2

    sky = [d[i][j] for i in range(n) for j in range(n) if outer(i, j)]
    med = statistics.median(sky)
    mad = 1.4826 * statistics.median([abs(v - med) for v in sky])
    stamps: list[list[F]] = []
    for i in range(4, n - 4, 6):
        for j in range(4, n - 4, 6):
            if not all(outer(i + y, j + x) for y in range(-3, 4) for x in range(-3, 4)):
                continue
            ring = [d[i + y][j + x] for y in range(-3, 4) for x in range(-3, 4) if max(abs(y), abs(x)) == 3]
            if abs(sum(ring) / 24 - med) <= 2 * mad:
                stamps.append([F(d[i + y][j + x]) for y in range(-2, 3) for x in range(-2, 3)])
    check(len(stamps) >= 200, "Insufficient blank sky stamps")
    return max(statistics.variance(col) for col in zip(*stamps)), statistics.variance([r[11] - r[13] for r in stamps])


def _cosj_params(target: Path) -> list[float]:
    a = (target / "F115W/result/sie_model.results").read_text().split("Maximum Log Likelihood Model:")[1].split("Summary")[0]
    b = (target / "F277W/result/sie_model.results").read_text().split("instances")[-1]

    def num(t: str, k: str) -> float:
        m = re.search(r"^\s*" + k + r"\s+([-\d.]+)", t, re.M)
        check(m is not None, f"Missing parameter {k}")
        assert m is not None
        return float(m[1])

    return [num(a, k) for k in ("centre_0", "centre_1", "ell_comps_0", "ell_comps_1")] + [
        num(b, k) for k in ("einstein_radius", "gamma_1", "gamma_2", "grid_offset_0", "grid_offset_1")
    ]


class _Cosj100018Context:
    def __init__(self, target: Path):
        self.target = target
        for name, expected in TRUSTED_COSJ100018.items():
            check(_sha(target / name) == expected, f"Raw FITS digest mismatch: {name}")
        raw = target / "F277W"
        d, n, mask, k = [_fits_2d_f64(raw / (s + ".fits")) for s in ("data", "noise_map", "mask_extra_galaxies", "psf_71x71")]
        good = [
            [m == 0 and math.isfinite(v) and v != -99 and math.isfinite(e) and e > 0 for m, v, e in zip(mr, dr, nr)]
            for mr, dr, nr in zip(mask, d, n)
        ]
        mid = len(d) // 2
        self.off = [(i, j) for i in range(-14, 15, 2) for j in range(-14, 15, 2) if 9 <= i * i + j * j <= 196 and good[mid + i][mid + j]]
        self.pairs = [
            (self.off.index((i, j)), self.off.index((i, j + 2)))
            for i, j in [(-6, -2), (-6, 0), (-2, -6), (0, -6), (2, 4), (0, 6), (6, -2), (6, 0)]
        ]
        self.data = [F(d[mid + i][mid + j]) for i, j in self.off]
        noise = [F(n[mid + i][mid + j]) for i, j in self.off]
        vp, vb = _stamp_stats(d, good)
        var = [vp + e * e for e in noise] + [vb + noise[i] ** 2 + noise[j] ** 2 for i, j in self.pairs]
        q = [F("4.35")] * len(noise) + [F("3.30")] * len(self.pairs)
        self.radii = [_sqrt_ceil(v * (qi * UNIT) ** 2) for qi, v in zip(q, var)]
        self.sys = [
            F(".08") + max(abs(F(d[mid + i + u][mid + j + v]) - di) for u, v in ((0, 1), (1, 0), (-1, 0), (0, -1))) / 10
            for (i, j), di in zip(self.off, self.data)
        ]
        self.data += [self.data[i] - self.data[j] for i, j in self.pairs]
        den = max(v.as_integer_ratio()[1] for row in k for v in row)
        self.psf = [[int(F(z) * den) for z in row] for row in k]
        self.kt = sum(map(sum, self.psf))
        self.abskt = sum(abs(v) for row in self.psf for v in row)
        check(len(k) == 71 and self.kt > 0 and sum(v < 0 for row in k for v in row) == 349, "Wrong full signed PSF")
        self.rad = 14 + len(k) // 2
        nr = 2 * self.rad + 1
        self.conv = [
            [((self.rad + i + 35 - y) * nr + self.rad + j + 35 - x, v) for y, row in enumerate(self.psf) for x, v in enumerate(row) if v]
            for i, j in self.off
        ]
        self.params = _cosj_params(target)
        self.c = self._coefficients()

    def _coefficients(self):
        cy, cx, e0, e1, _, _, g2, oy, ox = self.params
        el = math.hypot(e0, e1)
        q = (1 - el) / (1 + el)
        pa = math.atan2(e0, e1) / 2
        co, si = math.cos(pa), math.sin(pa)
        f = math.sqrt(1 - q * q)
        norm = 2 * q / ((1 + q) * f)
        rows = []
        for i in range(-self.rad, self.rad + 1):
            for j in range(-self.rad, self.rad + 1):
                rays = []
                for iy in (-0.25, 0.25):
                    for ix in (-0.25, 0.25):
                        y = (i + iy) * 0.06 - oy
                        x = (j + ix) * 0.06 - ox
                        dy, dx = y - cy, x - cx
                        u = co * dx + si * dy
                        v = co * dy - si * dx
                        psi = math.sqrt(q * q * u * u + v * v + 1e-8)
                        ax = norm * math.atan(f * u / psi)
                        ay = norm * math.atanh(f * v / psi)
                        axes = []
                        for c_val, a_val, t_val in [(y - g2 * dx, co * ay + si * ax, -dy), (x - g2 * dy, co * ax - si * ay, dx)]:
                            axes.append(
                                (
                                    _ratio_bounds((F(c_val) + F(3, 5)) * F(115, 6), H),
                                    _ratio_bounds(-F(a_val) * F(115, 6), H),
                                    _ratio_bounds(-F(t_val) * F(115, 6), H),
                                )
                            )
                        rays.append(axes)
                rows.append(rays)
        return rows

    @functools.cached_property
    def lights(self):
        out = []
        co, si = math.cos(-1.46573), math.sin(-1.46573)
        for i in range(-self.rad, self.rad + 1):
            for j in range(-self.rad, self.rad + 1):
                acc = [0] * 13
                for iy in range(-2, 3):
                    for ix in range(-2, 3):
                        y = (i + iy / 5) * 0.06 + 0.00760
                        x = (j + ix / 5) * 0.06 + 0.01460
                        r2 = (co * x + si * y) ** 2 + ((co * y - si * x) / 0.46839) ** 2
                        for k_idx, s_val in enumerate(SIG):
                            acc[k_idx] += math.floor(math.exp(-0.5 * r2 / (s_val * s_val)) * NATIVE)
                out.append([(z // 25, _ceildiv(z + 25, 25)) for z in acc])
        return out

    def effective(self, w: list[int]) -> tuple[list[int], list[int]]:
        n = len(self.off)
        check(len(w) == n + len(self.pairs) and sum(w[:n]) == 0, "Invalid free sky projection")
        eff = w[:n].copy()
        for val, (i, j) in zip(w[n:], self.pairs):
            eff[i] += val
            eff[j] -= val
        p = [0] * len(self.c)
        for wi, row in zip(eff, self.conv):
            if wi:
                for k_idx, val in row:
                    p[k_idx] += wi * val
        return eff, p


@functools.lru_cache(maxsize=4)
def _get_cosj_ctx(target_str: str) -> _Cosj100018Context:
    return _Cosj100018Context(Path(target_str))


def _ray_intervals(rays4, box):
    b0, b1, g0, g1, den = box
    vals: dict[int, tuple[int, int]] = {}
    for ray in rays4:
        factors = []
        for (cl, cu), (al, au), (tl, tu) in ray:
            ba = (al * b0, al * b1, au * b0, au * b1)
            gt = (tl * g0, tl * g1, tu * g0, tu * g1)
            lo = cl + (min(ba) + min(gt)) // den
            hi = cu + _ceildiv(max(ba) + max(gt), den)
            cells = []
            for j in range(max(0, lo // H), min(24, hi // H + 2)):
                hhi = max(0, H - max(lo - j * H, j * H - hi, 0))
                if hhi:
                    hlo = max(0, H - max(abs(lo - j * H), abs(hi - j * H)))
                    cells.append((j, hlo, hhi))
            factors.append(cells)
        for iy, yl, yu in factors[0]:
            for ix, xl, xu in factors[1]:
                j = 24 * iy + ix
                lo_v, hi_v = vals.get(j, (0, 0))
                vals[j] = (lo_v + yl * xl, hi_v + yu * xu)
    divisor = 4 * H**2
    return [(j, (lo_v * NATIVE) // divisor, _ceildiv(hi_v * NATIVE, divisor)) for j, (lo_v, hi_v) in vals.items()]


def _strings(xs) -> list[str]:
    return [str(x) for x in xs]


def _make_model(A, d, radii, v, pos, eps, B=(), g=(), primal=False) -> dict[str, Any]:
    return {
        "kind": "lifted-linear-v1",
        "error_set": "box",
        "primal_exact": primal,
        "data_unit_denominator": str(UNIT),
        "A": [_strings(row) for row in A],
        "B": [_strings(row) for row in B],
        "g": _strings(g),
        "v": _strings(v),
        "d": _strings(d),
        "radii": _strings(radii),
        "epsilon": str(eps),
        "nonnegative": pos,
    }


def admit_jwst_cosj100018_f277w(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit a COSJ100018+022138 F277W lensing model (box, point, or peak) from raw COWLS FITS."""
    target = data_dir / "M25" / "COSJ100018+022138" if (data_dir / "M25").is_dir() else data_dir
    ctx = _get_cosj_ctx(str(target.resolve()))

    manifest = json.dumps(TRUSTED_COSJ100018, sort_keys=True, separators=(",", ":")).encode("ascii")
    expected_prov = {
        "lens": "COSJ100018+022138",
        "band": "F277W",
        "mass_model": "SIE+ExternalShear",
        "raw_manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "bank_sha256": BANK_SHA256,
    }
    phys = model_dict.get("physical")
    check(isinstance(phys, dict), "Missing physical provenance object")
    assert isinstance(phys, dict)
    check(all(phys.get(k) == v for k, v in expected_prov.items()), "Unrecognized lens, band, model, or raw manifest")
    s = {k: v for k, v in phys.items() if k not in expected_prov}
    tag = s.get("type")
    allowed_keys = {
        "point": {"type"},
        "box": {"type", "box_micro", "projection"},
        "peak": {"type", "projection", "source_region_arcsec"},
    }
    if tag == "point" and "point_micro" in s:
        allowed_keys["point"].add("point_micro")
    check(tag in allowed_keys and set(s) == allowed_keys[tag], f"Unexpected physical conditions for tag={tag!r}")

    if tag == "point":
        _, _, _, _, b_cat, g_cat, *_ = ctx.params
        b_val, g_val = F(b_cat), F(g_cat)
        if "point_micro" in s:
            b_val, g_val = [F(parse_int(z), 10**6) for z in s["point_micro"]]
            check(b_val > 0, "Invalid point mass scale")
        den = math.lcm(b_val.denominator, g_val.denominator)
        bp, gp = int(b_val * den), int(g_val * den)
        box = (bp, bp, gp, gp, den)
        cells = []
        widest = 0
        for ray, light in zip(ctx.c, ctx.lights):
            ls = _ray_intervals(ray, box) + [(576 + k_idx, lo, hi) for k_idx, (lo, hi) in enumerate(light)]
            widest = max(widest, max(hi - lo for _, lo, hi in ls))
            cells.append([(j, lo) for j, lo, hi in ls if lo])
        rows = []
        for pixels in ctx.conv:
            row = [0] * 589
            for k_idx, p_val in pixels:
                for j, lo in cells[k_idx]:
                    row[j] += p_val * lo
            rows.append(row)
        rows += [[x - y for x, y in zip(rows[i], rows[j])] for i, j in ctx.pairs]
        A = [[int(round(F(x * UNIT, NATIVE * ctx.kt))) for x in row] + [UNIT * int(i < len(ctx.off))] for i, row in enumerate(rows)]
        cap = 32
        eps = math.ceil(cap * (2 * F(widest * UNIT * ctx.abskt, NATIVE * ctx.kt) + F(1, 2)) + F(1, 2))
        rebuilt = _make_model(A, [round(dv * UNIT) for dv in ctx.data], ctx.radii, [0] * 590, [True] * 589 + [False], eps, [[1] * 589 + [0]], [cap], True)
    else:
        w = [parse_int(z) for z in s["projection"]]
        eff, p = ctx.effective(w)
        den = ctx.kt * NATIVE * WS
        cone = [0] * 589
        if tag == "box":
            box = [parse_int(z) for z in s["box_micro"]] + [10**6]
            check(0 < box[0] < box[1] and box[2] < box[3], "Invalid continuous (b, gamma_1) box")
        else:
            check(s["source_region_arcsec"] == ["-6", "6", "-6", "6"], "Invalid peak source region")
            box = None
        for idx, weight in enumerate(p):
            if not weight:
                continue
            ls = _ray_intervals(ctx.c[idx], box) if tag == "box" else []
            ls.extend((576 + k_idx, lo, hi) for k_idx, (lo, hi) in enumerate(ctx.lights[idx]))
            for j, lo, hi in ls:
                cone[j] += weight * (hi if weight > 0 else lo)
        row = [_ceildiv(x * UNIT, den) for x in cone]
        radius = _ceildiv(_dot([abs(x) for x in w], ctx.radii), WS) + math.ceil(_dot([abs(x) for x in eff], ctx.sys) * UNIT / WS)
        d_val = math.floor(_dot(w, ctx.data) * UNIT / WS)
        if tag == "peak":
            cy, cx, _, _, b_cat, g1, g2, oy, ox = ctx.params
            r_lim = (ctx.rad + 0.5) * 0.06 + max(abs(oy), abs(ox))
            check(r_lim + 2 * b_cat + (abs(g1) + abs(g2)) * (r_lim + max(abs(cy), abs(cx))) < 6, "Exterior sign unavailable")
            J = _ceildiv(sum(max(0, z) for z in p) * UNIT, ctx.kt * WS)
            row = [J] + row[576:]
            rebuilt = _make_model([row + [0, -UNIT]], [d_val], [radius], [J] + [0] * 15, [True] * 14 + [False, True], 1)
        else:
            rebuilt = _make_model([row + [0, -UNIT]], [d_val], [radius], [0] * 591, [True] * 589 + [False, True], 1)

    stripped = {k: v for k, v in model_dict.items() if k != "physical"}
    check(stripped == rebuilt, f"Rebuilt physical JWST model mismatch for tag={tag}")


def admit_jwst_psf_nullspace(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit a signed-PSF positive-nullspace obstruction bracket from raw COWLS M25 FITS."""
    m25_dir = data_dir / "M25" if (data_dir / "M25").is_dir() else data_dir
    phys = model_dict.get("physical")
    check(isinstance(phys, dict) and phys.get("type") == "psf_positive_root_bracket", "Bad PSF obstruction physical header")
    assert isinstance(phys, dict)
    lens = phys.get("lens")
    band = phys.get("band")
    direction = phys.get("direction")
    check(lens in PSF_HASHES and band in ("F150W", "F277W"), f"Unexpected lens/band: {lens}/{band}")
    check(isinstance(direction, list) and len(direction) == 2, "Invalid exposing direction")
    u, v = parse_int(direction[0]), parse_int(direction[1])
    check((u != 0 or v != 0) and math.gcd(u, v) == 1 and max(abs(u), abs(v)) <= 150, "Invalid coprime direction")

    folder = m25_dir / lens
    psf_file = folder / band / "psf_71x71.fits"
    psf_sha = _sha(psf_file)
    check(psf_sha == PSF_HASHES[lens][band], f"PSF SHA-256 mismatch for {lens}/{band}")

    def _hdr(name: str) -> dict[str, str]:
        raw = (folder / band / name).read_bytes()[:2880]
        cards = [raw[i : i + 80].decode("ascii") for i in range(0, 2880, 80)]
        return {c[:8].strip(): c[10:].split("/")[0].strip() for c in cards if c[8:10] == "= "}

    h_data = _hdr("data.fits")
    side = 419 if band == "F150W" else 209
    check(int(h_data["NAXIS1"]) == int(h_data["NAXIS2"]) == side, "Unexpected detector geometry")
    scale = F(_hdr("psf.fits")["PIXSCALE"])
    n_fine = scale / F(15, 1000)
    check(n_fine == (2 if band == "F150W" else 4), "Detector grid does not translate by whole common cells")

    p = _fits_2d_f64(psf_file)
    n = len(p)
    mid = n // 2
    check(n % 2 == 1 and n == len(p[0]), "Expected odd square native PSF")
    nz = [(u * (i - mid) + v * (j - mid), i, j, F(a)) for i, row in enumerate(p) for j, a in enumerate(row) if a]
    degree = max(z[0] for z in nz)
    leaders = [z for z in nz if z[0] == degree]
    check(len(leaders) == 1 and leaders[0][3] < 0, "No unique negative leading vertex")
    _, li, lj, lc = leaders[0]
    den = max(z[3].denominator for z in nz)
    ints = [int(z[3] * den) for z in nz]
    lead = int(lc * den)
    tail = sum(abs(x) for x in ints) - abs(lead)
    T = max(2, 2 * tail // (-lead) + 2)
    d_vec = [sum(ints) * T, -(T * lead + tail)]

    rebuilt = {
        "kind": "lifted-linear-v1",
        "error_set": "box",
        "primal_exact": True,
        "data_unit_denominator": str(den * T),
        "A": [["1", "0"], ["0", "1"]],
        "B": [["-1", "0"], ["0", "-1"]],
        "g": ["-1", "-1"],
        "d": _strings(d_vec),
        "v": ["0", "0"],
        "radii": ["0", "0"],
        "epsilon": "0",
        "nonnegative": [True, True],
        "physical": {
            "type": "psf_positive_root_bracket",
            "lens": lens,
            "band": band,
            "direction": direction,
            "vertex_yx": _strings([li, lj]),
            "degree": str(degree),
            "right_endpoint": str(T),
            "raw_psf_sha256": psf_sha,
            "detector_side": str(side),
            "common_cells_per_native_axis": str(n_fine),
        },
    }
    check(model_dict == rebuilt, f"Rebuilt PSF nullspace bracket mismatch for {lens}/{band}")
