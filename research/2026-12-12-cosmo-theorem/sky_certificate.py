"""Package and verify the two direct CAMB evaluations of each numerical witness."""

from sky_exact import *
import sys

DEST = Path("certificates/sky.json")
SOURCES = ["pr3", "lite"]
KEYS = {
    "cat",
    "kind",
    "x",
    "pars",
    "H0",
    "X0",
    "rd",
    "rs",
    "zs",
    "theta",
    "DM",
    "H",
    "SN",
    "spectrum",
    "boost",
    "refine",
}


def names():
    for source in SOURCES:
        for cat in cats:
            for kind in rel.MODELS:
                yield source, cat, kind, False
        yield source, "Dovekie", "kg2", True


def label(source, cat, kind, alt):
    return "-".join([source, cat, kind]) + ("-second" if alt else "")


def pack(ident):
    source, cat, kind, alt = ident
    name = label(*ident)
    f = "-".join([source, cat, kind])
    single = cat == "Dovekie" and kind == "kg2" and not alt
    std = rel.CACHE / (f + ("-single" if single else "-fit") + ".npz")
    hi = rel.CACHE / (f + ("-alt" if alt else "-high") + ".npz")
    nu = json.loads(std.with_suffix(".json").read_text())["nuisance"]
    h = rel.load(hi)
    s = rel.load(std)
    assert set(h) == set(s) == KEYS
    if source == "pr3":
        h["fg"] = foreground(nu)
    h.update({"std_" + k: v for k, v in s.items()})
    rel.dump(rel.ROOT / (name + ".npz"), h)
    return nu


def extract(ident):
    source, cat, kind, alt = ident
    path = rel.ROOT / (label(*ident) + ".npz")
    raw = rel.load(path)
    std = {k: raw.pop("std_" + k) for k in KEYS}
    fg = raw.pop("fg") if source == "pr3" else None
    assert set(raw) == KEYS
    for rec, boost, n in [(raw, 1.3, 2), (std, 1.0, 1)]:
        assert rec["cat"] == cat and rec["kind"] == kind and rec["boost"] == boost and rec["refine"] == n
        for k in KEYS - {"cat", "kind"}:
            assert np.isfinite(rec[k]).all()
        assert (len(rec["x"]) == 10) == (cat == "Dovekie" and kind == "kg2" and not alt)
        assert 0.010 < rec["theta"] < 0.011 and 45 < rec["H0"] < 95 and 140 < rec["rs"] < 152
    for k in ["x", "pars", "H0"]:
        assert np.array_equal(raw[k], std[k])
    return raw, std, fg, digest(path)


def release_check(rec, source, nu, fg):
    bound, field = enclose(rec, source, nu, fg)
    scores = rel.pr3_scores(rec, nu) if source == "pr3" else rel.scores(rec, nu)
    if source == "lite":
        scores["gaussian"] = scores["compressed_at_angle"]
    for key, val in scores.items():
        if key in ("offset", "compressed_at_angle"):
            continue
        lo, hi = bound[key]
        assert lo - 1 < val * 1.0e6 < hi + 1, (rec["cat"], rec["kind"], key, lo, hi, val)
    return dict(score=bound, field=field)


def sub(u, v):
    return [u[0] - v[1], u[1] - v[0]]


def maxabs(u):
    return max(-u[0], u[1])


def check_one(ident, nu):
    source, cat, kind, alt = ident
    hi, std, fg, sha = extract(ident)
    a1 = release_check(hi, source, nu, fg)
    b1 = release_check(std, source, nu, fg)
    change = sub(a1["score"]["total"], b1["score"]["total"])
    drift = dilation(hi, source, nu, fg)
    result = dict(
        sha256=sha,
        nuisance=nu,
        high=a1,
        standard=b1,
        accuracy_change=change,
        acoustic_displacement_e9=drift,
        H0=hi["H0"],
        X0=hi["X0"],
        theta=hi["theta"],
        b=hi["pars"][0],
        c=hi["pars"][1],
        tau=hi["pars"][5],
        ns=hi["pars"][4],
        ln_amplitude_minus_2tau=hi["pars"][3],
        shape=hi["x"][7:].tolist(),
    )
    print("SPECTRUM", label(*ident), a1["score"]["total"], change, drift, flush=True)
    return result


def summary(rows):
    out = {}
    for source in SOURCES:
        data = {}
        for cat in cats:
            base = rows[label(source, cat, "CPL", False)]
            for m in rel.MODELS:
                if m == "CPL":
                    continue
                key = label(source, cat, m, False)
                r = rows[key]
                first, second = r["high"]["score"], base["high"]["score"]
                data[key] = dict(
                    gap=sub(first["total"], second["total"]),
                    replacement_difference=sub(first["replacement"], second["replacement"]),
                    gap_accuracy_change=sub(r["accuracy_change"], base["accuracy_change"]),
                )
        selected = [
            r for key, r in rows.items() if key.startswith(source + "-") and not key.endswith("-second")
        ]
        assert len(selected) == 20
        out[source] = dict(
            comparisons=data,
            maximum_width=max(
                r["high"]["score"]["total"][1] - r["high"]["score"]["total"][0] for r in selected
            ),
            maximum_accuracy_change=max(maxabs(r["accuracy_change"]) for r in selected),
            maximum_gap_accuracy_change=max(maxabs(r["gap_accuracy_change"]) for r in data.values()),
            maximum_displacement_e9=max(maxabs(r["acoustic_displacement_e9"]) for r in selected),
            replacement_range=[
                min(r["replacement_difference"][0] for r in data.values()),
                max(r["replacement_difference"][1] for r in data.values()),
            ],
        )
    return out


def verify(generate=False):
    inputs()
    if not generate:
        doc = json.loads(DEST.read_text())
    rows = {}
    for ident in names():
        key = label(*ident)
        nu = pack(ident) if generate else doc["cases"][key]["nuisance"]
        val = check_one(ident, nu)
        if not generate:
            assert val == doc["cases"][key], key
        rows[key] = val
    result = dict(
        unit="1e-6 unless a suffix indicates a different scale",
        cases=rows,
        summary=summary(rows),
        early=early_envelope(),
    )
    if generate:
        DEST.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    else:
        assert doc == result
    print("SKY", len(rows), result["early"], flush=True)
    return result


def regenerate(filters):
    # Numerical CAMB cross-check. Only the scores at the archived arrays have interval bounds.
    select_all = not filters
    for ident in names():
        key = label(*ident)
        if not select_all and key not in filters:
            continue
        if key in filters:
            filters.remove(key)
        for r in extract(ident)[:2]:
            q = rel.compute(
                r["cat"], r["kind"], r["x"], boost=r["boost"], refine=r["refine"], H0=r["H0"]
            )
            for k, v in r.items():
                if k in ("cat", "kind"):
                    assert q[k] == v
                else:
                    assert np.allclose(q[k], v, atol=2.0e-10, rtol=1.0e-8), (
                        key,
                        k,
                        np.max(abs(q[k] - v)),
                    )
            print("CAMB REPLAY", key, r["boost"], flush=True)
    assert not filters, filters


if __name__ == "__main__":
    if sys.argv[1:2] == ["--camb"]:
        regenerate(set(sys.argv[2:]))
    else:
        verify(sys.argv[1:] == ["--make"])
