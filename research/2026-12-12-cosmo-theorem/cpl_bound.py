"""Certify the CPL lower bound on the full nuisance box and the stated equation-of-state box."""

from cpl_data import *
from run_cover import cover
from upper import witness


def conclude(cat, r, meta, target, path=None):
    mats, dual, base, coarse, detail = meta
    path, stats = cover(mats, target, path)
    assert stats[0] == 2 * (stats[2] + stats[3]) - 1 and stats[3] > 0
    result, triples = nuisance(A(target) / SCALE, dual, high(0, ()), base, a(r["total"]) - a(".15"))
    bound = dict(
        target=target, stats=stats, triples=triples, lower=down(amin(coarse, result), 6), **detail
    )
    return path, bound


def make(cat):
    r = json.load(open("seeds/" + cat + "CPLfit.json"))
    meta = prepare(cat, r)
    target = reference_target(r, meta[1], a(".16"))
    path, bound = conclude(cat, r, meta, target)
    assert conclude(cat, r, meta, target, path)[1] == bound
    upper = witness(cat, json.load(open("certificates/" + cat + "-examples.json"))["witnesses"]["CPL"])[
        "upper"
    ]
    assert 0 < upper - bound["lower"] <= 250000
    print(cat, bound, "upper", upper, "width", (upper - bound["lower"]) / 1e6, flush=True)
    dest = Path("certificates") / (cat + "-CPL")
    dest.with_suffix(".i32").write_bytes(path.astype("<i4").tobytes())
    cert = dict(catalogue=cat, w0=[-3, 1], wa=[-8, 4], bound=bound, upper=upper)
    dest.with_suffix(".json").write_text(json.dumps(cert, indent=2) + "\n")


def verify(cat, cert=None, tree=None):
    dest = Path("certificates") / (cat + "-CPL")
    if cert is None:
        cert = json.loads(dest.with_suffix(".json").read_text())
    if tree is None:
        tree = dest.with_suffix(".i32").read_bytes()
    path = np.ascontiguousarray(np.frombuffer(tree, dtype="<i4"), dtype=np.int32)
    r = json.load(open("seeds/" + cat + "CPLfit.json"))
    meta = prepare(cat, r)
    target = cert["bound"]["target"]
    assert type(target) is int
    _, bound = conclude(cat, r, meta, target, path)
    upper = witness(cat, json.load(open("certificates/" + cat + "-examples.json"))["witnesses"]["CPL"])[
        "upper"
    ]
    assert cert == dict(catalogue=cat, w0=[-3, 1], wa=[-8, 4], bound=bound, upper=upper)
    assert 0 < upper - bound["lower"] <= 250000
    return bound["lower"], upper


if __name__ == "__main__":
    import sys

    for cat in sys.argv[1:] or ["BAO", "Pantheon", "Dovekie", "Union"]:
        make(cat)
