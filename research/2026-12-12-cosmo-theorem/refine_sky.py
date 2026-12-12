"""Re-evaluate a witness at the same Hubble constant with tighter CAMB settings."""

from run_sky import *


def refine(path, boost=1.3, refine=2, tag="high"):
    stem = path.stem
    name = stem.rsplit("-", 1)[0] + "-" + tag
    dest = CACHE / (name + ".npz")
    if dest.exists():
        return
    r = load(path)
    rec = compute(r["cat"], r["kind"], r["x"], boost, refine, H0=r["H0"])
    r1 = json.loads(path.with_suffix(".json").read_text())
    if name.startswith("pr3"):
        parts = pr3_scores(rec, r1["nuisance"])
    else:
        parts = scores(rec, r1["nuisance"])
    print(
        "REFINE",
        stem,
        "total",
        round(parts["total"], 6),
        "change",
        round(parts["total"] - r1["parts"]["total"], 6),
        "max DM rel",
        np.max(abs(rec["DM"] / r["DM"] - 1)),
        "D2",
        round(rec["spectrum"][0, 2], 5),
        flush=True,
    )
    dump(dest, rec)


if __name__ == "__main__":
    import sys

    for s in sys.argv[1:]:
        for f in sorted(CACHE.glob(s + "-fit.npz")):
            refine(f)
