"""Replay a global certificate for the bounded logarithmic potential slope."""

from common import *
from low_support import measure, check_support


def lower(cat, L, r, test):
    inputs()
    assert test["R"] > 0 and type(test["R"]) == type(test["dual"]) == int
    ref = Reference(cat, r)
    gm, gq, gs, base, coarse, part = lower_parts(ref)
    dual = rat(test["dual"])
    y, J, H = measure(cat, test["extra"], gm, gq, gs, dual, rat(test["R"]))
    line = high(test["R"], tuple(test["tangency"]))
    C, detail = check_support(L, y, J, H, test["rows"])
    trial = a(r["total"]) - a(".065")
    result, stats = nuisance(C, dual, line, base, trial)
    return dict(
        lower=down(amin(result, coarse), 6), triples=stats, tail=[up(x) for x in line], **part, **detail
    )


def make(cat, L):
    import storage

    token = cat + str(L) + ({("BAO", 2): "b", ("Dovekie", 2): "d"}.get((cat, L), ""))
    r = json.loads(Path("numeric/" + token + ".json").read_text())
    test, _ = storage.construct(r, N=1400)
    test["tangency"] = high_points(test["R"] * 1.0e-12)
    out = lower(cat, L, r, test)
    result = dict(catalogue=cat, cap=L, reference=r, polynomial=test, bound=out)
    Path("certificates/" + cat + str(L) + ".json").write_text(
        json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
    )
    print(cat, L, out, "difference", r["total"] - out["lower"] * 1e-6, flush=True)
    return result


if __name__ == "__main__":
    import sys

    for cat in sys.argv[1:] or ["BAO", "Union", "Pantheon", "Dovekie"]:
        for L in (1, 2):
            make(cat, L)
