"""Use a single rolling interval to test sensitivity to a second kinetic episode."""

from fit_sky import *

cat = "Dovekie"
kind = "kg2"
if __name__ == "__main__":
    fast = FastPlik()
    for which in ["pr3", "lite"]:
        rec = load(CACHE / "Dovekie-kg1-pivot.npz")
        rec["kind"] = kind
        rec["x"] = np.r_[rec["x"][:7], 0.978, 0.0002, 1.0]
        x, nu, base = update(rec, fast if which == "pr3" else None)
        print("trial", which, x, base, flush=True)
        name = which + "-Dovekie-kg2-single"
        r = compute(cat, kind, x)
        dump(CACHE / (name + ".npz"), r)
        if which == "pr3":
            nuis, parts = profile_pr3(r, fast, nu)
        else:
            nuis, parts = lite_profile(r)
        (CACHE / (name + ".json")).write_text(
            json.dumps(dict(parts=parts, nuisance=nuis), indent=2) + "\n"
        )
        print("RESULT", name, parts, flush=True)
