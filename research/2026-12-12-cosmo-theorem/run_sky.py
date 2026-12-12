"""Run each proposed witness through CAMB and profile the released instrument parameters."""

from fit_sky import *
import traceback


def optimize(which, catalogues, tag="fit", boost=1.0, refine=1):
    fast = FastPlik() if which == "pr3" else None
    for cat in catalogues:
        for kind in ["CPL", "switch", "kg1", "kg2", "LCDM"]:
            name = f"{which}-{cat}-{kind}-{tag}"
            dest = CACHE / (name + ".npz")
            try:
                if tag == "fit":
                    x, nu = propose(which, cat, kind, fast)
                else:
                    x, nu = propose(which, cat, kind, fast, base=which + "-fit", tag=tag)
                if not dest.exists():
                    rec = compute(cat, kind, x, boost, refine)
                    dump(dest, rec)
                else:
                    rec = load(dest)
                if fast:
                    nuis, parts = profile_pr3(rec, fast, nu)
                else:
                    nuis, parts = lite_profile(rec)
                (CACHE / (name + ".json")).write_text(
                    json.dumps(dict(parts=parts, nuisance=nuis), indent=2) + "\n"
                )
                print("RESULT", name, {k: round(float(v), 6) for k, v in parts.items()}, flush=True)
            except Exception:
                print("ERROR", name, flush=True)
                traceback.print_exc()


if __name__ == "__main__":
    optimize(sys.argv[1], sys.argv[2:] or cats)
