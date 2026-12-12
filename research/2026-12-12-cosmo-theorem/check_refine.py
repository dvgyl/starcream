"""Run the two accuracy settings at the same fitted parameters."""

from refine_sky import *


def candidate(which, cat, kind):
    tag = "single" if cat == "Dovekie" and kind == "kg2" else "fit"
    return CACHE / f"{which}-{cat}-{kind}-{tag}.npz"


if __name__ == "__main__":
    which = sys.argv[1]
    for cat in sys.argv[2:] or cats:
        for kind in MODELS:
            path = candidate(which, cat, kind)
            if path.exists():
                refine(path)
