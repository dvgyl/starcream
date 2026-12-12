from sky import *

for cat in sys.argv[1:]:
    for kind in ["switch", "CPL", "kg2", "kg1", "LCDM"]:
        fn = CACHE / (cat + "-" + kind + "-pivot.npz")
        if fn.exists():
            continue
        x = start(cat, kind)
        x[3:7] = [-0.36, 0.45, 0.15, 0.1]
        try:
            r = compute(cat, kind, x)
            dump(fn, r)
            print_fit(r)
        except Exception as e:
            print("Failure", cat, kind, str(e), flush=True)
