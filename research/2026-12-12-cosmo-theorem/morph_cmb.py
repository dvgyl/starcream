from sky import *

for cat in ["Pantheon", "BAO"]:
    p = start(cat, "CPL")
    p[:7] = [0.2, -0.6, 0.55, -0.36, 0.45, 0.15, 0.1]
    for j in [7, 8]:
        for sign in [1, -1]:
            x = p.copy()
            x[j] += sign * [0.07, 0.25][j - 7]
            dest = CACHE / f"{cat}-cpl-{j}-{sign}.npz"
            if dest.exists():
                continue
            r = compute(cat, "CPL", x)
            dump(dest, r)
            print_fit(r)
