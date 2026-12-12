from search_kg import *


def run(cat, L, seed):
    def cost(x):
        try:
            r, vals = solve(cat, L, x, rtol=1.0e-11)
            if not np.all(np.diff(x[3:]) > 0.0):
                return 1e8
            return r["total"] + 1.0e4 * min(0, vals(x[3:] * 0.1)[1].min()) ** 2
        except ValueError:
            return 1.0e9

    # A zero interval may separate two kinetic episodes.
    res = minimize(cost, seed, method="BFGS", jac="3-point", options={"maxiter": 80, "gtol": 5.0e-5})
    r, v = solve(cat, L, res.x, 1.0e-13)
    print(
        cat,
        L,
        res.success,
        res.nit,
        r["total"],
        r["chi"],
        r["dual"],
        r["bao"][0],
        r["ends"],
        r["par"],
        v(r["ends"])[1],
        flush=True,
    )
    return r


if __name__ == "__main__":
    for cat in ["BAO", "Dovekie"]:
        r = json.load(open("numeric/" + cat + "2.json"))
        x = np.array(r["par"])
        if cat == "Dovekie":
            s = np.r_[x[:3], 2.56, 3.60, 4.43]
        else:
            s = np.r_[x[:3], 3.15, 3.65, 4.30]
        r = run(cat, 2, s)
        Path("numeric/" + cat + "2b.json").write_text(json.dumps(r))
