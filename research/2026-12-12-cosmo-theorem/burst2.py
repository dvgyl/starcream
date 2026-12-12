from search_kg import *
from functools import lru_cache

cat = "Dovekie"
L = 2
r = json.load(open("numeric/" + cat + "2.json"))
init = np.r_[r["par"], 3.82, 4.4]


def build(x):
    return np.r_[x[:4], 0.0, x[4:]]


def cost(x):
    try:
        return solve(cat, L, build(x))[0]["total"]
    except ValueError:
        return 1700.0


res = minimize(cost, init, method="BFGS", jac="3-point", options={"maxiter": 60, "gtol": 0.00003})
r, vals = solve(cat, L, build(res.x), rtol=1.0e-13)
print(res, r["total"], r["dual"], r["ends"], vals(r["ends"])[1], flush=True)
Path("numeric/Dovekie2d.json").write_text(json.dumps(r))
