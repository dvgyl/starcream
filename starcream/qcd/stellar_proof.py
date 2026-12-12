"""Check the stellar inequalities and the brackets for prescribed masses."""

from fractions import Fraction as F

from .eos import HIGH, MU_H, N_L, bridge_start, conformal_match, knots

JUMP = F("52.65")
ROOTS = {
    "1.4": ("47.90890940430","47.90890940440","12.51524836","12.51524838"),
    "1.42": ("49.23296662","49.23296664","12.53318","12.53319"),
    "1.908": ("112.03478142","112.03478144","12.64976","12.64977"),
    "2.01": ("151.88610694","151.88610696","12.48436","12.48437"),
    "2.08": ("249.917156220","249.917156250","12.030198","12.030200"),
}
SWEEP = (("1/3",195),("0.35",200),("0.40",210),("0.45",220),("0.50",230),("1",320))
TRACE_ROOTS = {
    "1.4": ("53.79042130","53.79042133","12.14168","12.14169"),
    "1.42": ("55.23942906","55.23942912","12.16067","12.16069"),
    "1.908": ("120.4712057","120.4712059","12.34918","12.34919"),
    "2.01": ("156.3456609","156.3456613","12.24718","12.24720"),
    "2.08": ("205.9728844","205.9728849","12.06193","12.06195"),
}
MARGINAL_ROOT = {"1.4": ("52.56672190","52.56672194","12.27380","12.27382")}
MARGINAL_POINTS = {
    54: ("1.418","1.420","12.289","12.291"),
    132: ("1.892","1.924","12.30","12.34"),
    200: ("2.007","2.010","12.02","12.03"),
    235: ("2.025","2.027","11.870","11.873"),
}
SCENARIOS = {
    "conformal_stars": (JUMP,F(1,3),ROOTS,("578.882","578.884")),
    "conformal_marginals": (F(63),F(1,3),MARGINAL_ROOT,("510","511")),
    "trace_stars": (F(75),F(3,8),TRACE_ROOTS,("484","486")),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def crust_cap(branch,cap):
    pts = knots(branch)
    require(pts[0][1]>0 and all((q-p)<=cap*(f-e) for (p,e),(q,f) in zip(pts,pts[1:])),
            "The selected crust exceeds the cap.")


def endpoint_witness(scenario="conformal_stars"):
    jump,cap,_,_ = SCENARIOS[scenario]
    p,e = knots("soft")[-1]
    mu,n,pb = bridge_start("soft",jump,cap)
    _,a,b,q,pt = conformal_match("soft",jump,2,cap)
    nh,ph = HIGH[2]
    require(a>0 and b>a and mu**4<q<MU_H**4 and pt>258,
            "The high-density switch is outside its allowed range.")
    mu_l = (e+p)/N_L
    if cap==F(1,3):
        require(mu==mu_l and mu*n==e+p+jump, "The first jump failed.")
    else:
        t = F(7,6)
        require(mu==mu_l*t**3 and n*mu_l==(e+p+jump)*t**8
                and pb==p+(e+p+jump)*F(3,11)*(t**11-1) and pb>258,
                "The intermediate core interval failed.")
    require(a*mu**3==n and b*MU_H**3==nh and mu*n>4*pb,
            "The baryon densities differ from the specified endpoints.")
    require(pt+b*(MU_H**4-q)/4==ph and e-3*p>0 and (MU_H*nh-4*ph)>0,
            "The pressure or the trace condition failed.")
    crust_cap("soft",F(1,3))
    if scenario=="conformal_stars":
        intercept = e+jump-3*p
        minimum = intercept/(3*(intercept+3*258))
        require(minimum==F(213961,2963883) and
                all(F(1,3)-pk/ek>=minimum for pk,ek in knots("soft")),
                "The minimum trace anomaly inside the massive star failed.")
    return q


def rounded(v,digits):
    from .validated_tov import INTEGER
    unit = 10**digits
    if INTEGER:
        from .integer_intervals import S
        return [str(v.lo*unit//S),str(-(-v.hi*unit//S))]
    return [str((v*unit).lower().floor().unique_fmpz()),
            str((v*unit).upper().ceil().unique_fmpz())]


def record(v):
    return {"steps": v["steps"],"decimal_places": 16,
            **{k:rounded(x,16) for k,x in v.items() if k!="steps"}}


def root_proof(target,scenario="conformal_stars"):
    from .validated_tov import ball,star
    jump,cap,roots,tidal_bounds = SCENARIOS[scenario]
    lo,hi,rmin,rmax = map(ball,roots[target])
    left = star(lo,jump,cap)
    right = star(hi,jump,cap)
    require(left["mass"]<ball(target)<right["mass"], "The endpoints do not bracket the requested mass.")
    family = star(lo.union(hi),jump,cap)
    require(rmin<family["radius"]<rmax, "The family exceeds its stated radius interval.")
    if target=="1.4":
        require(ball(tidal_bounds[0])<family["tidal"]<ball(tidal_bounds[1]), "The tidal interval failed.")
    return {"left":record(left),"right":record(right),"family":record(family)}


def marginal_point(pc):
    from .validated_tov import ball,star
    v = star(F(pc),F(63))
    mlo,mhi,rlo,rhi = map(ball,MARGINAL_POINTS[pc])
    require(mlo<v["mass"]<mhi and rlo<v["radius"]<rhi, "A pulsar witness failed.")
    return record(v)


def heavy_proof():
    from .validated_tov import ball,star
    v = star(F(258))
    require(ball("2.08080552")<v["mass"]<ball("2.08080553"), "The massive-star interval failed.")
    require(ball("11.99541314")<v["radius"]<ball("11.99541316"), "The massive-star radius failed.")
    return record(v)


def mass_only_proof():
    from .validated_tov import ball,star
    cap = F(13,50)
    crust_cap("stiff",cap)
    v = star(F(160),jump=F(0),cap=cap,branch="stiff")
    require(ball("2.08667061")<v["mass"]<ball("2.08667063"), "The sub-conformal mass interval failed.")
    return record(v)
