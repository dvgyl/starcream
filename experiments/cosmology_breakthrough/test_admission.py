"""Check rejection of altered data, witnesses, and distance bounds."""
import copy
import hashlib
import json
from verify import ROOT,HIGH,admit


def main():
    good=json.loads((ROOT/"high_h_model.json").read_text())
    cert=json.loads((ROOT/"high_h_certificate.json").read_text())
    cases=(("cap",lambda p,c:p["g"].__setitem__(0,"1")),
           ("data",lambda p,c:p["d"].__setitem__(0,"0")),
           ("covariance",lambda p,c:p["C"][0].__setitem__(1,"1")),
           ("boolean",lambda p,c:p["nonnegative"].__setitem__(0,0)),
           ("hypothesis",lambda p,c:p["conditions"].__setitem__(0,"H0 >= 60 km/s/Mpc")),
           ("scale",lambda p,c:p.__setitem__("data_unit_denominator","-1")),
           ("witness",lambda p,c:c["multipliers"].__setitem__(0,"-1")),
           ("claim",lambda p,c:c.update(claim=["40","1"])),
           ("integer syntax",lambda p,c:c.update(claim=["1_0","1"])))
    for name,change in cases:
        p,c=copy.deepcopy(good),copy.deepcopy(cert)
        change(p,c)
        raw=json.dumps(p).encode()
        c["model_sha256"]=hashlib.sha256(raw).hexdigest()
        try:
            admit(raw,c,HIGH)
        except ValueError:
            continue
        raise AssertionError(name)
    early=json.loads((ROOT/"canonical_060_model.json").read_bytes())
    early_cert=json.loads((ROOT/"canonical_060_certificate.json").read_bytes())
    more=(
        lambda p:p["C"][-1].__setitem__(-1,"1"),
        lambda p:p["active_cuts"].__setitem__(0,-1),
        lambda p:p["B"][0].__setitem__(0,"1"),
    )
    for change in more:
        p,c=copy.deepcopy(early),copy.deepcopy(early_cert)
        change(p)
        raw=json.dumps(p).encode()
        c["model_sha256"]=hashlib.sha256(raw).hexdigest()
        try:
            admit(raw,c,"canonical-0.060")
        except ValueError:
            continue
        raise AssertionError("Altered joint model passed")
    print(len(cases)+len(more),"altered inputs rejected")


if __name__=="__main__":
    main()
