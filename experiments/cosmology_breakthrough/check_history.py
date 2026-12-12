"""Repeat the two geometry examples at higher resolution."""
import json
from early_history import ROOT,evaluate

def main():
    models=json.loads((ROOT/"early_history.json").read_text())
    out={}
    for mass, values in models.items():
        best=min(values["refined_candidates"],key=lambda r:r["chi2"])
        out[mass]=[dict(massive_species=count,**evaluate(best["params"],float(mass),n=n,boost=2,count=count)[1])
                   for n,count in ((1700,3),(3400,3),(3400,1))]
    (ROOT/"history_checks.json").write_text(json.dumps(out,indent=2)+"\n")
    for k,records in out.items():
        print(k,[(r["massive_species"],r["chi2"],r["chi2_without_DV"],r["scalar_fraction_zstar"]) for r in records])

if __name__=="__main__":
    main()
