"""Replay all pairs through the locked reference kernel. Test malformed inputs in memory."""
import copy
import importlib.util
import json
import statistics
import sys
import time
from unittest.mock import patch
import admit_and_verify_lensing as av
import admit_color_obstructions as ac

sys.dont_write_bytecode=True
locked=av.HERE.parents[1]/"pre-hackathon-research/desi_continuous_proof/verify_desi_proofs.py"
spec=importlib.util.spec_from_file_location("locked_reference",locked)
ref=importlib.util.module_from_spec(spec);spec.loader.exec_module(ref)


def main():
    tests=[];rows=[]
    def rejected(name,func):
        try:func()
        except (ValueError,KeyError,TypeError):tests.append(name);return
        raise AssertionError(name+" was accepted")
    for release in ["release.json","color_release.json"]:
        for item in av.read_json(av.HERE/release)["claims"]:
            m=av.read_json(av.HERE/item["model"]); c=av.read_json(av.HERE/item["certificate"])
            ref.verify(m,c)
            ts=[]
            for rep in range(8):
                start=time.perf_counter_ns();av.kernel(m,c)
                if rep:ts.append((time.perf_counter_ns()-start)*1e-6)
            rows.append(dict(claim=item["certificate"],warm_kernel_median_ms=statistics.median(ts)))
    c=av.read_json(av.HERE/"red_5_4.certificate.json"); m=av.read_json(av.HERE/"red_5_4.model.json")
    for name,mal in [("JSON float",1.0),("underscore","1_000"),("negative zero","-0"),("trailing whitespace","1\n")]:
        rejected(name,lambda:av.kernel(m,{**c,"claim":[mal,"1"]}))
    rejected("string cone flag",lambda:av.kernel({**m,"nonnegative":["true"]+m["nonnegative"][1:]},c))
    rejected("negative unit",lambda:av.kernel({**m,"data_unit_denominator":"-1"},c))
    rejected("inflated claim",lambda:av.kernel(m,{**c,"claim":[str(int(c["claim"][0])+1),"1"]}))
    a=av.Admission()
    s=copy.deepcopy(m["physical"]);s["projection"][0]=str(int(s["projection"][0])+1)
    rejected("nonzero sky response",lambda:av.rebuild(a,s))
    pk=av.read_json(av.HERE/"peak.model.json")["physical"]
    rejected("altered peak domain",lambda:av.rebuild(a,{**pk,"source_region_arcsec":["-1","1","-1","1"]}))
    with patch.object(ac,"sha",return_value="0"*64):
        rejected("raw PSF digest",lambda:ac.admit("COSJ100018+022138","F277W",["-5","-7"]))
    rejected("unexposed PSF direction",lambda:ac.admit("COSJ100018+022138","F277W",["0","0"]))
    print(json.dumps(dict(reference_kernel_sha256=av.sha(locked),reference_passes=len(rows),negative_tests=tests,
                          warm_kernel=rows),indent=2))
if __name__=="__main__":main()
