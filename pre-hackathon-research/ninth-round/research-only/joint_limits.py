"""Check the joint error limits for the sharp detector deletion count."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(sys.argv[1]) / "pre-hackathon-research"
one = F(1, 10**12)
records = {}
def read(round_name, name):
    p = root / round_name / "records" / name
    raw = p.read_bytes()
    records[str(p.relative_to(root))] = sha256(raw).hexdigest()
    return json.loads(raw)

bounded = read("ninth-round", "bounded.json")
direct = read("sixth-round", "direct.json")
mixtures = read("sixth-round", "mixtures.json")
link = "sixth-round/records/mixtures.json"
assert direct["inputs"]["pre-hackathon-research/" + link] == records[link]
assert direct["source_sha256"] == sha256((root/"sixth-round/research-only/direct.py").read_bytes()).hexdigest()
for name, digest in bounded["program_hashes"].items():
    if name == "witnesses.json":
        source = root/"ninth-round/records"/name
    elif name == "localization.py":
        source = root/"sixth-round/research-only"/name
    else:
        assert name in {"corruption.py", "bounded.py", "fields.py", "field.cc"}
        source = root/"ninth-round/research-only"/name
    assert sha256(source.read_bytes()).hexdigest() == digest
s = bounded["sensitivity_trillionths"]
assert bounded["lower"]["pairwise_disjoint"]
assert [row["support_size"] for row in bounded["lower"]["tests"]] == [860,452,293]
limits = list(map(F, direct["combined_limits"]))
assert limits == [F(".400"), F(".185")]
delta = F(".00009")
rise, fall = F(".0001860"), F(".0000413")
increase, decrease = F(".001001"), F(".000223")
# For the third test an absolute shift follows the multiplication.
distance, shift, factor = F(".00008"), F(".00005"), F(".0002")
remaining = []
for bound, witness in zip(s["detector_tests_by_outer_peak"]["32"],
                          bounded["lower"]["tests"], strict=True):
    weight = F(bound["weight_norm"])
    cost = witness["error_upper_trillionths"] * one
    assert weight > 0 and cost > 0
    start = witness["gap_lower_trillionths"] * one
    outer = F(witness["prices_upper_quintillionths"]["outer_peak"], 10**18)
    reserve = start - 32 * outer
    assert reserve >= bound["reserve_lower"] * one
    net = reserve - 16 * delta * weight
    triple = reserve - (16 * distance + shift) * weight - factor * cost
    remaining.append([net - rise * weight, net - increase * cost, triple])
dark = s["dark_fit"]
loss = delta * dark["maximum_height_upper"] * one / 2
assert dark["maximum_height_upper"] * one <= 32
# Compare absolute and fractional errors separately.
triple_loss = distance * dark["maximum_height_upper"] * one / 2
dark_left = [dark["slack_lower"] * one - loss - fall,
             1 - decrease - dark["ratio_upper"] * one - loss / min(limits),
             1 - factor - dark["ratio_upper"] * one - (triple_loss + shift) / min(limits)]
assert mixtures["transfer"]["sky_numerator"] == -15 * 10**7
assert mixtures["transfer"]["scene_denominator"] == 10**10
height = F(mixtures["transfer"]["preconvolution_upper"])
assert height < 32
cost = (delta + F(mixtures["normalized_l1_change"])) * height / 2
full = []
for centre, limit, test in zip([True,False], limits, direct["near_fits"], strict=True):
    assert test["central"] == centre
    residual = F(test["unperturbed_max"]) + cost
    both = limit * (1 - factor) - shift - residual + (delta - distance) * height / 2
    full.append([limit - fall - residual, limit * (1 - decrease) - residual, both])
assert min(v for row in remaining + [dark_left] + full for v in row) > 0
def downward(row):
    return [int(v // one) for v in row]
report = dict(inputs=records, program=sha256(Path(__file__).read_bytes()).hexdigest(),
              limit_types=["additive", "multiplicative", "both"], unit="trillionths",
              both=dict(kernel_L1=str(distance), absolute_shift=str(shift), factor_change=str(factor)),
              input_range=[0,32], kernel_L1=str(delta), additive=[str(-fall),str(rise)],
              multiplicative=[str(1-decrease),str(1+increase)],
              detector_reserves=[downward(v) for v in remaining],
              dark_fit_absolute_and_fractional=downward(dark_left),
              all_pixels_sky_minus_0015_absolute=[downward(v) for v in full])
print(json.dumps(report,sort_keys=True,indent=2))
