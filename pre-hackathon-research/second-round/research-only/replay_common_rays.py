"""Replay the common N28 projection. Supply Starcream root and the common-ray evidence file.

Use Python 3.10+ with NumPy, SciPy and Astropy. Keep replay_extended.py beside this file.
The projection routine and physical model come from that earlier pre-event calculation.
"""
import hashlib
import json
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("The verification requires enabled assertions.")
root = Path(sys.argv[1]).resolve()
record = json.loads(Path(sys.argv[2]).read_bytes())
extended = root / 'pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
here = Path(__file__).resolve().parent
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

assert digest(extended) == record['extended_sha256']
assert digest(here / 'replay_extended.py') == record['dependency_sha256']
sys.path.insert(0, str(here))
sys.argv[2] = str(extended)
import replay_extended as src

def rays(i, j, n):
    # Stream the rays. A complete cache would store millions of intermediate triples.
    for a in range(n):
        for b in range(n):
            yield src.ray(i + (a + .5)/n - .5, j + (b + .5)/n - .5)

src.rlist = rays
original = src.basis
box = record['box_micro']
assert box[0] <= 1200000 <= box[1] and box[2] <= -178000 <= box[3]
extended_data = json.loads(extended.read_bytes())
assert src.sha(src.J) == extended_data['reference_sha256']
seed = record['witness']
assert seed['N'] == 28 and seed['cap'] == 32 and seed['free'] is False
assert len(seed['w8']) == 8 and all(type(v) is int for v in seed['w8'])
assert all(type(v) is int for row in seed['w'] for v in row)
pixels = {(i, j) for i,j,w in seed['w']}
assert len(pixels) == len(seed['w'])
extra = pixels - set(map(tuple,src.pts))
assert sorted(map(list, extra)) == record['new_offsets']
for ext in extended_data['exclusions'][1:5]:
    assert extra <= {(i,j) for i,j,w in ext['w']}
sides = tuple(row['samples_per_axis'] for row in record['levels'])
assert sides in ((2,4,8),(2,4,8,16))
for n, data in zip(sides,record['levels'],strict=True):
    assert data['samples_per_axis'] == n
    src.basis = lambda i,j,b,N: original(i,j,b,N,n)
    out = src.exact(seed, box)
    result = {k:v for k,v in out.items() if k not in seed and k != 'box_micro'}
    assert result == data['projection'] and result['margin'] > 0
    print('Checked',n,'by',n,'using the same detector weights.',flush=True)
assert min(row['projection']['margin'] for row in record['levels']) == record['minimum_margin']
print('All recorded projections and their convex mixtures pass.')

# Each additional check changes one limit at a time. All other limits stay fixed.
# For a PSF change, each source and each foreground basis takes values in [0,1].
# The change in a predicted detector value is at most 32 times the L1 change
# in its normalized kernel. Sum over the absolute folded detector weights.
from fractions import Fraction as Q
folded = {(i, j): w for i, j, w in seed['w']}
for w, edge in zip(seed['w8'], src.edges, strict=True):
    for v, k in zip((w, -w), edge, strict=True):
        row = tuple(src.pts[k])
        folded[row] = folded.get(row, 0) + v
norm = sum(map(abs, folded.values()))
if len(extra) == 11:
    cap_increase, sky_decrease, error_increase, kernel_l1 = 25, Q(11,1000), Q(13,1000), Q(70,10**6)
else:
    assert len(extra) == 4
    cap_increase, sky_decrease, error_increase, kernel_l1 = 1, Q(1,1000), Q(1,1000), Q(7,10**6)
for data in record['levels']:
    bound = data['projection']
    costs = [
        cap_increase * max(0, bound['max_column']),
        sky_decrease * abs(bound['w_sum']) * src.tiny / src.W,
        error_increase * (bound['stat'] + bound['systematic']),
        kernel_l1 * seed['cap'] * norm * src.tiny / src.W
    ]
    assert bound['margin'] > max(costs)
print('The following changes also pass when applied separately.')
print('Amplitude cap', 32 + cap_increase)
print('Sky floor', float(-Q(15,1000) - sky_decrease))
print('Common error multiplier', float(1 + error_increase))
print('L1 distance from each normalized PSF row', float(kernel_l1))
