# One inequality for rectangles and disks

This is pre-event science on the open F277W observation of COSJ100018+022138. Use the model in DISK_PROOF.md. The statistical limits, signed kernel, core interval, detector area mean, paired differences, foregrounds, sky floor and coefficient cap are unchanged.

The joint weights are the exact rectangle weights from the tenth round. The extra three integers specify one test disk. The replay checks that both proofs use the same direct weights and the same difference weights. It also compares their detector budgets.

Use P=7811325 in units of 10⁻⁹. The largest foreground upper projection is 5981975. The rectangle upper projection is 1125730453953545 / 2⁵⁷. The disk upper projection is 1125730474734925 / 2⁵⁷. Each is at most P × 10⁻⁹.

Thus for any joint mixture with a uniform detector-area mean under the common cap of 32,

    403906761 ≤ 32 × 7811325 + 609604741 s,
    s ≥ 153944361/609604741 > 0.25253143.

This is a necessary condition. Its assumptions do not assign a coverage probability.

Use an arbitrary nonnegative measure of unit-peak axis-aligned rectangles and circular disks. Both centres and sizes are free. Both types of indicator may appear together. The measure mass plus the 13 foreground amplitudes is at most 32. Charge each Sérsic component by its central brightness Iₑ exp(bₙ). This cap can restrict high-index profiles even at low integrated flux. Different summands can have different shapes. A product of two unit-peak linear tents is the average of rectangle indicators with independently uniform half-width fractions. The disk proof includes any unit-peak circular profile that is nonincreasing in radius. This includes every positive circular Sérsic index. Both averages preserve coefficient mass. A mixture can therefore contain all these types together.

## Detector check and disk check

Use the detector and disk procedure in DISK_PROOF.md with joint-weights.json and the target 7811325. The separate disk-only calculation there uses different weights. For the joint vector, the test disk has projected value between 921610593355972 / 2⁵⁷ and 960088553108009 / 2⁵⁷ for every allowed core. This interval describes one disk. It does not enclose the maximum over all disks.

## Rectangle coordinates and the integer scan

Use [the finer rectangle calculation](WARPED_PROOF.md). Its two monotone maps send [−11,11] to [−3968,3968]. The largest horizontal slope is 2048. The largest vertical slope is 1024. These changes affect the bounds for rectangles only. Apply the disk proof in the original angular coordinates. The two searches need a common detector inequality. They do not need the same auxiliary coordinates or partitions.

## Replay

Set ROOT to the repository. Read the programs from C and the weights from A. Use a fresh working directory. Use one thread and keep assertions enabled. The programs read two named FITS files and the required public research records.

```sh
C="$ROOT/pre-hackathon-research/thirteenth-round/research-only/shapes"
A="$ROOT/pre-hackathon-research/thirteenth-round/records/shapes"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
P="$HOME/.venvs/astro/bin/python3"
T="$ROOT/pre-hackathon-research/tenth-round"
F="$ROOT/pre-hackathon-research/fifth-round/research-only"
nice -n 16 "$P" -IB "$C/warped.py" "$ROOT" "$T/records/rectangle-weights.json" rect.json
nice -n 16 "$P" -IB "$C/disk.py" "$ROOT" "$A/joint-weights.json" disks.json --upper 7811325
nice -n 16 "$P" -IB "$C/check_joint.py" "$ROOT" rect.json disks.json
for test in disk_bounds_test warp_test
do
    nice -n 16 clang++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
        -I "$T/research-only" -I "$F" "$C/$test.cpp" -o "$test"
    nice -n 16 "./$test"
done
```

