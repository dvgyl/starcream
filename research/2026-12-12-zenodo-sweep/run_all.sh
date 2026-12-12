#!/bin/sh
# Reproduce the sweep from the repository root. Needs python3 with numpy.
# Downloads go to data/<record>/; each archive is extracted into data/<record>/x/.
set -eu
PY="${PY:-python3}"
F() { "$PY" -I scripts/fetch.py data "$@"; }

F 4773599 README gridPDFs.J0740+6620.DMX3.0.npz gridPDFs.J0740+6620.DMX6.5.npz \
  gridPDFs.J0740+6620.DMXhybrid.npz gridPDFs.J0740+6620.ModelAveraged.npz \
  gridPDFs.J0740+6620.noGLS.DMX3.0.npz gridPDFs.J0740+6620.noGLS.DMX6.5.npz \
  gridPDFs.J0740+6620.noGLS.DMXhybrid.npz gridPDFs.J0740+6620.noGLS.ModelAveraged.npz
F 22163155 MR_samples_and_contours_J1614.tar.gz README.md
F 23041300 J0437_MR_headline_samples_and_contours.tar.gz README.md
F 17380576 Headline_Contours_and_Samples.tar.gz README.md
F 10519473 mr_samples_and_contours.tar.gz README.md
F 22131748 contour68_mr.txt contour95_mr.txt
F 3473466 J0030_2spot_RM.txt
F 5555376 Quantiles.zip
F 18996933 data.zip REDAME.md
F 21844115 ceffyl_data.zip
F 10519423 ng12p5_ceffyl.zip
F 11254021 analyses_NeutronStarMass.tar.gz analyses_AdaptiveKDE.tar.gz README.md
for id in 3386449 4697625 6827537 8239000 4670689 10215109 17833896 20271881 25031116; do F "$id" --meta-only; done

x() { mkdir -p "data/$1/x"; }
x 22163155; tar -xzf data/22163155/MR_samples_and_contours_J1614.tar.gz -C data/22163155/x
x 23041300; tar -xzf data/23041300/J0437_MR_headline_samples_and_contours.tar.gz -C data/23041300/x
x 17380576; tar -xzf data/17380576/Headline_Contours_and_Samples.tar.gz -C data/17380576/x
x 10519473; tar -xzf data/10519473/mr_samples_and_contours.tar.gz -C data/10519473/x
x 11254021; tar -xzf data/11254021/analyses_NeutronStarMass.tar.gz -C data/11254021/x
tar -xzf data/11254021/analyses_AdaptiveKDE.tar.gz -C data/11254021/x
x 5555376; (cd data/5555376/x && unzip -oq ../Quantiles.zip)
x 18996933; (cd data/18996933/x && unzip -oq ../data.zip)
x 21844115; (cd data/21844115/x && unzip -oq ../ceffyl_data.zip)
x 10519423; (cd data/10519423/x && unzip -oq ../ng12p5_ceffyl.zip)

mkdir -p work
"$PY" -I scripts/audit_fonseca.py data/4773599 work/fonseca_results.json
"$PY" -I scripts/mechanism_fonseca.py data/4773599 work/fonseca_mechanism.json
"$PY" -I scripts/verify_findings.py data/4773599 work/fonseca_results.json work/verify_results.json
"$PY" -I scripts/audit_samples_contours.py data work/nicer_results.json
"$PY" -I scripts/audit_tables.py data work/tables_results.json
"$PY" -I scripts/build_summary.py data work sweep_summary.json
