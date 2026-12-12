# Provenance of this folder

This folder is a copy of the Dec 12, 2026 cross-release audit of public posterior grids and tables on Zenodo. `SWEEP_REPORT.md` gives the method and the results.

## Manifests

- `SHA256SUMS.source` is the manifest of the source package, unchanged. All 17 entries match the files in this folder. Run `shasum -a 256 -c SHA256SUMS.source` in this folder to check them.
- `SHA256SUMS` is the manifest of this folder. Run `shasum -a 256 -c SHA256SUMS` in this folder to check it.

No file in this copy is changed. The source package contained no private absolute paths.

## Files not stored here

- `data/` (359 MB) holds the files downloaded from Zenodo and their extracted contents. `sh run_all.sh` downloads them again into `data/<record>/`, checks each file against the MD5 value that Zenodo publishes, and writes `data/<record>/manifest.json` with its SHA-256 value. The tables below list each record and the SHA-256 value of each downloaded file. All 28 values were recomputed from the source files for this copy and agree with the source manifests.
- `scripts/__pycache__/` holds Python bytecode only.

`work/` is kept. Its five JSON files are the intermediate audit results that `scripts/build_summary.py` combines into `sweep_summary.json`. They total 142 kB.

## Zenodo records

The sweep screened 21 records. For 9 records, `run_all.sh` downloads only the metadata (`--meta-only`). Eight of them hold only posterior samples or archives above the 50 MB download limit. Record 25031116 states no licence. `SWEEP_REPORT.md` section 3 gives the reasons.

| Record | DOI | Title | Downloaded files |
|---|---|---|---|
| [3386449](https://zenodo.org/records/3386449) | `10.5281/zenodo.3386449` | A NICER View of PSR J0030+0451: Nested Samples for Millisecond Pulsar Parameter Estimation | metadata only |
| [3473466](https://zenodo.org/records/3473466) | `10.5281/zenodo.3473466` | NICER PSR J0030+0451 Illinois-Maryland MCMC Samples | 1 |
| [4670689](https://zenodo.org/records/4670689) | `10.5281/zenodo.4670689` | NICER PSR J0740+6620 Illinois-Maryland MCMC Samples | metadata only |
| [4697625](https://zenodo.org/records/4697625) | `10.5281/zenodo.4697625` | A NICER View of the Massive Pulsar PSR J0740+6620 Informed by Radio Timing and XMM-Newton Spectroscopy: Nested Samples for Millisecond Pulsar Parameter Estimation | metadata only |
| [4773599](https://zenodo.org/records/4773599) | `10.5281/zenodo.4773599` | Refined Mass and Geometric Measurements of the High-Mass PSR J0740+6620: Probability Density Functions and their Credible Intervals | 9 |
| [5555376](https://zenodo.org/records/5555376) | `10.5281/zenodo.5555376` | Impact of the PSR J0740+6620 radius constraint on the properties of high-density matter:  Selected quantiles of microscopic and macroscopic variables from NSEOS inference | 1 |
| [6827537](https://zenodo.org/records/6827537) | `10.5281/zenodo.6827537` | The Radius of PSR J0740+6620 from NICER with NICER Background Estimates | metadata only |
| [8239000](https://zenodo.org/records/8239000) | `10.5281/zenodo.8239000` | An updated mass-radius analysis of the 2017-2018 NICER data set of PSR J0030+0451 | metadata only |
| [10215109](https://zenodo.org/records/10215109) | `10.5281/zenodo.10215109` | Updated NICER PSR J0740+6620 Illinois-Maryland MCMC Samples | metadata only |
| [10519423](https://zenodo.org/records/10519423) | `10.3847/2041-8213/abd401` | KDE Representations of the Gravitational Wave Background Free Spectra Present in the NANOGrav 12.5-Year Dataset | 1 |
| [10519473](https://zenodo.org/records/10519473) | `10.5281/zenodo.10519473` | Data and Software for: 'The Radius of the High-mass Pulsar PSR J0740+6620 with 3.6 yr of NICER Data' | 2 |
| [11254021](https://zenodo.org/records/11254021) | `10.5281/zenodo.11254021` | The population of merging compact binaries inferred using gravitational waves through GWTC-3 - Data release | 3 |
| [17380576](https://zenodo.org/records/17380576) | `10.5281/zenodo.17380576` | Data and Reproduction package for: "A NICER view of the 1.4 solar-mass edge-on pulsar PSR J0614-3329" | 2 |
| [17833896](https://zenodo.org/records/17833896) | `10.5281/zenodo.17833896` | NICER PSR J0437-4715 MCMC Samples and Data | metadata only |
| [18996933](https://zenodo.org/records/18996933) | `10.5281/zenodo.18996933` | Data and Software for "Bayesian Inferences on the Twin-Star Scenario from NICER Pulsars" | 2 |
| [20271881](https://zenodo.org/records/20271881) | `10.5281/zenodo.20271881` | Dataset for "A NICER View of PSR J0030+0451: Updated Constraints from Six Years of NICER Observations" | metadata only |
| [21844115](https://zenodo.org/records/21844115) | `10.5281/zenodo.21844115` | KDE Representations of the Gravitational Wave Background Free Spectra Present in the NANOGrav 15-Year Dataset | 1 |
| [22131748](https://zenodo.org/records/22131748) | `10.5281/zenodo.22131748` | NICER PSR J0614-3329 MCMC Samples | 2 |
| [22163155](https://zenodo.org/records/22163155) | `10.5281/zenodo.22163155` | Data and Reproduction package for: "A NICER view of PSR J1614−2230: a massive and compact millisecond pulsar" | 2 |
| [23041300](https://zenodo.org/records/23041300) | `10.5281/zenodo.23041300` | Data products for: "A nicer multi-wavelength view of PSR J0437-4715: Radius measurements with far-ultraviolet to hard X-ray pulse profile modeling" | 2 |
| [25031116](https://zenodo.org/records/25031116) | `10.5281/zenodo.25031116` | PSR J0740+6620: mass–radius posterior samples from joint X-ray and radio polarization and matched X-ray-only fits | metadata only |

## Downloaded files

| Record | File | Size (bytes) | SHA-256 |
|---|---|---:|---|
| 3473466 | `J0030_2spot_RM.txt` | 20000305 | `747a5cb77be8ea55da5eedf3ff41daa501d1fac426f3fd3d41e6d11088ac9dd2` |
| 4773599 | `README` | 2929 | `43a0913a01d669d703c3016c1f236c4d4b6bc2693e296e0f8122eeeb8e94b51a` |
| 4773599 | `gridPDFs.J0740+6620.DMX3.0.npz` | 12034019 | `baaa8b6e37dd43023b155961fdedff32483a9971eaae886e58d407a7f6411fb9` |
| 4773599 | `gridPDFs.J0740+6620.DMX6.5.npz` | 12034019 | `54aaaee04b5215f7171bf7b6d357b0549961dc9d09c6cf9bf700c25e278639e3` |
| 4773599 | `gridPDFs.J0740+6620.DMXhybrid.npz` | 12034019 | `f152d5c58d63aa3fa02def906c25829ca15a65a71127da142367347c9a5dee00` |
| 4773599 | `gridPDFs.J0740+6620.ModelAveraged.npz` | 12033918 | `6dc5570b0da094fb2e193335882f9812b598e67a6479ce5d3a68352f9624608e` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMX3.0.npz` | 12034059 | `ff846fd6775dd2005acdd080b377c7a1d47ef9e5c06122ffc2b1f141717fffcd` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMX6.5.npz` | 12034059 | `987618f24be27b4bc2c93f86b7fe995e96ac2ee464e22acc5c0e1dffdef0c203` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.DMXhybrid.npz` | 12034059 | `ba993b38c932c96525e2fd875f45c3c948d0cdf281377189731cb78db983750a` |
| 4773599 | `gridPDFs.J0740+6620.noGLS.ModelAveraged.npz` | 12033961 | `e3f11ad3bbed29c5b3eecf49715ac98fee5edc39c36abab6d4fbb70d411e309f` |
| 5555376 | `Quantiles.zip` | 1486926 | `b7018f0eccbda73b2fa05737ad8f79733b42b519a5b9857693a52197391275a2` |
| 10519423 | `ng12p5_ceffyl.zip` | 2571468 | `6a6b2a9d28d22005fdec696ae8de6e1576791de0bdb7e66017b9d37e39f72e01` |
| 10519473 | `README.md` | 13062 | `fb6a5d046917d7e909d5857f44894d4c34c5a5fff562a88a84244d8320e617ba` |
| 10519473 | `mr_samples_and_contours.tar.gz` | 40605003 | `1549467c64a8801c39213bd28c89737d087cc5ab7a70da1d8d3a32b2d09185c8` |
| 11254021 | `README.md` | 11143 | `f719f05bc0e0a4a36be3db1c555f60e6096007b9d4ad9e1f7546e0d74c2dc598` |
| 11254021 | `analyses_AdaptiveKDE.tar.gz` | 46052 | `4fe709eec947c51a7726942b82d4f3307369de8c1e7a86cbd09d48e6103d67e4` |
| 11254021 | `analyses_NeutronStarMass.tar.gz` | 1793845 | `3da8a719a82558addda61aa8051ca1a737da628f7a64efbdc8b94f306cfb9c1f` |
| 17380576 | `Headline_Contours_and_Samples.tar.gz` | 3444540 | `1cc3fc5f1aca9dfa8458f08345ba34cfb38c40db29795578a7c9bd18eba77d21` |
| 17380576 | `README.md` | 17371 | `439282fca174cbdeb0df0649c29fde2ac44cdf4d49c069647760565d5f732ec9` |
| 18996933 | `REDAME.md` | 5263 | `b083021efd69bf99506bab4a046721a8c2f1cdcd0548363d42e0c48cf51c8855` |
| 18996933 | `data.zip` | 6157163 | `d1ac10cb6425f2609f97b7cb1ebeee2dcaa18dd617195b37be3f6d21bf92f837` |
| 21844115 | `ceffyl_data.zip` | 2975291 | `9784c9d047f437a138bb8ede41b6a93aa87d530e9557f7225617df4cb82068a5` |
| 22131748 | `contour68_mr.txt` | 3911 | `87ad08df27b28a689d15e473199eb955f7f0dcb901136890c6ce7df2345ac66d` |
| 22131748 | `contour95_mr.txt` | 6411 | `7bb873e0bad755ce6e5d48338e7b0b120b17e8c7ed07e881710dd79823f0cdde` |
| 22163155 | `MR_samples_and_contours_J1614.tar.gz` | 8607756 | `56793dbeab28c73b649a383cd98377d538d08ef84f4e7702c2a933c9c4972fcd` |
| 22163155 | `README.md` | 1402 | `5141fcd59b339cdd4905d80a8a815f285037ad368888a73a85a2c3611073f6d7` |
| 23041300 | `J0437_MR_headline_samples_and_contours.tar.gz` | 2465854 | `f36807322cbc311b6320787c529d45d33cae9e0fb1a17ce58e9247a103dcad21` |
| 23041300 | `README.md` | 2839 | `d0fbd5e4ec1793a7a0e08239e417c4867bca877816c72e85f6691f03c5714645` |
