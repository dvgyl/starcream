# Provenance of this folder

This folder is a copy of the Dec 12, 2026 pulsar and dense-matter dossier (author: GPT 6.3 Astra). `OPUS_AUDIT.md` is the independent audit by Claude Opus 5.5.

## Manifests

- `SHA256SUMS.source` is the author's manifest, unchanged. It is the audited record.
- `SHA256SUMS` is the manifest of this folder. Run `shasum -a 256 -c SHA256SUMS` in this folder to check it.

## Files changed in this copy

The changes remove private absolute paths. They change no number, no logic and no result.

- The three scripts find the Starcream root with `Path(__file__).resolve().parents[2]`. That path is the root of this repository. The input files there have the same SHA-256 values as the source workspace: `starcream/qcd/hebeler.csv` (`a4ea73e7…`), `experiments/attack_qcd_phase_boundary/inputs/eft_low.dat` (`99a394e2…`) and `eft_high.dat` (`d1ff4a28…`).
- `REPORT.md` uses `cd research/2026-12-12-pulsar-qcd` and `PY=python3`.
- `OPUS_AUDIT.md` names the interpreter and the source workspace without their paths. The source manifest does not include `OPUS_AUDIT.md`.

| File | SHA-256 in source manifest | SHA-256 in this folder |
|---|---|---|
| `REPORT.md` | `e217159e7f12f045afda498d18409c404b8d66fa1d2be474b85d1604ae9b92b5` | `50fb5037b91b83fdb4d03595c270b37fdd5abce546c19fe717ed62110dbad459` |
| `numerical_witness.py` | `b928965bae62c2daaadba265252773493836ba15b37c99f980695de8a10d25fe` | `518b05d8a3afdc63473b8b278ee4e5a38508659703c61ded7f7f5b0d0d89c1c8` |
| `stellar.py` | `8cf2b3f5f276ccd3daea3f5d2199fa5c137f6f4813e8deb7fca56d93892d6ca0` | `bc2ae69a1b9a910523a8673d6fb6243bd483fd78a5e991202e8b04dde5b3ad7a` |
| `verify_star.py` | `d972c10b0460fab4090775011b0d0c26d640a39b9acd5761f19ab6ddbb4b9a6e` | `a68bd4803a665d0d24f61bea7c1270941d67f2b559921cc2ad898d6e642a18d0` |

## Raw Zenodo archives (not stored here)

The four `.npz` archives are 12 MB each, so this repository does not store them. They are the public PDF grids of Fonseca et al. (2021), Zenodo record 4773599, licence CC BY 4.0. `fetch.py` downloads them into `downloads/` and checks each SHA-256 value. `downloads/README` is the Zenodo README.

| File | URL | SHA-256 |
|---|---|---|
| `gridPDFs.J0740+6620.ModelAveraged.npz` | https://zenodo.org/records/4773599/files/gridPDFs.J0740+6620.ModelAveraged.npz | `6dc5570b0da094fb2e193335882f9812b598e67a6479ce5d3a68352f9624608e` |
| `gridPDFs.J0740+6620.DMX3.0.npz` | https://zenodo.org/records/4773599/files/gridPDFs.J0740+6620.DMX3.0.npz | `baaa8b6e37dd43023b155961fdedff32483a9971eaae886e58d407a7f6411fb9` |
| `gridPDFs.J0740+6620.DMX6.5.npz` | https://zenodo.org/records/4773599/files/gridPDFs.J0740+6620.DMX6.5.npz | `54aaaee04b5215f7171bf7b6d357b0549961dc9d09c6cf9bf700c25e278639e3` |
| `gridPDFs.J0740+6620.DMXhybrid.npz` | https://zenodo.org/records/4773599/files/gridPDFs.J0740+6620.DMXhybrid.npz | `f152d5c58d63aa3fa02def906c25829ca15a65a71127da142367347c9a5dee00` |

The archives store pickled objects. Do not load them with `allow_pickle=True` from an untrusted copy. The audit reads them through the pickle opcode stream and constructs no object.
