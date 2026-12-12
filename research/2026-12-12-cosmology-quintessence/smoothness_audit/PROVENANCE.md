# Provenance of this folder

This folder is a copy of the Dec 12, 2026 smoothness audit by Claude Opus 5.5. It asks how much of the extremal canonical-field improvement over ΛCDM in `../OPUS_AUDIT.md` stays when the scalar potential must be smooth. `SMOOTH_REPORT.md` gives the method and the results.

## Manifest

`SHA256SUMS` is the manifest of this folder. Run `shasum -a 256 -c SHA256SUMS` in this folder to check it.

## Inputs

The scripts read two sets of inputs:

- The dossier files in the parent folder: `../inputs.json`, `../grid.json`, `../provenance/Planck.md` and `../certificates/<data>.json`. These files are identical to the files that the audit used.
- The public cosmology inputs (DESI DR2, Planck compression, Pantheon+, DES-Dovekie, Union3.1). They are not stored here. Set `COSMO_DATA_DIR` to the folder that holds them. `../inputs.json` pins the SHA-256 value of each input file, and `lik.check_hashes()` checks them.

## Files changed in this copy

The changes remove private absolute paths. They change no number, no logic and no result.

- `lik.py` reads the cosmology inputs from `COSMO_DATA_DIR` (default `cosmology`) and finds the dossier files in its parent folder.
- `run_kg_all.sh`, `run_kg_rest.sh` and `run_width_all.sh` use `PY` from the environment (default `python3`).
- `SMOOTH_REPORT.md` gives repository-relative commands. The `runs/` row of its file table no longer lists logs.

| File | SHA-256 of source | SHA-256 in this folder |
|---|---|---|
| `lik.py` | `b727be8a9c595f14f38d44ed42efd4a93223df7e684e1f78f67278b707bc1e5d` | `f1a85bf2e91c3c1b2167301c8dca327a2a50db355cadf8aa08f098787dc5bba2` |
| `run_kg_all.sh` | `cb017d8d2186fe52edc25b010f250c23089fc09aa1349d5573ccae9e4cb97221` | `d0e088c057f0130300d320283eafcb3fd79306ac7f36bd3536b035a79fb93a79` |
| `run_kg_rest.sh` | `094ace3b8523e31d0ee12d848f41609c35cbaad0f2ec9f9062658a6b0d3c43fb` | `4832f872b7c06bf5a53249c7dc77732306e40ba8f8112c946cfe43398103f789` |
| `run_width_all.sh` | `63efbb68886c3b0996d31600bee682fd2b09bd5cc92bb5f0a26f47a659613c29` | `80f6b17b410a4a9d3e715ef0f1c58029071b8bcc1964827f947cd07ada4b0503` |
| `SMOOTH_REPORT.md` | `e01955ac20b9f27f6adf01f2047a7aac22ad14516c46dd69f85e5dd54f0d178c` | `47e7bcb555a3e9c3d3814b5703990283966d4a7cbd0de7089298c1cf0113473f` |

All other files are byte-identical to the source.

## Files not stored here

- `runs/*.log` and `runs/batch2.done` are run logs and a job marker. The scripts write them again on each run.
- `__pycache__/` holds Python bytecode only.
