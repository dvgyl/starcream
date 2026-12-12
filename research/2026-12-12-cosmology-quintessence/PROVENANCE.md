# Provenance of this folder

This folder is a copy of the Dec 12, 2026 canonical-quintessence dossier (author: GPT 6.3 Astra). `OPUS_AUDIT.md` is the independent audit by Claude Opus 5.5.

## Manifests

- `SHA256SUMS.source` is the author's manifest, unchanged. It is the audited record.
- `SHA256SUMS` is the manifest of this folder. Run `shasum -a 256 -c SHA256SUMS` in this folder to check it.

## Files changed in this copy

The changes remove private absolute paths. They change no number, no logic and no result.

- `REPORT.md` uses `cd research/2026-12-12-cosmology-quintessence` and `py=python3`.
- `OPUS_AUDIT.md` names the interpreter without its path. The source manifest does not include `OPUS_AUDIT.md`.

| File | SHA-256 in source manifest | SHA-256 in this folder |
|---|---|---|
| `REPORT.md` | `cf9bbaecb5477f8fc36a1de2fd5467e089c02334c6b80945c3f173fd2c0e69b4` | `aebf7e0ef64526645fd030eff7c125d1b7a9ffd0546237c4fc31843b0e35509e` |

## Files not stored here

- `research.zip` (0.9 MB) is a packed copy of the same dossier.
- `vendor/` (58 MB) holds local builds of CAMB 2.0.5, python-flint 0.9.0, SymPy and mpmath. Install them from PyPI. `requirements.txt` gives the versions.
- `scratch/` (59 MB) holds intermediate fits and a package cache. `REPORT.md` section 9 gives the commands that rebuild it.
- The public cosmology inputs (DESI DR2, Planck compression, Pantheon+, DES-Dovekie, Union3.1) are not stored here. `inputs.json` pins the SHA-256 value of each input file. The scripts read them from `../Starcream/datasets/cosmology`.
