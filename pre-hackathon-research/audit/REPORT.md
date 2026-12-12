# Starcream | Final pre-event audit

**12 December 2026 · 05:50 GMT** · [Kickoff Quickstart](../../KICKOFF_QUICKSTART.md) · [Input ledger](../DECLARED_INPUTS.md) · [Research index](../README.md) · [Specification](../../STARCREAM_HACKATHON_SPEC.md)

**Ready for kickoff.** All checks listed below passed. Use only the two declared research records for the six initial trials. The event code and assets remain unbuilt. The owner can choose a game after playing the six trials.

## What passed

| Check | Result |
|---|---|
| [Specification register](../../STARCREAM_HACKATHON_SPEC.md#10-research-records) | All 412 registered files matched their SHA-256 digests. Each appears once. |
| Earlier lists of checksums | 127 entries matched across 8 lists. These entries overlap the register. |
| [Final manifest](SHA256SUMS) | 434 files. Includes the complete research archive, this report, the specification and both versions of the Quickstart. Only the manifest itself is excluded. |
| [Other local inputs](OPEN_INPUTS.sha256) | 34 named files matched. This list is for research verification only. |
| [PSR J0740+6620 input records](../twelfth-round/records/mass-grid.json) | All four public timing archives matched their sizes and both their MD5 and SHA-256 digests. The extractor read literal fields only. |
| Local links | 782 references across 36 Markdown files, including 106 links to named sections. No missing file or section. Web links were outside this check. |
| [Replay results](REPLAYS.tsv) | 118 distinct file outputs matched byte for byte. Six additional objects matched after the recorded JSON serialization. |
| [Kickoff inputs](../KICKOFF_INPUTS.sha256) | Two files, 223,297 bytes. Both digests and the reference from the second file to the first matched. Both guide formats contain both full digests and all six trial names. The [PDF](../../KICKOFF_QUICKSTART.pdf) has one A4 page. |

## Blind data

F410M and S07 stayed sealed during this work. The replay workspace contained only four survey image files. All four came from COSJ100018+022138 in F277W. They were `data.fits`, `noise_map.fits`, `mask_extra_galaxies.fits` and `psf_71x71.fits`. Their digests matched the earlier measurement records and the staged copies.

No audit step listed, opened, hashed or checked the metadata of the held-out files or directories. This statement describes the audit. It cannot establish the access history of other processes. The [blind test protocol](../../STARCREAM_HACKATHON_SPEC.md#6-the-blind-test) still applies.

The [first measurement record](../2026-12-11/lensing-research.json) and the [extended record](../second-round/records/lensing-extended-aperture.json) also cite an older `F277W/psf.fits` file. Both references give the same SHA-256 digest. The audit did not open that alternate file. The replays use the 71 × 71 response.

## What the reviewers checked

Gemini 4 Neon through Antigravity and Claude Opus 5.5 completed the requested reviews. These were internal AI checks. Their input sets and independent tests differed. See the [review limits](../../STARCREAM_HACKATHON_SPEC.md#independent-review-and-its-limits).

- **Tilted profiles.** The [inclined profile proof](../thirteenth-round/records/tilted/INCLINED_PROOF.md) now uses the joint projection limit 7,811,325 in units of 10⁻⁹ where disks are allowed. At a total cap of 32, the error multiplier s must be at least 0.047320 for Sérsic index ≥ 1/3 and axis ratio ≥ 0.90. The result requires the area mean. The proof states the rectangle boundary convention.
- **Missing pixels.** Both reviewers confirmed the [unique minimum of five](../sixteenth-round/records/minimum/PROOF.md) for zero source everywhere under both direct limits. Either rule alone gives the same unique triple. The fits have small margins. The verifier now checks positivity under the larger limit and counts all 16 sampling combinations. A scale of 1 is the search limit for the nominal upper endpoint.
- **Pulsar mass.** The [comparison](../../STARCREAM_HACKATHON_SPEC.md#do-the-released-tables-agree) applies the same cell convention to all three routes. At 2.08 solar masses, the direct and transformed inclination intervals overlap. At least 4.1623859519% of the weight of the companion-mass table cannot match the direct distribution. The cause remains unknown.
- **Stellar limits.** The [radial proof](../fourteenth-round/records/stability/radial-stability.md) bounds the full pressure extension and treats both endpoints of the mode equation. The diffuse limit applies for compactness up to 0.05 under the stated assumptions. Separate [denser-star checks](../fourteenth-round/records/critical/proof.md) use different conditions. Reusing the original 256-bit stellar software tests reproducibility. It does not give a second derivation.

## How to interpret the replay list

The audit used isolated working copies, enabled assertions and single-thread numerical libraries. It used Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1, Astropy 8.0.2 and Apple Clang 21.0.0 on Apple silicon. The [research index](../README.md#records-and-programs) links to the instructions for each group.

- **file** means that a generated result matched the stored bytes. Text comparisons also checked UTF-8 encoding and line endings. For the compressed shifts, the expanded bytes and the gzip stream both matched.
- **member** identifies an object inside [soft-lower.json](../2026-12-11/soft-lower.json). The comparison used sorted keys, compact JSON and one final line feed. Six separate files from the second stellar example matched directly.
- **Other rows** record tests, calculations, source checks and input checks. They do not add to the file count. Round 00 identifies the earlier distance checks. The list retains the final outcome for each check. Two stellar launches initially failed because a temporary wrapper had an import name conflict. Both passed after the wrapper was renamed.
- The fifth-round focus result used its archived patch in a temporary copy. Three optical results were replayed before and after adding range checks. The only changes in the three results were the source digests. The original and corrected numerical fields agree exactly.
- The audit checked the supplied certificates and stored examples. It did not restart exploratory searches, interrupted pilots or observation pipelines. Two recovered pilot sources match their recorded digests. The first round lacks some original generation programs. Those records have digest checks and selected arithmetic checks only. A verified file digest establishes byte identity. It does not establish scientific accuracy or the date of creation.

## Verify the local files

Run these commands from the project root. The first command checks the archive and guides. The second command checks the named research inputs. Neither command searches the survey directories.

```sh
shasum -a 256 -c pre-hackathon-research/audit/SHA256SUMS
shasum -a 256 -c pre-hackathon-research/audit/OPEN_INPUTS.sha256
```

At kickoff follow the [two-file copy instructions](../DECLARED_INPUTS.md#what-to-copy-after-kickoff). Keep the research software and these audit files outside the event build.
