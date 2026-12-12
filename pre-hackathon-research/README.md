# Starcream research archive

[Kickoff Quickstart](../KICKOFF_QUICKSTART.pdf) · [Declared inputs](DECLARED_INPUTS.md) · [Specification](../STARCREAM_HACKATHON_SPEC.md) · [Final audit](audit/REPORT.md)

**This folder contains pre-event work.** Keep it separate from the event repository. The [two-file list](KICKOFF_INPUTS.sha256) names the only inputs for the six first trials. Copy those two files individually after kickoff. Leave all source files here.

## Find a result

| Question | Start here |
|---|---|
| What does the player do? | [Six 3D trials](../STARCREAM_HACKATHON_SPEC.md#first-playable-builds) and [paper answers](../STARCREAM_HACKATHON_SPEC.md#paper-round-solutions) |
| Which files support the lens replay? | [Original fits](2026-12-11/lensing-research.json) and [edge proof](2026-12-11/lensing-localization.json) |
| Do the profile limits apply to the trial? | [Uniform area and four-ray sampling](../STARCREAM_HACKATHON_SPEC.md#circular-and-tilted-galaxies) |
| Why three or five pixels? | [Three](sixteenth-round/records/core/PROOF.md), [five](sixteenth-round/records/minimum/PROOF.md), [differences](sixteenth-round/records/differences/PROOF.md) and [optical changes](sixteenth-round/records/sensitivity/PROOF.md) |
| Which pulsar table should I use? | [Comparison of the timing tables](../STARCREAM_HACKATHON_SPEC.md#do-the-released-tables-agree) |
| Can a star reach the limiting mass? | [Mass threshold](fourteenth-round/records/critical/proof.md) and [radial stability](fourteenth-round/records/stability/radial-stability.md) |
| What stays sealed? | [Blind test protocol](../STARCREAM_HACKATHON_SPEC.md#6-the-blind-test). Leave F410M and S07 out of all trials. |

## Records and programs

The topic links open the corresponding replay instructions and SHA-256 register. The results and programs have separate folders. Their original paths remain in use because many calculations verify earlier files by path and digest.

| Round | Topic and replay instructions | Records | Pre-event software |
|---|---|---|---|
| 01 | [Initial lens, stellar and cosmology results](../STARCREAM_HACKATHON_SPEC.md#first-research-round) | [Results](2026-12-11/) | Results only |
| 02 | [Independent calculations and a larger detector field](../STARCREAM_HACKATHON_SPEC.md#second-research-round-and-software-declaration) | [Results](second-round/records/) | [Programs](second-round/research-only/) |
| 03 | [Optical sampling and finite light](../STARCREAM_HACKATHON_SPEC.md#third-research-round-and-optical-checks) | [Results](third-round/records/) | [Programs](third-round/research-only/) |
| 04 | [Separate optical implementations and wider lens ranges](../STARCREAM_HACKATHON_SPEC.md#fourth-research-round-and-independent-reconstruction) | [Results](fourth-round/records/) | [Programs](fourth-round/research-only/) |
| 05 | [Pixel-area integrals and seven midpoint grids](../STARCREAM_HACKATHON_SPEC.md#fifth-research-round-and-pixel-integrals) | [Results](fifth-round/records/) | [Programs](fifth-round/research-only/) |
| 06 | [Unrestricted light, signed response and source location](../STARCREAM_HACKATHON_SPEC.md#sixth-research-round-and-the-unrestricted-source) | [Results](sixth-round/records/) | [Programs](sixth-round/research-only/) |
| 07 | [Stellar pressure and sound speed](../STARCREAM_HACKATHON_SPEC.md#seventh-research-round-and-stellar-pressure-limits) | [Results](seventh-round/records/) | [Programs](seventh-round/research-only/) |
| 08 | [Changing the source grid origin](../STARCREAM_HACKATHON_SPEC.md#eighth-research-round-and-grid-displacement) | [Results](eighth-round/records/) | [Programs](eighth-round/research-only/) |
| 09 | [Unreliable pixels and direct error limits](../STARCREAM_HACKATHON_SPEC.md#ninth-research-round-and-unreliable-detector-pixels) | [Results](ninth-round/records/) | [Programs](ninth-round/research-only/) |
| 10 | [Sources with no common grid](../STARCREAM_HACKATHON_SPEC.md#tenth-research-round-and-sources-without-a-common-grid) | [Results](tenth-round/records/) | [Programs](tenth-round/research-only/) |
| 11 | [Interrupted searches, retained as history only](../STARCREAM_HACKATHON_SPEC.md#eleventh-research-round-and-preliminary-searches) | [Results](eleventh-round/records/) | [Programs](eleventh-round/research-only/) |
| 12 | [PSR J0740+6620 timing tables](../STARCREAM_HACKATHON_SPEC.md#twelfth-research-round-and-pulsar-timing) | [Results](twelfth-round/records/) | [Programs](twelfth-round/research-only/) |
| 13 | [Circular and tilted galaxy profiles](../STARCREAM_HACKATHON_SPEC.md#thirteenth-research-round-and-inclined-profiles) | [Results](thirteenth-round/records/) | [Programs](thirteenth-round/research-only/) |
| 14 | [Diffuse stars, denser stars and radial stability](../STARCREAM_HACKATHON_SPEC.md#fourteenth-research-round-and-stellar-compactness) | [Results](fourteenth-round/records/) | [Programs](fourteenth-round/research-only/) |
| 15 | [Cosmological distance averages](../STARCREAM_HACKATHON_SPEC.md#fifteenth-research-round-and-redshift-averages) | [Results](fifteenth-round/records/) | [Programs](fifteenth-round/research-only/) |
| 16 | [Unique deletion sets, shared shifts and optical sensitivity](../STARCREAM_HACKATHON_SPEC.md#sixteenth-research-round-and-missing-pixels) | [Results](sixteenth-round/records/) | [Programs](sixteenth-round/research-only/) |

### Earlier material

The two `astra_v*.md` notes and the three Python files at this level predate the round registers. The [older distance proofs](desi_continuous_proof/) include their own verification program. Retain these files for provenance. Use the current specification for the event.

### How to verify a copy

Read the [audit report](audit/REPORT.md) for the scope of each test. The [replay list](audit/REPLAYS.tsv) records individual outcomes. The [archive manifest](audit/SHA256SUMS) covers the research files and kickoff documents. From the project root run `shasum -a 256 -c pre-hackathon-research/audit/SHA256SUMS`. This checks file identities. A scientific replay also needs the named public inputs, the specified model and the arithmetic checks.

Use a fresh temporary folder for any permitted replay. Some checks require that the contents of matching records and program folders share a temporary directory. Others require the original split layout. Follow the instructions for that group. Never run a search or build inside this archive. Keep the blinded data outside every replay folder.
