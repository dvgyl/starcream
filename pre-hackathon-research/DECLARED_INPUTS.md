# Declared inputs for Starcream

[Kickoff Quickstart](../KICKOFF_QUICKSTART.md) · [Full specification](../STARCREAM_HACKATHON_SPEC.md) · [Archive index](README.md)

**Prepared before kickoff on 12 December 2026.** This is the proposed declaration for the six first trials. The event history must record what the team actually uses. The plan imports two data files, no prior code and no prior game assets. Keep all six game choices open.

## What to copy after kickoff

Create an empty local input folder outside the research folder and the public repository. Copy these two files individually, without changing their names or contents. They total 223,297 bytes. Both are UTF-8 JSON research records from Starcream, dated 11 December 2026.

| Source in this archive | Bytes | Local use in trial A |
|---|---:|---|
| [2026-12-11/lensing-research.json](2026-12-11/lensing-research.json) | 205,049 | Geometry, detector intervals, error limits, proof for 26 nodes and two fitted scenes |
| [2026-12-11/lensing-localization.json](2026-12-11/lensing-localization.json) | 18,248 | Proof for the three covered source nodes in the 28-node frame |

Use the following SHA-256 digests. A digest identifies the original bytes. It does not establish a creation date or grant permission to redistribute data.

```text
e90fbb7d50dc5769e8074258db54202ce30d89949b1c4e63ea242961e7d31f3d  lensing-research.json
add96b8ac925c09f6a6c18942c5eb91502618fb31ee6808411ee6fb8bc01e111  lensing-localization.json
```

From the new input folder, run this check on the research Mac. It reads the [two-line checksum list](KICKOFF_INPUTS.sha256) in place. It does not copy it.

```sh
shasum -a 256 -c /Users/devg/Documents/Starcream/pre-hackathon-research/KICKOFF_INPUTS.sha256
```

Require two `OK` results. The second file's `reference_sha256` must equal the first digest. If either check fails, withhold the lens verdict. Do not use a recursive copy. Do not ship a dependency on this local path.

## Origin, transformations and credit

- **Source.** The [COSMOS-Web Lens Survey](https://github.com/Jammy2211/COWLS_COSMOS_Web_Lens_Survey) supplies the James Webb Space Telescope observation COSJ100018+022138 in filter F277W. See the [survey study](https://academic.oup.com/mnrasl/article/544/1/L8/8255611). Credit the survey team and the telescope data providers under their terms.
- **Derived records.** The Starcream project used pre-event software to select pixels, form differences, bound measurement errors, integrate rays and check weighted inequalities. It also stored examples that satisfy the model. These results predate the event. The two copies are unchanged. No raw images or executable checker accompany them.
- **Use and rights.** Keep these files local until the terms for each public use are clear. The project has not assigned a new licence to the survey data. Record the relevant source revision, credits and licence before distributing any permitted extract. Keep the parent digest, output digest, units, column order and extraction method with the extract.
- **Design.** Declare the pre-event specification, mathematical methods, trial names, teaching values and paper examples from [section 2](../STARCREAM_HACKATHON_SPEC.md#2-the-game), dated 11–12 December 2026. B–F use only those teaching values for their first rounds. They require no data files.
- **Assistance.** Credit the project owner and disclose Codex with GPT-6.3 Astra and research subagents for research, calculations and planning. Gemini 4 Neon through Antigravity and Claude Opus 5.5 reviewed selected claims. Claude Fable 5.2 provided interim feedback. These checks had different scopes. See [review limits](../STARCREAM_HACKATHON_SPEC.md#independent-review-and-its-limits).
- **Prior code and assets.** No earlier code, art, sound, build files, datasets or programs enter the first trial build apart from the two declared result files. Do not import the installed Starcream package. Record any subsequent reuse before it occurs, including any earlier program run offline to produce event results.

## How to read the first trial

Apply the [original four-ray stress test](../STARCREAM_HACKATHON_SPEC.md#freeze-the-comparison). Use b from 1.19975 to 1.20025 arcsec and γ₁ from −0.1785 to −0.1775. Hold the remaining geometry fixed. Set the systematic multiplier to 1 and the joint amplitude cap to 32. The sky level is free. This is a model sensitivity test at about three times the published lens scale.

| Player state | Record, with zero-based indices | Decision from the earlier analysis |
|---|---|---|
| 26 nodes per side | `capped_exclusions[2]` in the first file | A positive gap of 0.040106117 excludes all permitted scenes. The original 140 rows and eight differences also constrain the larger mask. |
| 28 nodes per side | `dense.results[4]` | The stored scene fits 588 pixels and eight differences. One token suffices. |
| 30 nodes per side | `dense.results[3]` | The stored scene fits the same measurements. It costs two tokens. |
| 28 with rows 9–11 in column 27 covered | `additional_projections[0]` in the second file | A gap of 0.036813920 excludes every permitted scene with all three nodes dark. |

Use the records' integer scales. A replay of stored bounds depends on those bounds. It does not independently recompute the optical model. Label that scope on screen. An untested change must clear the verdict. A failed example alone cannot exclude all scenes.

## First commit and later additions

Record the kickoff phrase, its time, the action it changes and the corresponding scientific test. Declare prior work in the first commit. For each subsequent dependency, input, tool, generated asset or previous program, record the following fields before use.

| Item and purpose | Author or tool | Date and event status | Source, version or revision | Licence and credit | SHA-256 or lockfile entry | Changes and output |
|---|---|---|---|---|---|---|
| Enter the actual item | Who made it | Prior or event | Exact identifier | Terms checked | Identity | What changed |

Use a fresh repository, dependencies and build after kickoff. Declare the actual versions of Three.js, TypeScript, Vite and other tools if used. Keep the first trial data separate from later experiments. A later observation or research result needs its own entry.

**Blind data.** Keep F410M and S07 sealed. No trial, preview, cache, build step or release needs either dataset. Follow [section 6](../STARCREAM_HACKATHON_SPEC.md#6-the-blind-test) before any separately authorized reveal.
