# Starcream · After the Headlines — Final Post-Kickoff Specification (Blind Spot 2026)

> **Event Status:** **LOCKED FINAL BUILD SPECIFICATION** (`2026-12-12 18:01 UTC`). Integrates all 16 pre-event research rounds, Dec 10 suites, `astra_v12.md`, live Blind Spot 2026 kickoff slides, GPT 6.3 Astra technical architecture, Claude Opus 5.5 judging & honesty audit, Claude Fable 5.2 single-round narrative/UX review, and the final verification pass by GPT 6.3 Astra + Gemini 4 Neon.  
> **Key Phrase (verbatim, dropped `2026-12-12 17:17 UTC`):** **`After the headlines.`** — *"Build for a problem that left the news but never got solved. Your project has to connect to it."*  
> **Official Window:** **Saturday 12 December 2026, 18:00 UTC → Sunday 13 December 2026, 18:00 UTC (1:00 PM ET / 06:00 AoE)** — hard cutoff, no extensions. Submission target: **17:00 UTC**. IP retained by team.  
> **Supersedes:** [STARCREAM_MASTER_PLAN.md](STARCREAM_MASTER_PLAN.md) (**SUPERSEDED** — do not use its obsolete `F410M`/`S07` unseal plan, stale numbers, or probability claims) and the 6-game trial sprint in [STARCREAM_HACKATHON_SPEC.md](STARCREAM_HACKATHON_SPEC.md).  
> **Immutable Pre-Event Archive:** Zero files covered by [pre-hackathon-research/audit/SHA256SUMS](pre-hackathon-research/audit/SHA256SUMS) (`sha256: bbf5b2db1882996428a2e517b1c3a78151c7ee423984c6c78477430df82ab75a`, including `STARCREAM_HACKATHON_SPEC.md` `5ce11f48...`) have been modified. **`PRIMER F410M` and `S07/COSJ100041+022807` remain strictly sealed for the entire event.**

---

## 0. Executive Decisions (One Screen)

| Decision | Locked Choice |
|---|---|
| **Official Blind Spot Category** | **Research infrastructure** (*data cleaning, replication tracking, shared benchmarks*) + **Bad defaults at scale** (*small flaws, huge reach, cheap fixes*). |
| **Opening Hook (Inverted *Nature* Headline → Immediate Payoff)** | ***"More than 70% of researchers have tried and failed to reproduce another scientist's experiments."*** (*Nature*, May 2016, `doi:10.1038/533452a`). The story left the news. The problem stayed: a published number still comes with no check that a reader can run. **So we built one** — and on the May 2021 follow-up data release (`Zenodo 4773599`) for the pulsar in the 2019 *"Most Massive Neutron Star Ever Detected"* press release (Green Bank Observatory), two official tables for the same mass disagree by **at least 4.16%** across the full grid. |
| **Product Architecture** | **One focused browser proof-checker** with **no mode tabs** (Investigate is the main screen, Verify is an expandable drawer, Download proof is a button) across **3 real-data Case Files + 1 Reusable Tool**:<br>1. **Case 1 (Lead, Tier 1):** `PSR J0740+6620` public Zenodo tables (`≥ 4.16%` full-grid mismatch, `≥ 3.91%` at `2.08 M☉` after cell movement, + event-new timing-model re-weighting proof `≥ 3.30 pp`).<br>2. **Tool (`Check Your Own Tables`, Tier 1 — built BEFORE Case 2):** Local browser-side exact-integer comparator for any two 1D distributions + `Load an example` with two `pdf_M1` model columns (or derived joint marginal) and one real, openly licensed non-astronomy dataset.<br>3. **Case 2 (Tier 1, 2D product):** Real JWST `COSJ100018+022138` stress test (`588` measured pixel intervals rendered with unmeasured positions masked; `26 ✕ → 28 ✓ → cover 3 edge cells ✕`).<br>4. **Case 3 (Tier 2 light card, Honesty centerpiece):** Our own DESI+Pantheon+ cosmology bound (`Δχ² ≈ 14.71` → `19.03` or `2.97` under one assumed survey response on six transverse predictions). |
| **Primary Event-New Scientific Result** | **Timing-Model Re-Weighting Proof on `PSR J0740+6620` (`2.08 M☉`):** Proves in fresh TypeScript `BigInt` + independent fresh Python `Fraction` that **no shared weighting** of the three timing models (`DMX3.0`, `DMX6.5`, `DMXhybrid`) closes the `pdf2D_M2M1` vs `pdf_M1` gap at `2.08 M☉` (**at least `3.3013038340` percentage points** remain), and in the proof drawer exposes the exact unequal-weight divergence threshold `d < 33013038340 / 155860612543 ≈ 21.18%` with an attainable endpoint relaxation example. |
| **Cut Now (Zero Bloat)** | Cut simulated mini-games **C** (Echo Pilot), **F** (Thread the Fold), toy **D**, toy **E**, nuclear-EOS context expander in Case 1, Case Files 4 & 5 from MVP, Lens Experiment 1 from MVP, and Three.js 3D from the mandatory critical path (allocate that window to unfinished mandatory tests; add 3D only after every mandatory test passes). |
| **Clean-Room & Submission Limits** | Fresh public GitHub repo created **outside `/Users/devg/Documents/Starcream`**, full history after authorized start (`17:17 UTC` phrase drop recorded; never backdated). Zero prior code/sandbox copied. Explicit 5-file Tier 1 (+ 3-file Tier 2) allowlist — **do not copy pre-event records until organizer permission arrives**; if permission is pending or absent, start the fresh public Zenodo `.npz` extraction path immediately. Hard **`< 120 s` video** (`~112 s` target, 230 spoken words, verify final recording with `ffprobe`), **`≤ 2`-sentence** phrase link, **`≤ 2,000`-char** ASCII description. |

---

## 1. Strategic Positioning: Impact, Neglectedness & Blind Spot Rubric

### 1.1 The Gate Question & `01 Importance` (Weighted Most Heavily)

Blind Spot 2026 scores **01 Importance** (weighted most heavily), **02 Neglectedness**, **03 Build**, **04 Honesty**, and Tiebreak (*"Would this exist if you hadn't built it?"*). Do not compete against humanitarian crises on direct harm, and never make unsupported claims about "billions misdirected" or untested domains. Anchor directly in the organizers' own categories — **Research infrastructure** (*data cleaning, replication tracking, shared benchmarks*) and **Bad defaults at scale** (*small flaws, huge reach, cheap fixes*):

1. **The problem that left the news unsolved.** In May 2016, *Nature* (`doi:10.1038/533452a`, Monya Baker, *"1,500 scientists lift the lid on reproducibility"*) reported that **more than 70% of researchers have tried and failed to reproduce another scientist's experiments**, and more than half failed to reproduce their own. In November 2022, Breznau et al. (*PNAS*, 73 teams / 161 researchers on one dataset) exposed a *"hidden universe of uncertainty"* from silent modeling choices. Ten years later, a published number still arrives with no check that a reader can run; repeating the original pipeline takes months of work, so routine independent re-checking remains rare.
2. **Automated checks uncover latent errors at scale.** [statcheck](https://link.springer.com/article/10.3758/s13428-015-0664-2) (Nuijten et al. 2016, *Behavior Research Methods*) is a free tool that checks printed p-values against reported test statistics across more than **250,000 p-values** in eight psychology journals: **49.6% of 16,695 papers** with extracted significance tests contained at least one inconsistency, and in **12.9%** an inconsistency could have changed the statistical decision.
3. **The missing equivalent.** In our documented kickoff search, we found no comparable zero-setup browser tool for **exact closed-cell consistency checks on released probability tables**, or for pairing a real observation with a live proof flip under one hidden modeling default.
4. **Our three concrete audits show the defect class is real:**
   - **A public data archive disagrees with itself:** In the May 2021 public Zenodo release (`record 4773599`, CC BY 4.0, Fonseca et al. 2021) for pulsar `PSR J0740+6620`, two released tables for the same mass (`pdf_M1` vs `pdf2D_M2M1`) cannot be matched: **at least `4.1623859519%`** of probability weight disagrees across the full grid (and **at least `3.9188599449` percentage points** at the `2.08 M☉` threshold), even if every value moves anywhere inside its closed midpoint cell. Cause unknown. We found no public report of this mismatch.
   - **One hidden modeling boundary flips a verdict:** On 588 measured James Webb Space Telescope pixels (`COSJ100018+022138`, F277W, stress-test scale), adding one border to the source model grid (`26×26 → 28×28`) turns an exact exclusion of all permitted galaxies (`gap 0.040106117`) into a verified fit — alongside [Ephremidze et al. (2025)](https://arxiv.org/abs/2502.18571), where a claimed `~10¹⁰ M☉` dark-matter substructure candidate vanished when the source model changed, ahead of [Euclid DR1's 15,072 high-confidence strong-lens candidates](https://arxiv.org/abs/2611.15883) (which separately reports 9,010 possible candidates).
   - **Our own headline flips dramatically under one default:** Auditing our own DESI DR2 + Pantheon+SH0ES cosmic-ruler bound (`Δχ² ≈ 14.71` for `r_d ≥ 145 Mpc`), changing only the assumed redshift-bin survey response on six transverse predictions over `±0.04` moves the exact same dataset to **`19.03`** (fixed uniform average) or **`2.97`** (adjustable weights — a `4.95×` drop from `14.71` and a `6.40×` span between `19.03` and `2.97`).
5. **The honest limit.** We have three audited cases in one field, so we do not know the base rate across science. A free browser-runnable checker (`Check Your Own Tables`) lets researchers begin measuring that rate on their own releases.

**Gate Answer (1 sentence):**
> *"If each published number came with a small proof that any reader can run in a browser, defects such as mismatched tables and hidden defaults would show before other researchers build on them."*

### 1.2 Verified Citations & Press Anchors (Fact-Checked)

| Anchor | Verified Source, Exact Title & Date | Verified Verbatim Quote / Fact | Honest Scope |
|---|---|---|---|
| **Primary Opener** | ***Nature*** (May 2016, Vol. 533, pp. 452–454, `doi:10.1038/533452a`) — Monya Baker: *"1,500 scientists lift the lid on reproducibility"* | *"More than 70% of researchers have tried and failed to reproduce another scientist's experiments, and more than half have failed to reproduce their own experiments."* | Overarching unsolved problem that left the news. |
| **Precedent for Cheap Checks** | ***Behavior Research Methods*** (2016, `doi:10.3758/s13428-015-0664-2`) — Nuijten et al.: *"The prevalence of statistical reporting errors in psychology (1985–2013)"* (`statcheck`) | Analyzed `>250,000` p-values across 8 psychology journals; **49.6% of 16,695 papers** with extracted significance tests had an inconsistency, and in **12.9%** an inconsistency could have changed the statistical decision. | Precedent showing automated checks uncover widespread latent inconsistencies. |
| **Case 1 Press Context** | **Green Bank Observatory press release** (16 Sept 2019, syndicated via ScienceDaily): *"Most Massive Neutron Star Ever Detected, Almost Too Massive to Exist"* (reporting Cromartie et al. 2019, *Nature Astronomy*, *"Relativistic Shapiro delay measurements of an extremely massive millisecond pulsar"*, `2.14 M☉`) → **Separate 2021 follow-up analysis & data release:** Fonseca et al. (2021, *ApJL*, `arXiv:2104.00880`, **Zenodo `4773599`**, published 19 May 2021, CC BY 4.0, `2.08 M☉` median). | **Never call the press release a "*Nature Astronomy* headline".** Always write *"2021 follow-up data for the pulsar in the 2019 headline"* (two different analyses: 2019 `2.14 M☉` vs 2021 `2.08 M☉`). Never claim the pulsar is still the most massive known, and never say the published mass is wrong. | **Direct audit of the May 2021 Zenodo release:** `≥ 4.1623859519%` full-grid mismatch and `≥ 3.9188599449 pp` threshold gap at `2.08 M☉` after cell movement; cause unknown. |
| **Case 2 Related Context** | [Ephremidze et al. (2025, `arXiv:2502.18571`)](https://arxiv.org/abs/2502.18571) + [Euclid DR1 (2026, `arXiv:2611.15883`)](https://arxiv.org/abs/2611.15883) (`15,072` high-confidence strong-lens candidates; separately `9,010` possible candidates) + [COWLS](https://academic.oup.com/mnrasl/article/544/1/L8/8255611) (`COSJ100018+022138`, JWST F277W). | Label clearly as *"Related context"* — do not imply our COWLS stress test is the Euclid ring or Abell S1063. | Stress test at `~3×` published lens scale (`588` measured pixel intervals + `8` differences). |
| **Case 3 Related Context** | *Quanta Magazine* (Apr 2024 / Mar 2025), *The Guardian* (19 Mar 2025), [DESI DR2 (`arXiv:2503.14738`)](https://arxiv.org/abs/2503.14738). | We audit **our own** DESI DR2 + Pantheon+SH0ES inverse-distance-ladder bound (`Δχ² ≈ 14.71 → 19.03` or `2.97` when changing only six transverse survey-response predictions), **not** DESI's full clustering pipeline. | Demonstrates self-honesty on our own derived bound. |

### 1.3 `02 Neglectedness`, Prior Work & Tiebreak

Commit `PRIOR_WORK.md` and a dated `PRIOR_ART_SEARCH.md` (search terms, date `2026-12-12`, links, checked features, counterexamples, **plus an explicit search confirming no prior public report of the `PSR J0740+6620` 4.16% table mismatch**) in Hour 0–1.

| Prior Work | Established Function | Starcream's Narrow Contribution (Claim Only This) |
|---|---|---|
| [statcheck](https://cran.rstudio.com/web/packages/statcheck/refman/statcheck.html) | Audits printed p-values in text | Exact closed-cell consistency checks for released probability tables and inverse-problem models under explicit assumption flips. |
| [GetDist](https://getdist.readthedocs.io/en/latest/intro.html) | Posterior plotting & marginalization | Portable exact-integer discrepancy proof across separately released tables under closed-cell movement. |
| [Python Optimal Transport](https://pythonot.github.io/) | Numerical optimal-transport solvers | Zero-solver, kilobyte-scale Hall-cut proof anyone can verify and tamper-test in a browser. |
| [Stanley+22](https://arxiv.org/abs/2111.01091), [Batlle+23](https://arxiv.org/abs/2310.02461) | Optimization bounds in inverse problems (**closest methodological precedent — credit first**) | Packaged as interactive, downloadable, browser-verifiable witnesses attached to real public observations. |
| [PyAutoLens](https://pyautolens.readthedocs.io/), [PixeLens](https://academic.oup.com/mnras/article/383/3/857/1033793), [Caustica](https://cianmroche.github.io/assets/caustica/) | Pixelized lens reconstruction, ensembles, interactive toy | Real JWST pixel measurements + whole-range exclusion + explicit fit + single-border flip + browser tamper check. |
| [COWLS](https://github.com/Jammy2211/COWLS_COSMOS_Web_Lens_Survey), [Fonseca+21 / Zenodo 4773599](https://zenodo.org/records/4773599), [DESI DR2](https://arxiv.org/abs/2503.14738) | Public datasets & analyses | Credited data sources; we claim no new mathematics (standard LP/Farkas duality, Hall's theorem, interval arithmetic, proof-carrying code). |

**Tiebreak Answer (*"Would this exist if you hadn't built it?"*):**
> *"The two pulsar tables have been public since May 2021. In our kickoff search we found no public report of the mismatch, and no browser tool that checks closed-cell table compatibility in exact integer arithmetic."*  
*(Optional owner action before submission: send a short, courteous note to the Fonseca et al. authors describing the mismatch; add "Reported to the authors on 13 Dec 2026" ONLY if the email was actually sent.)*

---

## 2. Product & UX Specification (Zero Clutter, Instant Payoff)

### 2.1 Navigation & Layout Simplification

- **Single flat chrome — NO mode tabs.** Top rail has only **4 items**: `1 · Pulsar tables` · `2 · Check your own tables` · `3 · JWST lens` · `4 · Our cosmology bound`.
- **Verify on page load — zero clicks to see a real proof.** Case 1 executes its exact `BigInt` check automatically on load and immediately displays the real measured check time (e.g., `Checked in your browser · 14 ms`).
- **One clean 4-part layout per case:**
  1. **Claim header:** Plain-language claim + verified press context chip.
  2. **Visual + ONE primary control + ONE big verdict.**
  3. **Single subtle metadata line** (no noisy pill boxes; fixed 4-field order, zero borders):
     - Case 1 (Pulsar): `Checked in your browser · stored supply + recomputed capacity · pre-event data · posterior weights · cause unknown`
     - Case 2 (Lens): `Checked in your browser · stored bounds · pre-event data · not a probability`
     - Case 3 (Cosmology): `Checked in your browser · stored bounds · pre-event data · not a probability`
     *(Tapping expands the full 4-row provenance table with exact technical scope, including `Coverage unknown` for Cases 2–3 and `"posterior weights — discrepancy gives no probability that the published mass is wrong"` for Case 1. Only **`Computed at the event`** receives the copper accent color.)*
  4. **Bottom action row:** `Change this proof digit` (deterministic 1-unit tamper test) · `Open proof` (expandable drawer with exact integers, limiting row, raw `d`-slider, digest-mismatch demo, and *"What this check cannot catch"*) · `Download proof` (exports `StarcreamEvidence/v1` JSON + offline re-verify dropzone) · `What did I just learn?` (3 crisp plain-language lines).

### 2.2 Plain-Language UI Dictionary (Zero Jargon on the Main Surface)

| Technical Term (Drawer Only) | Main Surface Label |
|---|---|
| `pdf_M1` / `pdf2D_M2M1` | `Table A: mass alone` / `Table B: mass with companion` |
| `Allow movement inside each grid cell` | `Let each value move inside its cell` |
| `Hall-cut witness`, `cut margin −1` | `The part that cannot match`, `Short by 1 unit` |
| `Source frame 26 / 28 / 30` | `Model grid: 26 · 28 · 30` |
| `Close rows 9–11, col 27` | `Cover 3 edge cells` |
| `Convex mixture slider t` & `d` unequal-weight slider | Inside the `Open proof` drawer |
| `Export StarcreamEvidence/v1` | `Download proof` |
| Verdict glyphs (shape + text, never color alone) | **`✕ Excluded / Disagrees`** · **`✓ Fits / Compatible`** · **`? Unresolved`** · **`⚠ Check failed`** |

### 2.3 Case-by-Case Design & Visual Signature

**Visual motif across the whole app:** A single crisp **red unmatched block** representing the exact discrepancy that cannot be closed — introduced in Case 1 (`At least 4.16% cannot match across the full grid`), echoed in Case 2's exclusion gap, and held on the video end card. Warm copper is reserved strictly for active calculations and `Computed at the event` badges.

1. **Case 1 · Pulsar Tables (`PSR J0740+6620`, Tier 1, Opening Screen):**
   - **Keep the two discrepancies strictly separate (never animate one as the other!):**
     - **Top strip — Threshold comparison (`Weight at or above 2.08 solar masses`):** Two aligned bars (`Table A: mass alone` `49.74%` vs `Table B: mass with companion` `54.57%`, Zenodo `4773599`, May 2021). Toggling **`Let each value move inside its cell`** widens Table A to `49.74%–50.65%` (overlapping `Table C: transformed inclination` `49.85%–50.59%`, `✓ Compatible at 2.08`) while Table B stays `54.57%–55.71%` — a guaranteed threshold gap of **at least `3.9188599449` percentage points** (`3.91 pp` rounded down).
     - **Primary card — Full-grid Hall bound:** One large red unmatched block labelled **`At least 4.16% cannot match across the full grid`** (`4.1623859519%`, `✕ Tables disagree`), proved from stored supply on indices `233..457` and capacity recomputed live from `mass-grid.json` on overlapping cells `232..458`.
   - **Event-new highlight (`Computed at the event` in copper):** One clean readout directly below: ***"Can any shared weighting of the three timing models close the 2.08 M☉ gap? No — at least 3.30 percentage points remain."*** (Full `DMX3.0 / DMX6.5 / DMXhybrid` breakdown and the `d = 21.18%` divergence slider live inside `Open proof`, flipping to `? Unresolved` at `d ≥ 33013038340 / 155860612543`.)
   - **Tamper:** Clicking **`Change this proof digit`** decrements `cut_supply[0]` in the isolated arithmetic fixture from `593863457888` to `593863457887` while keeping the original claimed lower bound `41623859519` → deterministic **`⚠ Check failed · Short by 1 unit`** → **`Restore`** brings back `✕ Tables disagree`. (Pinned SHA-256 digest-tamper test lives inside `Open proof`.)
   - **3-line takeaway:** **Changed:** which of the two public tables you read. **Decides it:** the probability assigned to overlapping cells; no shared weighting of the three timing models closes the `2.08 M☉` gap. **Unknown:** the cause. This does not say that the published mass is wrong.

2. **Tool · `Check Your Own Tables` (Tier 1 — Built BEFORE Case 2):**
   - Local-only browser tool (`≤ 5,000` nodes, `≤ 2 MB`, never uploaded). Accepts CSV/JSON with a strictly increasing common coordinate grid + two nonnegative weight columns with positive totals + declared unit.
   - **Mandatory `Load an example` selector:**
     - **Example A (Pulsar, exact allowlist data):** Compares two `pdf_M1` model columns from `mass-grid.json` (e.g., `DMX3.0` vs `DMXhybrid` — because the 5-file allowlist does not include the 500 individual `pdf2D_M2M1` marginal weights; if the fresh Zenodo `.npz` extractor runs, swap in the derived `pdf2D_M2M1` vs `pdf_M1` marginal and declare it!).
     - **Example B (Non-astronomy generality proof, 30 min budget):** One real, openly licensed non-astronomy 1D distribution pair (e.g., two public demographic or public-health age-distribution tables on a common grid, with source URL & licence), displaying whatever exact result the arithmetic yields.
   - Runs exact integer optimal transport & Hall cut (§4.2) and exports a downloadable/re-verifiable `StarcreamEvidence/v1` JSON.

3. **Case 2 · JWST Lens (`COSJ100018+022138` F277W, Tier 1 — 2D Product):**
   - **Scope banner always visible:** `Stress test: lens strength about 3× the published value · 588 measured pixels + 8 differences` (with *"Related context: Ephremidze et al. 2025; Euclid DR1 15,072 high-confidence strong-lens candidates"*).
   - **Honest detector rendering:** The allowlist supplies the **588 measured pixel intervals and their detector offsets** (not a full F277W FITS image). Render those 588 measured pixels faithfully in fixed greyscale with unmeasured positions cleanly masked. Never fake or extrapolate unmeasured pixels.
   - **Controls & flow:** `Model grid: 26 · 28 · 30` + gauge (`Data need 0.0528 · Model can supply at most 0.0127`) + DOM verdict overlay (`✕ Excluded` → click `28` → verdict clears immediately, new border draws in `400 ms`, worker checks `596` rows → `✓ Fits · 596 rows · N ms` → `Cover 3 edge cells` enabled **only at `N = 28`** → `✕ Excluded`). Convex mixture slider `t` lives inside `Open proof`.
   - **3-line takeaway:** **Changed:** one mathematical grid boundary — not a single measured pixel. **Decides it:** the grid size and three edge cells (at least one must carry light in this model). **Unknown:** which of the three cells carries light, and whether this stress-scale grid reflects a physical galaxy boundary.
   - *(Optional 3D Three.js view is strictly post-MVP: only attempt after EVERY mandatory test across Case 1, Check Your Own Tables, Case 2 2D, and Case 3 passes.)*

4. **Case 3 · Our Own Cosmology Bound (Tier 2 Light Card — High Honesty Credit):**
   - **Claim:** *"We audited our own DESI DR2 + Pantheon+SH0ES cosmic-ruler bound (`Δχ² ≈ 14.71`)."*
   - **Control:** 4-option switch changing **only the six transverse survey-response predictions**: `Single redshift (14.71)` · `Fixed uniform ±0.04 (19.03)` · `Adjustable ±0.04 (2.97)` · `Fixed mean ±0.04 (10.51)` (`4.95×` drop from `14.71` to `2.97`; `6.40×` span between `19.03` and `2.97`). Inside `Open proof`: outward outer enclosure **`[2.21, 32.62]`** for all shared, centered responses within `±0.04`.
   - **3-line takeaway:** **Changed:** only the assumed redshift-bin response on six transverse distance predictions. **Decides it:** that single default moves our own result between `2.97` and `19.03` (`6.40×` span). **Unknown:** the actual survey response.

**Mandatory Disclosure inside `Open proof` ("What this check cannot catch"):**
> *"Someone who edits both a witness and its stored bounds can pass the arithmetic check alone; our pinned SHA-256 manifest catches altered files. Neither check proves that the underlying physics model or instrument calibration is true."*

**Accessibility & Mobile:** Full usability at `360 CSS px`, `200%` zoom, keyboard-only (`Tab`, `Enter`, `Space`, `Escape`, arrows), `≥ 44 CSS px` tap targets, `prefers-reduced-motion`, shape+text verdicts, zero WebGL required.

---

## 3. Fresh Exact-Integer Verification Engine (`StarcreamEvidence/v1`)

Built **100% from scratch after kickoff** in TypeScript + Vite (`pnpm`, committed lockfile). Zero code imported from `/Users/devg/Documents/Starcream/starcream/` or `starcream/js/`.

### 3.1 Architecture & Pure Core

```text
src/
  exact/        integer.ts, rational.ts, interval.ts, lossless-json.ts, digest.ts, ieee754.ts
  evidence/     manifest.ts, schema.ts, normalize.ts, result.ts, trace.ts
  adapters/     pulsar-grid.ts, pulsar-joint.ts, pulsar-tails.ts,
                lens-research.ts, lens-localization.ts,
                survey-response.ts, survey-mean.ts, survey-range.ts, user-tables.ts
  checks/       pulsar-cut.ts, pulsar-mixture.ts, transport.ts,
                lens-fit.ts, lens-exclusion.ts, lens-mixture.ts, score-difference.ts
  worker/       verify.worker.ts
  cli/          verify.ts
  ui/           case-pulsar/, tool-tables/, case-lens/, case-ruler/, shared/
tests/          fixtures/, parity/, mutations/
```

Single pure entry point shared identically by Web Worker and Node CLI (zero DOM/WebGL/clock/network calls):
```typescript
verify(input: ImmutableEvidence, settings: ExactSettings): VerificationResult
```

### 3.2 Exact Arithmetic, Strict Parsing & Stale-Verdict Contract

1. **Byte-level SHA-256 pinning first:** Verify byte length and SHA-256 of the raw declared JSON bytes against the compile-time pinned manifest before UTF-8 decoding. Never pre-convert declared inputs silently at build time; keep byte-identical runtime verification of the pinned files (`356 KB` uncompressed / `~100 KB` gzipped for all 5 Tier 1 files). Never let an imported file assert its own trusted scope or origin.
2. **Strict parsing (`lossless-json.ts`):** Reject duplicate JSON keys, invalid UTF-8, non-canonical proof integer strings (`-0`, leading zeros, whitespace, underscores, decimals/exponents in integer fields), zero/negative denominators, negative radii, reversed intervals, out-of-range or duplicate sparse indices. Apply the same strictness on `Check Your Own Tables` user imports.
3. **Exact binary64 decoding (`ieee754.ts`):** Decode `M1` and `pdf_M1` floats in `mass-grid.json` via `DataView` into exact `BigInt` rationals `m * 2^e`; never compare binary floats directly.
4. **Exact directed `BigInt` rounding:** `floorDiv(n, d)` and `ceilDiv(n, d) = -floorDiv(-n, d)` for `d > 0` (correcting JS truncation toward zero on negative numerators). Round displayed lower bounds down, upper bounds up; compare rationals strictly by cross-multiplication.
5. **Stale-verdict elimination:** Every control change immediately clears the verdict, increments `currentSequence`, computes the canonical snapshot digest (`inputDigests + adapterVersion + model + selection + assumptions + units`), and discards any late worker reply whose `(sequence, digest)` does not match. Worker crashes or missing files clear verdicts and show `⚠ Check failed`.

### 3.3 Exact Input Scales, Field Paths & Golden Test Vectors

| Record | Exact Scale & Schema Paths | Mandatory Golden Vectors (Verified Independently) |
|---|---|---|
| `mass-grid.json` + `mass-tails.json` (`R12`) | `M1`/`pdf_M1`: exact IEEE-754 binary64 → `BigInt` rationals; tail bounds: **`10^12`** | 500 strictly increasing `M1` nodes; 4 models (`ModelAveraged`, `DMX3.0`, `DMX6.5`, `DMXhybrid`); cell 237 (`M1[237]=2.079959919839679 < 2.08 < midpoint(237,238)=2.080761523046092`); `ModelAveraged` at `2.08`: `at_nodes [497369487067, 497369487068]`, `linear_density [501721158135, 501721158136]`, `inside_cells [497369487067, 506530896473]`. Recompute all **56 direct tails (`4 × 14`)**, including **48 cross-checks against `mass-joint.json` (`4 × 12`)**. |
| `mass-joint.json` (`R12`) | Enclosures: **`10^12`**; `mass_function` (rational string) exists **only in the three individual models**; use `models.ModelAveraged.M2M1_vs_M1_cells` | Expand each `cut_ranks` pair as an inclusive interval (`225` ranks from `403` groups) → union `=== cut_nodes` (`227` nodes `232..458`). Recompute `cut_capacity [552239598368, 552239598369]` from `mass-grid.json`; read stored `cut_supply [593863457888, 593863457889]`; **verify the unmatched lower bound `41623859519 / 10^12` from stored supply and recomputed capacity** (upper bound `41623859520 / 10^12` remains a stored result; JSON contains no individual joint weights or matching witness). Threshold gap at `2.08 M☉` after cell movement: `545719495922 - 506530896473 = 39188599449 / 10^12` (`≥ 3.9188599449 pp`). |
| `lensing-research.json` (`R1`) | Signals/radii/predictions/floors: **`10^9`**; weights & shifts: **`10^10`**; box in millionths. Define `a = d_lo`, `b = d_hi`, `L = prediction_lo`, `U = prediction_hi`, `R = radii`, `S = sys_floor`, and `h[588+k] = h[i] - h[j]` for ordered `geometry.pairs[k] = [i,j]`. | Box `[1199750, 1200250, -178500, -177500]`; 8 ordered pairs `[33,34],[34,35],[57,58],[68,69],[81,82],[71,72],[104,105],[105,106]`. `capped_exclusions[2]` (`N=26`): `sum(w[0..139]) === 0`, `D = 254493212 - 92140453 - 109571633 - 1 = 52781125`, `M = 32×396094 = 12675008`, **`gap = 40106117`**. `dense.results[4]` (`N=28`) & `dense.results[3]` (`N=30`): enforce nonnegative source (`0..N²-1`) and foreground (`N²..N²+12`) coefficients, combined non-sky sum `≤ 32`, signed sky (`N²+13`), `|h[i]| ≤ 10 s S[i]` (588 px), and `max{10(U[r]-a[r])+h[r], 10(b[r]-L[r])-h[r]} ≤ 10 R[r]` (596 rows). Golden `28²`: max stat **`844841361/913878050`** (row `376`), max sys **`26389741/28626132`** (px `200`), min slack `0.0069036689`. Golden `30²`: max stat **`68779959/96943816`** (row `591`), max sys **`18341379/33709294`** (px `14`). Convex mixture `x(t)` remaps `(i,j)→(i+1,j+1)` + foreground/sky indices and checks all 596 rows. |
| `lensing-localization.json` (`R1`) | `signal_denominator = 10^9`, `weight_denominator = 10^10`, `reference_sha256` pinned to `lensing-research.json`. Permit 3-cell control **only at `N = 28`**. | `additional_projections[0]` (`N=28`, indices `[279,307,335]` = rows `9–11, col 27`): verify zero total direct-pixel weight, `D = 478405723 - 197791290 - 217977888 - 1 = 62636544`, `M = 32×806957 = 25822624`, **`gap = 36813920`**, `divisor = max_inside - max_other = 38200770 - 806957 = 37393813`, `T ≥ 36813920/37393813`. |
| `transverse-response.json` (`R2`), `mean-40000-0.checked.json` (`R15`), `range.checked.json` (`R15`) | **R2 (`survey-response.ts`):** `denominators.score = 10^12`; select `profiles[7]` (point), `profiles[11]` (uniform `±0.04`), `profiles[4]` (adjustable `±0.04`); verify `fixed.free === false`, `free.free === true`, `delta_chi2 === [fixed.floor - free.ceiling, fixed.ceiling - free.floor]`.<br>**R15 (`survey-mean.ts`, `survey-range.ts`):** `score_denominator = 10^10`; verify `profile.delta === [profile.long.lower - profile.free.upper, profile.long.upper - profile.free.lower]`. *(In `range.checked.json`, `profile.free` and `profile.long` each contain ONLY `lower`, `upper`, `penalty_upper` — no `fixed`, `floor`, `ceiling`, `mode`, `h`, `bias`, or boolean `free` fields!)* | Golden R2 (`10^12`): `profiles[7]` `[14710943096745, 14710943113842]`, `profiles[11]` `[19026676496260, 19026676525892]`, `profiles[4]` `[2971159122027, 2971159158701]`.<br>Golden R15 (`10^10`): `mean-40000-0` `[105061982105, 105061982107]`; `range.checked` `[22197788092, 326105004961]` (outward display **`[2.21, 32.62]`**). |

---

## 4. Primary Event-New Scientific Result & Reusable Extension

### 4.1 Timing-Model Re-Weighting Proof (`PSR J0740+6620`, `t = 2.08 M☉`)

**Event question (recorded in Commit 1):** *The May 2021 Zenodo release (`4773599`) reports three dispersion-measure timing models (`DMX3.0`, `DMX6.5`, `DMXhybrid`) plus their equal average. Can any shared weighting of those three models remove the `pdf2D_M2M1` vs `pdf_M1` gap at `2.08 M☉`?*

Define `a_j` and `b_j` as the **exact integer numerators** at scale `10^12` (verified directly against `mass-joint.json` and `mass-tails.json`):

| Model | Joint Closed-Cell Lower Numerator `a_j` (`i ≥ 238`) | Direct Closed-Cell Upper Numerator `b_j` (`i ≥ 237`) | Guaranteed Numerator Gap `a_j − b_j` |
|---|---:|---:|---:|
| `DMX3.0` | `532063103105` | `499050064765` | `33013038340` |
| `DMX6.5` | `473155211918` | `424539838533` | `48615373385` |
| `DMXhybrid` | `631940172745` | `596002786121` | `35937386624` |

1. **Every common mixture (`p_j ≥ 0, Σ p_j = 1`):**
   $$\frac{1}{10^{12}}\sum_j p_j(a_j - b_j) \ge \frac{g}{10^{12}} = \frac{\min_j(a_j - b_j)}{10^{12}} = \frac{33{,}013{,}038{,}340}{10^{12}} \quad (\ge \mathbf{3.30\text{ percentage points}}).$$
2. **Unequal model weights (`Open proof` drawer):** For joint weights `p` and direct weights `q` at total variation `d = ½ Σ |p_j − q_j|`, with `h = min_j a_j − max_j b_j = −122,847,574,203`:
   $$P_{\rm joint}(M \ge 2.08) - P_{\rm direct}(M \ge 2.08) \ge \frac{(1-d)g + d h}{10^{12}} = \frac{33{,}013{,}038{,}340 - 155{,}860{,}612{,}543\,d}{10^{12}}.$$
   Strict separation holds for all `d < 33013038340 / 155860612543 ≈ 0.211811296012`; at or above the critical ratio, display **`? Unresolved`**. Placing `1-d` on `DMX3.0`, `d` on `DMX6.5` (joint), and `d` on `DMXhybrid` (direct) establishes equality **for the relaxed endpoint bound only** (not for the underlying continuous distributions).
3. **Independent dual verification:** Implement completely fresh in (a) TypeScript `BigInt` (`src/checks/pulsar-mixture.ts`) and (b) standalone Python `fractions.Fraction` (zero shared code) covering all **56 direct tails**, the Hall cut capacity & lower bound, and the common/unequal timing-model proof (`g`, `h`, `d_crit`, `d_crit ± 10^-6`), capped at 60 min implementation / 30 s run.
4. **Honest provenance disclosure:** Disclose in `LEDGER.md` that GPT 6.3 Astra and Gemini 4 Neon checked the `2.08 M☉` arithmetic during kickoff spec finalization; event-new deliverables are the fresh dual TS/Python implementations, interactive browser checker, reusable local distribution tool, and tamper/parity test suite.

### 4.2 Exact Transport & Hall-Cut Contract (`Check Your Own Tables` — `src/checks/transport.ts`)

Accepts any two local 1D nonnegative integer/decimal weight columns `(a_i)` and `(b_j)` on a **strictly increasing** common coordinate grid (`≤ 5,000` nodes, `≤ 2 MB`, positive column totals `A = Σ a_i > 0` and `B = Σ b_j > 0`, cleared to exact integers):
1. **Closed midpoint cells:** `[l_i, u_i]` with `l_0 = x_0`, `l_i = (x_{i-1}+x_i)/2`, `u_i = (x_i+x_{i+1})/2`, `u_{n-1} = x_{n-1}`. Permit mass splitting and **closed-endpoint contact** (`u_i ≥ l_j` and `u_j ≥ l_i` — adjacent cells overlap at their shared midpoint).
2. **Exact integer scaling:** Assign source supplies `a_i · B` and destination capacities `b_j · A` (common total `A · B`).
3. **Greedy earliest-deadline matching:** Process source intervals in order of increasing right endpoint; allocate each source's supply greedily to the leftmost available compatible destination.
4. **Exact Hall-cut certificate:** Starting from all sources with nonzero unmatched mass, run alternating reachability (unmatched sources → compatible destinations → sources that allocated positive flow to those destinations → repeat) to recover the Hall set `S` and its neighborhood `N(S)`.
5. **Mandatory exact optimality check:** Verify in `BigInt`:
   $$\text{matched} + \bigl(\text{supply}(S) - \text{capacity}(N(S))\bigr) === A \cdot B,$$
   which yields the normalized exact identity `matched / (A·B) + deficit / (A·B) === 1`.
6. **Mandatory unit tests:** Zero weights inside columns, a single-node grid (`n = 1`), endpoint-only contact between adjacent cells, nonzero deficit with verified Hall cut, and rescaling invariance.

---

## 5. Clean-Room Provenance, Declared Inputs & Honesty Charter

### 5.1 Hour-0 Organizer Permission Gate & Build Distribution Path

In **Hour 0**, ask organizers in Discord whether **declared pre-event research records (JSON data/bounds only, zero prior code)** are permitted. **Keep any organizer screenshot private unless publication is explicitly authorized.**
- **Treat an unanswered question as pending — do NOT copy pre-event records until permission arrives.**
- **If permission is pending or NO (Fresh Zenodo Fallback Path — start immediately if unanswered):** Download the four official CC BY 4.0 Zenodo `4773599` `.npz` archives fresh after kickoff (`gridPDFs.J0740+6620.{ModelAveraged,DMX3.0,DMX6.5,DMXhybrid}.npz`, verified against SHA-256s `6dc5570b...`, `baaa8b6e...`, `54aaaee0...`, `f152d5c5...`), build a fresh literal-only `.npz`/`.npy` extractor (zero pickle execution), compute the `pdf_M1` & `pdf2D_M2M1` 500-bin marginals, full optimal matching, Hall cut (`≥ 4.16%`), and timing-model proof (`≥ 3.30 pp`) from scratch in event code, and ship Case 1 + `Check Your Own Tables` + pre-declared tamper corpus — removing unshipped cases (Case 2 / Case 3) cleanly from the UI, README, description, and video!
- **Once permission is YES (Declared Pre-Event Inputs Path):**
  1. Copy only the explicit allowlisted files individually into an external staging folder `/Users/devg/Documents/starcream-kickoff-inputs/` (zero symlinks) and verify every 64-character SHA-256 digest.
  2. To support both the deployed static build and clean `pnpm i && pnpm test` fresh installs without private host paths, copy those verified, byte-identical allowlisted JSONs into `public/evidence/` inside the new public repo (with `src/evidence/manifest.ts` pinning their exact byte lengths and SHA-256 digests, and `LEDGER.md` declaring each file as `Pre-event research`, listing source URL, licence, and digest).

### 5.2 Exact Declared-Input Allowlist

**Tier 1 — Mandatory Core (5 files, `356,555` bytes; scanned clean of private paths):**
```text
3275a992915c4f3580022ac0202af47fbecdb4b0e48fbc59376044ea503f27b2  twelfth-round/records/mass-grid.json       (58,335 B)
2c0b1ff7c526065c009cbc9e8520e86a6719d5f5c2e87265b90cff69847cd7e9  twelfth-round/records/mass-joint.json      (61,988 B)
1cd3333337fb42cbd27bf6f5297295d0ecf3d242ccda5e3c5c6e3d003a998d06  twelfth-round/records/mass-tails.json      (12,935 B)
e90fbb7d50dc5769e8074258db54202ce30d89949b1c4e63ea242961e7d31f3d  2026-12-11/lensing-research.json          (205,049 B)
add96b8ac925c09f6a6c18942c5eb91502618fb31ee6808411ee6fb8bc01e111  2026-12-11/lensing-localization.json       (18,248 B)
```

**Tier 2 — Case 3 Light Card (3 files, `1,624,495` bytes; lazy-loaded on clicking Case 3):**
```text
4c866dc8f7600ef0d3f61af35950df60d4297fa5fd0add9f6bdbd43303ef9e09  second-round/records/transverse-response.json          (1,618,540 B)
f1dd74b31455a144ad15f0a18bed937287173bfd0b1925cc3bb4a8ea5b41c9a6  fifteenth-round/records/mean-40000-0.checked.json          (5,015 B)
d695a138e76d10c192dd814e79acde4c6eadf8f5a64c6cd7373d3c32835d5b10  fifteenth-round/records/range.checked.json                   (940 B)
```

**Licences & Credits:** Zenodo `4773599` is **CC BY 4.0** (Fonseca et al. 2021 attribution, DOI, version, transformations). COWLS repo is **MIT** (retain survey citations & JWST credits; confirm redistribution scope before distributing any derived extract). Commit `LEDGER.md` from Commit 1 disclosing all tools, versions, licences, digests, and AI roles (Codex / GPT 6.3 Astra, Claude Opus 5.5, Claude Fable 5.2, Gemini 4 Neon through Antigravity).

### 5.3 Non-Negotiable Honesty Charter (`HONESTY.md` — Commit 1)

1. **Exact attribution & chronology:** Attribute *"Most Massive Neutron Star Ever Detected, Almost Too Massive to Exist"* strictly to **Green Bank Observatory (16 Sept 2019)** (Cromartie et al. 2019, *Nature Astronomy*, `2.14 M☉`) — NEVER call it a *"Nature Astronomy headline"*. Attribute Zenodo `4773599` (`2.08 M☉`) strictly to **Fonseca et al. (May 2021)** as *"2021 follow-up data for the pulsar in the 2019 headline"* (different analyses). Never claim the pulsar is still the most massive known, never write *"one table says below 2.08 is more likely"* (`pdf_M1` cell range `49.74%–50.65%` crosses 50%), and never say the published mass is wrong.
2. **Exact citations & zero unprovable claims:** For `statcheck` (Nuijten et al. 2016), use exact Results figures: **49.6% of 16,695 papers** with extracted significance tests had an inconsistency, and in **12.9%** an inconsistency could have changed the statistical decision. For Euclid DR1, specify **15,072 high-confidence strong-lens candidates**. Never write `"nobody checked"`, `"almost nobody does it"`, `"nobody is paid"`, `"billions"`, `"already proved they change a field"`, or `"widely used"`. Drop unverified quotes (no Perlmutter quote).
3. **Origin & scope on every verdict:** Every verdict displays its 4-field metadata line. For Case 1 use `posterior weights · cause unknown` (the tables contain probability weights; the discrepancy gives no probability that the mass is wrong). For Cases 2–3 use `not a probability` (`Coverage unknown` in expanded view). Never say `"zero-assumption"`, `"external audit"`, `"browser-verified masses"`, or claim `p`/`σ` from deterministic bounds.
4. **Two-group tamper honesty:** Test both **Group A** (pinned SHA-256 rejection on 1-byte edits) and **Group B** (deterministic mathematical rejection on isolated fixtures — e.g. decrementing `cut_supply[0]` from `593863457888` to `593863457887` against claimed lower bound `41623859519`). Say `"Change this proof digit and the check fails"` and include *"What this check cannot catch"* inside `Open proof`.
5. **Sealed data & clean room:** `PRIMER F410M` and `S07` stay strictly sealed (record in `HONESTY.md`). Never copy `starcream/`, `verify.mjs`, `sandbox.html`, `research-only/`, or private Mac paths into the event repo. Mark `STARCREAM_MASTER_PLAN.md` superseded.

**Banned Phrases:** `Nature Astronomy headline`, `nobody checked`, `almost nobody does it`, `nobody is paid`, `billions`, `warned`, `already proved they change a field`, `widely used`, `proven true`, `certified science`, `breakthrough`, `first ever`, `zero-assumption`, `external audit`, `100%`, `browser-verified masses`, `dark matter detected`, `published pulsar mass is wrong`, `Hubble tension solved`, `244 new event proofs`.

---

## 6. Focused 24-Hour Build Schedule & Release Checklist (`12 Dec 18:00 UTC → 13 Dec 18:00 UTC`)

| UTC Window | Deliverable | Exit Gate |
|---|---|---|
| **12 Dec 18:00–18:40** | Ask organizers in Discord about declared pre-event records (treat unanswered as pending — **do not copy pre-event JSONs until approved**; if unanswered/denied, download public Zenodo `4773599` `.npz` files immediately). Initialize clean public repo outside `/Users/devg/Documents/Starcream`. Commit 1: phrase `"After the headlines."` (`17:17 UTC`), `LEDGER.md`, `HONESTY.md`, `PRIOR_WORK.md`, `PRIOR_ART_SEARCH.md` (including search for any public report of the 4.16% mismatch). Pin Vite + TS lockfile. | Commit 1 pushed; data path locked (approved allowlist in `public/evidence/` OR fresh Zenodo `.npz` path). |
| **18:40–19:40** | Build `src/exact/` (`BigInt`, `Rational`, `floorDiv/ceilDiv`, `ieee754`, `lossless-json`, `digest`) + `verify.worker.ts` + Node CLI + stale-verdict guard. *(Fallback path: also build literal-only `.npz`/`.npy` extractor.)* | Valid + Group A & Group B tamper tests pass in Node & Chromium. |
| **19:40–21:00** | Build **Case 1 (Pulsar)** math + **Event-New Timing-Model Re-Weighting Proof** (`≥ 3.30 pp`, `d < 21.18%`) + standalone Python `Fraction` parity script covering all **56 direct tails**, Hall cut capacity/lower bound, and timing-model proof. | Exact TS & Python parity across all 56 tails + Hall cut + timing-model bounds. |
| **21:00–22:15** | Build **Case 1 UI** (runs on load, separate `2.08 M☉` threshold bars `≥ 3.91 pp` vs full-grid red block `≥ 4.16%`, cell toggle, copper `Computed at the event` line, deterministic `Change this proof digit` tamper, `Open proof` drawer, `Download proof`, 4-field metadata line) + deploy live preview URL. | **Working minimum submission live on HTTPS.** |
| **22:15–23:15** | Build **`Check Your Own Tables` (BEFORE Lens)**: exact greedy-interval optimal transport + Hall-cut certificate (`matched + supply(S) - capacity(N(S)) === A·B`), unit tests (zero weights, `n=1`, endpoint-only contact, nonzero deficit), plus `Load an example` (2 `pdf_M1` model columns or derived joint marginal + 1 real licensed non-astronomy table pair). | Reusable comparator live & passing exact transport tests. |
| **23:15–00:30** | *(Declared-inputs path)* Build **Case 2 (JWST Lens — 2D Product)**: exact `26²`/`28²`/`30²`/`3-node` adapters, 588 measured pixels rendered in fixed greyscale with unmeasured positions masked, gauge, `400 ms` border draw, 3-cell cover gated to `N=28`, tamper. *(Fallback path: polish Zenodo full matching witness & tamper benchmark corpus.)* | Case 1 + `Check Your Own Tables` + Case 2 (2D) passing Node/Chromium parity. |
| **13 Dec 00:30–01:15** | *(Declared-inputs path)* Add **Case 3 (Our Cosmology Bound light card)** (`survey-response.ts`, `survey-mean.ts`, `survey-range.ts`, lazy-loaded Tier 2 files) + **use any remaining time for unfinished mandatory tests** (no 3D until every mandatory test is green). | All planned cases & mandatory tests green. |
| **01:15–02:00** | **Dedicated Importance & Repo Polish (45 min before sleep):** Write crisp README top (2-sentence phrase link, live/video links, `pnpm i && pnpm test`, event-vs-pre-event table), refine Importance/statcheck copy, record a rough `< 2:00` safety rehearsal. | Backup video & clean README banked. |
| **02:00–08:00** | **Protected sleep (6 hours).** | Rested operator. |
| **08:00–09:00** | **Early Unfamiliar-User Test on Case 1 (no narration):** Verify they explain what disagreed, what changed, what the browser checked, and what remains unknown. Fix every point of confusion immediately. | Usability log recorded & UI tightened. |
| **09:00–11:00** | Clean-room fresh install (`pnpm i && pnpm test`), manual Safari check, `360px` mobile / `200%` zoom / keyboard / reduced-motion / offline re-import checks, automated private-path scan across git history + dist + exports. *(Optional: courteous email to Fonseca et al. authors.)* | Zero release blockers. |
| **11:00–12:30** | **Feature freeze (`12:00 UTC`).** Tag release revision. Measure and record actual load/parse/hash/arithmetic timings on deployed files (never publish targets as measurements). | Frozen public release SHA. |
| **12:30–15:00** | Record deployed public build (`1080p / 30fps`, crisp audio, mobile-legible captions), **verify the final recording with `ffprobe` (`< 120.0 s`, target `~112 s`)**, upload public link, verify signed-out playback. | Final video live and verified. |
| **15:00–17:00** | Re-count description (`≤ 2,000` chars LF & CRLF) & phrase link (`≤ 2` sentences), verify signed-out repo + live URL + video, **submit by 17:00 UTC**, save receipt. | Submission confirmed (`17:00–18:00 UTC` recovery buffer). |

**Essential Release Tests:** Golden vectors (§3.3), exact fit equality (pass), exact exclusion equality (`? Unresolved`), exclusion +1 unit (pass), negative coeff / cap+1 / independent diff shift / duplicate key / float index / zero denom / wrong scale (`⚠ Check failed`), Group A (pinned SHA-256 reject) + Group B (deterministic `cut_supply[0] - 1` arithmetic reject), exact transport unit tests (§4.2), imported record cannot forge its own scope, Node + Chromium parity on canonical outputs, manual Safari check, fresh private window load, `360px` mobile, keyboard-only, `200%` zoom, `prefers-reduced-motion`, rapid-edit stale-verdict test, offline export re-verify, automated private-path scan.

---

## 7. Official Submission Package (Strictly Verified Against Slide 4 Limits)

*(If running the fresh Zenodo fallback path without Cases 2–3, remove those sentences and re-count with Python before submitting.)*

### 7.1 Key Phrase Connection (Strictly ≤ 2 Sentences — 2 Sentences, Measured)

> In 2016 Nature reported that more than 70% of researchers had tried and failed to reproduce another scientist's experiments; the story left the news, but a published number still comes with no check that a reader can run. Starcream is that check, and on the 2021 follow-up data for the pulsar in the 2019 headline "Most Massive Neutron Star Ever Detected" it proves that two official tables disagree by at least 4.16%.

### 7.2 Submission Description (Strictly ≤ 2,000 Characters — Plain ASCII, Measured)

*(Re-verify exact LF and CRLF character counts with Python after any edit.)*

```text
"More than 70% of researchers have tried and failed to reproduce another scientist's experiments." Nature printed that in 2016. The story left the news. The problem stayed: a published number still comes with no check that a reader can run. So we built one.

WHAT IT IS. Starcream is a proof checker that runs in your browser. Each result comes with a small proof file. Your browser repeats the arithmetic in exact whole numbers. Change this proof digit and the check fails.

WHAT IT FOUND. Case 1 audits the 2021 follow-up data (Zenodo 4773599) for pulsar PSR J0740+6620, announced in 2019 as the "Most Massive Neutron Star Ever Detected" (Green Bank Observatory). Two tables for the same mass disagree: at least 4.16% of the probability cannot match across the full grid, even if each value moves inside its grid cell. We found no public report of this mismatch. New at the event: no shared re-weighting of the three timing models closes the 2.08 Msun gap (>=3.30 pp remain). Case 2 is a stress test on 588 real JWST pixels: one border on the model grid changes "no galaxy fits" to "a galaxy fits". Case 3 audits our own cosmology bound: Delta chi^2 (~14.71) moves to 2.97 or 19.03 under one survey-response default.

WHY IT MATTERS. Science reuses published numbers, yet repeating an analysis takes months. Automated checks find real errors: statcheck found an inconsistent p-value in 49.6% of 16,695 psychology papers (12.9% could change the decision; Nuijten et al. 2016). Our kickoff search found no browser tool for exact closed-cell table checks. "Check Your Own Tables" runs that check locally on any two 1D distributions.

HONEST LIMITS. Three cases in one field do not measure a base rate. We do not know the pulsar mismatch cause and do not say the mass is wrong. Checks prove arithmetic under stated models, not physics or probabilities. Data records are pre-event research; code and the re-weighting proof are event work (see repo ledger).
```

### 7.3 Demo Video Script & Shot List (`~112 s` Target, Verify Final Recording with `ffprobe < 120.0 s`)

Record from the **live deployed build** (`1080p / 30fps`, mobile-legible captions, read numbers directly from the deployed screen).

| Time | Visual (Deployed Build) | Voice-Over (Natural ~130 wpm Pace) |
|---|---|---|
| **0:00–0:13** | *Nature* 2016 verbatim quote card (`doi:10.1038/533452a`). Hard cut at `0:06` to the live app; the red `At least 4.16% cannot match across the full grid` block appears on load. | "More than seventy percent of researchers have tried and failed to reproduce another scientist's experiments." Nature, 2016. Ten years later, we checked the public data for one famous result. Its official tables do not agree. |
| **0:13–0:33** | Context chip (`Green Bank Observatory, 2019 · Zenodo 4773599, 2021`). Top bars (`Weight at or above 2.08 solar masses`): toggle `Let each value move inside its cell` (`≥ 3.91 pp` gap at `2.08`). Red full-grid block holds at `4.16%`. | The pulsar announced in 2019 as the "most massive neutron star ever detected." Its 2021 release has two tables for the same mass. Let every value move inside its grid cell. Over four percent still cannot match across the grid. We do not know why, and we do not say the mass is wrong. |
| **0:33–0:44** | Click `Change this proof digit` (`593863457888 → 593863457887`) → `⚠ Check failed · Short by 1 unit` → `Restore`. | You do not need to trust us. Your browser repeats the arithmetic in exact whole numbers. Change this proof digit, and the check fails. |
| **0:44–0:52** | Timing-model re-weighting bar holds above `3.30` percentage points. Copper badge: `Computed at the event`. | New this weekend: we proved that no shared re-weighting of the three timing models closes the gap. |
| **0:52–1:10** | Case 2 (JWST lens stress test, 588 measured pixels): `26` `✕` → click `28` `✓` (border draws in `400 ms`) → click `Cover 3 edge cells` `✕`. Pause briefly after each flip. | The same check works on other claims. Real James Webb pixels, in a stress test. With this model grid, no galaxy fits. Add one border. Same pixels. A galaxy fits. Cover three edge cells. It fails again. |
| **1:10–1:17** | Case 3 card: `Δχ² ≈ 14.71 → 19.03 / 2.97` (`6.40×` span). | We also checked our own cosmology bound. One survey default moves it between three and nineteen. |
| **1:17–1:36** | Drop a local CSV (or click `Load an example`) in `Check Your Own Tables` → instant exact result. Caption: `statcheck (Nuijten et al. 2016): 49.6% of 16,695 papers inconsistent; 12.9% decision-changing`. | Why does this matter? Science reuses published numbers. A free checker for p-values found an inconsistency in half of sixteen thousand psychology papers, and one in eight could change the decision. We found no browser checker for released tables. So we built one. |
| **1:36–1:47** | Provenance line opens cleanly to 4 rows, then cuts to end card (live URL, public repo, release revision, credits in clean footer text). | Three cases, one field. We do not know the base rate yet. Starcream. Check the claim, after the headlines. |
| **1:47–1:53** | Hold end card with red-block motif (**verify final duration `< 120.0 s` with `ffprobe`**). | *(silent)* |

---

## Appendix A — Complete Pre-Event Research Integration Archive (All 16 Rounds + Dec 10 Suites + `astra_v12.md`)

Retained in full for scientific traceability, provenance, and post-hackathon paper continuity. **Builders implement only Sections 2–6.** `R1/` = `pre-hackathon-research/2026-12-11/`; `R2/`–`R16/` = `pre-hackathon-research/<ordinal>-round/records/`; `M[n]` = line `n` in [pre-hackathon-research/audit/SHA256SUMS](pre-hackathon-research/audit/SHA256SUMS) (`bbf5b2db...`).

### A.1 Neutron Stars & Public Timing Data (Rounds 1, 2, 7, 12, 14 + Dec 10)
- **R12 (`M[429–431]` — Tier 1):** `PSR J0740+6620` Zenodo `4773599` (CC BY 4.0, 500-node `M1`, median `2.079959919839679 M☉`): `pdf_M1` `49.74%` (`49.7369%–50.6531%` cell range; `50.17%` linear; `41.50%–58.72%` across `DMX3.0/6.5/hybrid`; `36.43%` at `2.105`, `24.09%` at `2.13 M☉`). `pdf2D_M2M1` (`54.57%`, `54.5719%–55.7059%`) disagrees by TV `0.0701674` (`0.0923362` on `M2`), threshold gap `≥ 3.9188599449 pp` at `2.08 M☉` after cell movement, and full-grid Hall cut `≥ 41623859519/10^12 = 4.1623859519%` (`cut_supply ≥ 593863457888`, `cut_capacity ≤ 552239598369`, upper `41623859520/10^12`). `pdf2D_M2COSI` (`50.13%`, `49.8475%–50.5918%`) overlaps `pdf_M1` (unmatched `231338–231339/10^12`).
- **R1–R2 (`M[6,8,15–16,238–241]` — Tier 3):** Soft Hebeler analytic extension (`n/n_sat = 1.1u²`, `P = 2.163u³`, `ε = 163.474u² + 2P`), `c_s² ≤ 1/3`, `2.08 M☉`, `Λ_1.4 ≤ 580`, `X=2` pQCD (`2.6 GeV`): `1.46439 ≤ n⋆/n_sat ≤ 1.4669981024171` (99.51% narrower than Dec 10 `[1.46425, 1.99682]`, conditional on this curve). Speed exclusions at `1.50..2.00 n_sat`: `q = 0.338, 0.355, 0.375, 0.395, 0.420, 0.440` (`c_s > 0.6633 c` at `2.0 n_sat`, 373 intervals).
- **R7 (`M[255,262–267,273–275]` — Tier 3):** Koehn hard pressure band shifts bracket to `[1.583394217440, 1.595]` (fixed soft crust) or `[1.583394217440, 1.70]` (variable outer layers). Single-density ceilings: `P(1.61 n_sat) > 10.1`, `P(1.65 n_sat) > 11.5 MeV/fm³`. 32 upper limits exclude `q` up to `0.380` (`2.08 M☉`) / `0.35` (`2.0 M☉`); all 19 fixed-crust tests survive `G/G_0 ≥ 0.99980001`.
- **R14 (`M[140–163]` — Tier 3):** Diffuse stars (`0 < Z ≤ 0.05`, no nuclear core) obey Lane–Emden existence threshold `κ_c(2.00) ≈ 0.00822571`, `κ_c(2.08) ≈ 0.00844362`; at `κ ≤ 0.008` and `n_t = 2 n_sat`, every static star has `m < 1.9497 M☉`; above `κ_c`, radially stable diffuse stars exist (no rotation/tides).
- **Dec 10 (`suite_qcd_phase_boundary` `f00f0c42...`, `suite_heavy_tov` `c84d1df6...` — Tier 3):** Thermodynamic pQCD root `1.9968213524 n_sat`; 4 validated `2⁻²⁵⁶` Python interval-ODE TOV+Love stars (`2.0808 M☉, Λ_1.4 = 578.88`, `c_s² = 167/502` sub-conformal star, Koehn lower star) independently reproduced to 10 digits by SciPy DOP853. *(Never call stellar masses browser-verified.)*

### A.2 JWST Strong Gravitational Lensing (`COSJ100018+022138` F277W — Rounds 1–6, 8–10, 13, 16 + Dec 10)
- **R1 (`M[9–13]` — Tier 1 core + Tier 3 stress):** Stress box `b ∈ [1.19975, 1.20025]″`, `γ₁ ∈ [-0.1785, -0.1775]`, `s=1, C=32`: `26²` excluded (`gap 40106117/10^9`), `28²` fits all 596 rows (`≤ 92.45%` stat, `≤ 92.19%` sys), `30²` fits (`≤ 70.95%` stat, `≤ 54.41%` sys), every convex mixture `(1-t)A + tB` fits, covering rows `9–11, col 27` excludes `28²` (`gap 36813920/10^9`, `T > 0.98449`). Fixed-source `s` optima: `76884297/93308253` (fixed sky), `154082664/190619915` (free sky). Cap stress survives `< 61963623/95139 ≈ 651.295714691` (`26²`) and `77.62` (3-node); sky floor `c ≥ -0.015` alone restores exclusions (`0.09204` for `N=26, s=1`, `0.28911` for `N=28, s=0`); peak `P* ≥ 181901298/1001736396 ≈ 0.181586`.
- **R2–R5 (`M[122–129,186–198,231–237,397–401]` — Tier 3):** 10 extra pixels (`(-13,26),(-10,26),(-7,27),(-1,0),(-5,27),(1,-1),(2,-18),(12,-12),(13,-11),(16,-6)`; R2 added `(2,0)` = 11) exclude `28²` across the full `(250,500)` stress box over all **16 real optical variants** (7 midpoint grids `2²..128²` + exact pixel-area integral × 2 foreground rules, core `[0,0.0001]″`, min gap `1693461/10^9`), while one `30²` scene fits all `6,688` rows (`107,008` checks, `≤ 91.64%`). At the **published scale** (`0.40356±0.002″, -0.1778±0.002`), one `24²` scene fits all `6,688` rows (`≤ 93.70%`).
- **R6 (`M[356–368]` — Tier 3):** Handelman face-polynomial dark-centre theorem (uncapped smooth source dark to `1.032″–1.20″` reproduces any `101²` target under signed PSF); same-negative-mass control `G` vs `G(t)` gives opposite verdicts; for `K(λ)`, the worst-case minimum input peak grows as `Θ(λ^-101)` (square) / `Θ(λ^-85)` (disk/mask), and for the measured data as `Ω(λ^-50)` with upper bound `O(λ^-85)` (exact exponent open); outer peak cap `100,000` forces central peak `≥ 0.122558` inside `0.146266″`.
- **R8, R10, R13 (`M[36–45,380–386,408–417]` — Tier 3):** At published scale and `s=0.544`, original lattice fails even if extended to ∞ (`s* ∈ [0.54686, 0.54718]`, outward) while sliding rows `-¼` spacing (`-3/230″`) admits a `24²` fit (`s* ∈ [0.54157, 0.54194]`, outward). Arbitrary centers need `s ≥ 147815639/287227379 ≈ 0.51462935`; rectangles `s ≥ 0.17858` (exact aligned Sérsic cost `∫ t|g''(t)|dt`); circular profiles `s > 0.27000`; disks+rectangles `s > 0.25253`; tilted `n ≥ 1/3, ρ ≥ 0.90` needs `s ≥ 0.04732`.
- **R9, R16 (`M[220–222,302–323]` — Post-MVP Stretch):** Out of `C(6680,3) = 49,657,296,360` triples, unique triple `(0,-6),(0,-7),(1,-6)` (`68,361,377`) permits zero source under either nominal `B_i` or two-zone `Z_i` direct limits; requiring BOTH forces unique 5-pixel set adding `(-1,-6),(1,-7)` (`343,376`, unique of `276` pairs across `25` supports), surviving shared shifts & 7 differences.
- **R11 (`M[58–62]`) & Dec 10 (`suite_manifest`, `suite_jackpot_and_psf_142`, `suite_dense_pixels_16` — Tier 3):** R11 interrupted history only. Dec 10: 8 Red boxes, 3 Emerald fits, 14 signed-PSF brackets, 98 finite-field bounds (`c_min ≥ 0.4204`), 16 dense-pixel equal-colour scenes (`741,817` pixels).

### A.3 Cosmology, Jackpot & Neutrino Ordering (Rounds 1, 2, 15 + `astra_v12.md` + Dec 10)
- **R2 & R15 (`M[76–109,232,242]` — Tier 2 light card):** DESI DR2 + Pantheon+SH0ES (`1,657` SNe, no assumed late-time expansion shape): changing only the six transverse predictions moves `Δχ²` from `14.71094` (single `z`) to `19.02668` (uniform `±0.04`), `2.97116` (adjustable `±0.04`), `10.50620` (fixed mean `±0.04`), `10.21879` (shared law B), with universal outer enclosure `[2.2197788092, 32.6105004961]` (`[2.21, 32.62]` outward) for shared, centered responses.
- **R1 (`M[4,5,7]` — Tier 3):** Curvature raises flat `14.71094` slightly to `14.72363`; calibration offsets `0.0361 / 0.0802 / 0.1244 mag` lower cost to `9 / 4 / 1`; EDE vs CPL ties occur near `0.074897` (`main-194`) and `0.075028 mag` (`main-323`), respectively (rankings differ at exactly `0.075`; `0.016` scalar gap vs `0.53` quadrature change).
- **`astra_v12.md` (`M[23]` — Tier 3):** Switching theorem giving sharp jointly convex `(q_i, m_i)` observable set for `-1 ≤ w ≤ w_max` fluids (closure of smooth canonical fields for `G=6, V≥0`), plus smooth canonical field achieving `χ² = 12.343673`. Dec 10 all-13 DESI non-phantom `χ² ≥ 39.7046271192` (no `p`-value claim); EDE `main-323` (`H_0=73, S_8=0.840, n_s=0.998, f_EDE=14.44%`, omits ACT/SPT primary & weak lensing).
- **Jackpot (`suite_jackpot_chromatic_35` `ce168f17...`, `jwst_12088_preregistration.json` `f71b326c...` — Tier 3):** `SDSS J0946+1006` (`F814W ≤ 2.644 / 1.326 µJy`, `F160W ≤ 4.289 / 2.544 µJy`) admits both `0` and `0.65 µJy` → **`? Unresolved`** (ban `"1/9 significance"`); local JWST 12088 forecast (`F200W: 1.113–1.709 µJy`) has no independent timestamp yet.
- **Neutrino Ordering (`R1` `M[14]` — Tier 3):** Exact hypergeometric integer sums (`13440 = 672/0.05`) put `516/672` fixed simulation cases above `CL_s = 0.05` (simulation uncertainty only); Dec 10 PR4 check (`CamSpec NPIPE 143×143 TT, ℓ<980`, foreground at cap 50) remains unaudited and excluded.
