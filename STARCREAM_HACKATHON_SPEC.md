# Starcream · Blind Spot 2026

**[Kickoff Quickstart](KICKOFF_QUICKSTART.md)** · [One-page PDF](KICKOFF_QUICKSTART.pdf) · [Declared inputs](pre-hackathon-research/DECLARED_INPUTS.md) · [Research index](pre-hackathon-research/README.md) · [Final audit](pre-hackathon-research/audit/REPORT.md)

**The player’s question**  
Can two different skies fool the same telescope? Could a star support its own weight? Try the rules before choosing the question.

**The researcher’s question**  
Which conclusions survive a change in an assumption or an additional measurement? How can another person verify the answer?

**Status**  
Pre-event research and design, 11–12 December 2026. This is the single working specification. Earlier build orders are superseded. There is no selected game yet. The owner will play short 3D versions after kickoff before choosing. All calculations in this document predate kickoff. Browser behavior and performance are design targets.

[Start](#1-start-here) · [Game trials](#2-the-game) · [Optics](#3-from-galaxy-to-detector) · [Proofs](#4-what-a-verdict-means) · [Lens results](#5-the-lens-experiment) · [Blind test](#6-the-blind-test) · [Other missions](#7-the-other-missions) · [Build](#8-build-and-release) · [Demo](#9-show-the-result) · [Records](#10-research-records)

## 1. Start here

Build several short games in one 3D browser scene. Let the owner play them before selecting a direction. The following example explains what the lens data make possible. The game can produce a galaxy that fits, a checkable reason that none can fit, or a precise account of what remains unknown. A researcher can download the same evidence and check it independently.

### What changed in the research

- **Choose after play.** [Six trial games](#2-the-game) share the 3D instrument. Each has a paper round. Give the owner every playable version before choosing a direction.
- **At the published lens scale** a single 24 × 24 source fits 6,680 pixels and eight differences. The [area and midpoint checks](#average-the-light-over-each-square) cover a closed range of lens settings. The [dark-centre theorem](#can-a-dark-centre-produce-any-image) explains why a finite signed response can admit extreme alternatives if the model has no brightness or size limit. A [separate bound](#where-the-data-require-light-without-a-source-grid) quantifies the outer light needed to leave a central region dark. It gives a lower limit on the integral of source brightness under one explicit outer limit.
- **At a tighter error limit**, [moving the grid by a quarter of one spacing](#moving-the-grid-can-change-the-verdict) changes a rejection into a fit. Extending the original grid without limit cannot fix the rejection. This comparison holds at the printed lens settings.
- **Move each component separately.** The [test for arbitrary centres](#let-every-source-component-move) still rules out half the systematic allowance at the original width. With uniform detector-area means, a [separate result](#circular-and-tilted-galaxies) covers circular galaxies of every positive Sérsic index. It also bounds the effect of tilting an elliptical galaxy.
- **Which detector pixels matter?** Under either of two error rules, [only one triple](#which-pixels-must-be-removed) permits a fit with zero source light. Enforce both rules on every retained pixel and the minimum becomes five. The five-pixel set is also unique. These tests use the open image and fixed error limits.
- **In the lens stress test** the 28 × 28 source model fits the central observations at four rays per pixel. [Ten extra pixels](#ten-extra-pixels-over-the-full-range) exclude it across the entire test rectangle. One new 30 × 30 source fits the larger field at seven sampling levels and with light averaged over each pixel. [Four extra pixels](#ten-extra-pixels-over-the-full-range) suffice on a smaller rectangle. The stress test uses about three times the published lens scale.
- **Neutron stars.** [One pressure limit](#what-a-heavy-star-requires-at-a-single-density) can rule out a massive static star under the stated speed cap. [Let the outer material vary](#how-far-can-pressure-stay-inside-a-band) and compare the answer with the [pulsar timing data](#what-does-the-pulsar-mass-measurement-say). The result depends on the assumed outer layers and on the mass threshold.
- **Diffuse and dense stars.** A [separate comparison](#when-does-a-diffuse-star-change-the-mass-limit) explains how a low-density pressure ceiling can decide whether a star of a specified mass exists. Its diffuse examples need no nuclear core.
- **Cosmology.** The [measurement response](#how-the-measurement-changes-the-cosmic-ruler-result) changes the inferred cost of a long ruler. Using the same redshift interval with different weighting assumptions can move the result in opposite directions. [Fixing the mean](#keep-the-mean-redshift-fixed) changes the difference of two separately optimized scores from 2.97 to 10.51 in one test. A separate bound applies to every shared response with that mean.
- **Reproducibility.** The [research registers](#10-research-records) separate scientific results from the pre-event software. The event build starts fresh. Declare every prior input and all uses of earlier software.

### Choose a reading path

- **At kickoff** read this section, [the playable trials](#2-the-game), [the new event experiment](#measure-something-new-at-the-event), and [the schedule](#clock).
- **For a technical review of the original lens result** follow [the main result](#the-result-to-build-around), [the three nodes](#where-the-light-must-be), [the counterexample](#remove-the-cap-and-try-to-break-the-result) and [the proof contract](#4-what-a-verdict-means).
- **For the research programme** start with [the blind test](#6-the-blind-test), [cosmology and neutron stars](#7-the-other-missions), then [the records](#10-research-records).

**The original lens experiment.** With a fixed amplitude limit and error model, the same 588 James Webb Space Telescope pixels and eight differences rule out all allowed sources on a 26 × 26 grid and admit a source on a 28 × 28 grid. Only the permitted source area changes. At least one of three specified edge nodes must carry light in the capped model. Relaxing both the amplitude and sky restrictions restores a smaller-frame fit at one point. The game lets a visitor discover why each statement needs its assumptions.

### Why this matters

1. **Importance.** A choice of source model can produce a false signal of dark matter structure. [Ephremidze et al.](https://arxiv.org/abs/2502.18571) report a candidate of about ten billion solar masses that disappears with a different source model. [Euclid DR1](https://arxiv.org/abs/2611.15883) reports 15,072 high-confidence lens candidates. Small errors in an analysis method can affect which objects researchers study next. These are candidates. The number of false detections among them is unknown.
2. **Who already works on it.** [COWLS](https://github.com/Jammy2211/COWLS_COSMOS_Web_Lens_Survey) releases images and lens models. [PyAutoLens](https://pyautolens.readthedocs.io/en/latest/_modules/autoarray/inversion/pixelization.html) reconstructs pixelized sources. [PixeLens](https://academic.oup.com/mnras/article/383/3/857/1033793) uses linear lens constraints. [Stanley et al.](https://arxiv.org/abs/2111.01091) and [Batlle et al.](https://arxiv.org/abs/2310.02461) study bounds in inverse problems. These methods infer causes from measurements. The specific gap in the examples we reviewed is a small, portable proof attached to an individual verdict, with a way to change its assumptions and see exactly when the proof stops working. Claim that narrow contribution. No priority claim is necessary.
3. **What 24 hours buys.** A working test on one real observation, an independent browser checker, and a downloadable record. A judge should be able to change an assumption, reproduce a decision, and detect an altered record without installing an optimizer. Measure how long this takes. Do not claim a survey-wide improvement from one lens.

### Evidence for the gap

The closest comparisons matter more than a general claim about astronomy. A search on 11 December covered interactive lens simulators, positive source inversion, source-grid systematics and checkable exclusion bounds. [Caustica](https://cianmroche.github.io/assets/caustica/) lets visitors move a mass and watch arcs form. Researchers have studied [source-grid errors](https://arxiv.org/abs/1408.6297) and [automated detection of unphysical reconstructions](https://academic.oup.com/mnras/article/503/2/2229/6133451). These are close precedents. The reviewed examples did not show this combination of a real observation, a whole-range impossibility proof, a fitting counterexample, and a playable way to change one source boundary.

At kickoff, test that claim against the closest releases again. Record the search terms, date, links, exact feature checked and any counterexample. Credit overlap. If a tool already covers the full comparison, demonstrate the extra value of this event’s specific experiment. Be precise about the audience. A student can learn why a failed fit proves little. A lens researcher can test whether a reported exclusion survives one particular modelling choice.

The stellar problem asks how a small core can support a very massive star. Trial E lets the player test that question with mass limits. In B the player decides where to look for a predicted image. C and F explore the motion of simulated images. The static telescope image supplies no measured travel time.

### Event clock and declaration

The [organizer’s page](https://www.blindspothack.io/) lists **12 December 2026, 18:00 London time to 13 December, 18:00 London time**. These are 06:00 Anywhere on Earth, UTC−12. London is on GMT. Check the final brief at kickoff.

- Start a **new public repository after kickoff**. Keep the full history. Do not initialize it in this research folder. Record the actual phrase, the time and its connection to the experiment in the first commit. Make that connection visible in one player action and in the final evidence record. If the phrase changes the problem, adjust the mission before writing the opening scene. Check that the team registered by 9 December at 23:59 UTC−12. Each participant must be 14 to 20 years old and must not have started university. The team can have one to four people. The organizer requires team formation before registration. Keep personal information out of the repository.
- The organizer permits declared previous code. Only event work earns build credit. The default here is a fresh client, checker, game assets, tests, export and phrase-specific experiment. Use the existing observations, equations, numerical witnesses and negative results as declared inputs.
- Keep a ledger from the first commit. For each item give its origin, date, author or AI tool, source URL or revision, license, digest, purpose, changes and whether it predates the event. Separate third-party libraries, earlier research, reused code, event code and generated assets. Include older code run offline to produce new numbers. If any prior code is needed, identify it before use and isolate it from new work.
- Do not copy the old package, experimental programs, browser sandbox, tests or installed project into the new project by default. Use an explicit list of data files. Do not copy a directory recursively. A clean installation must work without the researcher’s private paths or editable Python installation.
- Show the same origin labels in the game, repository, download and video. Disclose Codex, GPT-6.3 Astra, the research subagents, Gemini 4 Neon through Antigravity, Claude Opus 5.5, Claude Fable 5.2 and any other tools actually used. State what each tool checked. Distinguish review requests from completed reviews. Keep the event history of failed tests and corrections. Use only public inputs with appropriate credits and terms.

Suggested disclosure, to edit against the final ledger

> Before kickoff I prepared the research questions, mathematical results, data selections, numerical examples and design specification with AI assistance. The original research software predates this event. The attached ledger identifies each reused artifact. The event history shows the new work and the way it uses the kickoff phrase.

### The first release decision

Keep the selection open until the owner has played the trials. An unsealed observation, simulation or stellar proof can support each route. Keep the held-out F410M filter sealed unless section 6 passes in full. The entire release must work without opening that filter.

## 2. The game

### How to choose

The game is undecided. The descriptions below show what each game could become. Start with the [first playable builds](#first-playable-builds). Use one model of the instrument and several sets of rules. Make the first version of each short enough to retry. Put all of them on one selection screen after kickoff. The project owner plays each one before choosing. Keep the other versions accessible during development. Do not infer the choice from a score, a design review, or the order below.

### The shared scene

The instrument has five parts. A frame holds a field of light sources. A glass ring locates the foreground lens. A movable plate shows the detector. Four shutters expose parts of the frame or the plate. A wheel with two handles selects a measurement or controls the simulation. These parts stay in the same world. The camera, rules, objectives, timing, sound and control response can change. Mark the active plane on each shutter. An image mask and a source boundary have different scientific meanings.

- Keep a single coordinate system, lens mapping, telescope response, lighting setup, sound set, camera controls and replay format. A game selects the movable object, legal actions, information visible to the player, a win condition and a reset state. At reset, remove old timers, highlights, sound, keyboard actions, undo history and pending checker results.
- Give each trial a start, a choice with a consequence, a way to lose or improve, a finish and immediate retry. Use the same simple shapes, lighting and sound cues in all six trials. Add custom art and music after play. Let a player switch games in one action. Start each test from the same saved seed on a new device.
- Show the origin of each scene. **Observed** means an actual measurement. **Reconstruction** means a scene that predicts measurements. **Simulation** means an invented challenge with known rules. A visual score cannot certify a scientific result. Keep the mathematical checker independent of every game.
- Use a shared **What did I just learn?** action after a round. Return to the exact decision in slow motion. Show what changed, which observation can distinguish the alternatives and what remains uncertain. One action returns to the start of the next round.

### Play before choosing

Run the paper rounds below now if useful. They contain no event code, art or unpublished observations. Keep the solutions hidden until the end of each round. Use a coin, paper and a pencil. The paper tests check the rules. Reserve the choice of game until the 3D controls are playable.

During the event, give each version a 60–90 second first play and one optional retry. Reverse or rotate the order for the next person. Test at least one session on a phone. Give no tutorial beyond one action prompt. Ask which game the player wants to play again before showing any rankings.

Record the first voluntary action, time to the first meaningful decision, restarts, voluntary replays, points of confusion, and the player's explanation of the evidence. After a lens reconstruction, ask whether a win identified the real galaxy. An incorrect “yes” identifies a scientific communication problem. Repair any trial that rewards a false claim. Compare fun, clarity, control, scientific honesty and time to finish. Give the owner the controls for the final choice. If the owner is away, work on shared features and preserve every trial.

### A · The Missing Edge

Play only through the first successful solution in the short trial. Keep the full two-minute walkthrough and explanation available on demand.

**Can you rescue a rejected lens model without changing a single measured pixel?**

Build one instrument in orbit. Give it a square brass source frame, a foreground galaxy and a glass detector. Put the observer on the detector side. At first the three planes line up. The real F277W image fills the screen. One pull on a handle moves the camera to the side. The planes separate in perspective. The image on the detector stays fixed. The player can see the assumption that limits the size of the source.

Use this moment to teach one distinction. The frame limits where the model permits light to originate. It is a mathematical choice. It is separate from the telescope aperture, the observed field and the resolution.

| Play time | What the player does | What the instrument shows |
|---|---|---|
| 0–15 s | Pull the handle. Select one bright detector pixel. | A small bundle of paths runs back through the lens. The source frame comes into view. Label the planes once. |
| 15–35 s | Move a knot of light inside a 26 × 26 frame. Hold to compare the predicted arc with the observed arc. | Several images of the knot move together. If a row fails, say “This sky failed. Another might work.” If only a preview exists, say “Preview”. |
| 35–55 s | Pull **Test every sky**. Select one illuminated detector sample. | Positive and negative weights light in different patterns. Two stops on a gauge show what the data require and what the model can supply. The gap is 0.040106117 in weighted units. The checker explains why it cannot close. |
| 55–75 s | Predict the smallest working frame. Choose 28, 30 or neither. Slide the frame out by one step on all four sides. | The old nodes stay put. A single border of 108 new nodes appears. The original proof no longer covers the new choices. Clear the verdict. |
| 75–100 s | Select **Load one solution**. Follow the light from the new edge through the lens. | The example passes 588 pixel checks and eight difference checks. Show the largest error as a fraction of its allowance. The same scene works for the entire tested range of lens settings. |
| 100–120 s | Close the right edge. Open it again. Explain which assumption changed. | The gauge and the solution demonstrate opposite outcomes. Zoom in on the three required positions. Let the player block them as a group. Offer **Check the evidence** and **Try the shutters**. |

The last move has a reason. The proof in section 5 forces some light onto at least one of three adjacent nodes. An example alone would only show where one reconstruction put it. End the first round with **“We changed the frame. The telescope recorded the same sky.”**

**Paper round with the original observations.** Start with 26 nodes per side. Spend one brass token to add a complete border. You have two tokens. Your goal is a verified fit at the lowest cost. At 26 the detector needs at least 0.052781125 weighted units. Your source can supply at most 0.012675008. At 28 a proposed scene uses at most 92.4458% of its statistical allowance and 92.1876% of its systematic allowance. The checker has already passed the amplitude and sky checks. The proposed 30-node scene also works. How many tokens do you spend? Assume the same errors throughout. A rival covers rows 9 to 11 in column 27 of the 28-node frame. The remaining source nodes and all 13 foreground terms together can supply at most 0.025822624. The data require 0.062636544. Keep the 28 × 28 frame. Can any other reconstruction win with those three nodes covered?

### B · The Ghost Image

**Search and deduction.** Someone has supplied a beautifully fitted reconstruction. You have two exposures to test it. Each exposure reveals a patch of the real detector outside the original fit. Find a patch where the predicted image should be visible but the actual measurements disagree.

Start inside the bright central arc. Drag a pin around it. Trace the corresponding rays to a proposed source and forward to its other images. A narrow illuminated outline marks the next predicted patch. The wheel changes the field radius. The player decides which two patches to inspect. A small exposure animation burns the real data into the plate. Leave the predicted outline visible. Show the measurement, prediction, error allowance and signing convention for the difference.

An exposure costs one of two charges. The player can reject this particular scene with one verified failed row. A player who sees two passes can only report that the inspected patches agree. Award a higher score for finding a smaller sufficient set of measurements, or for withholding judgement when the evidence runs out. Unlock the wider-field proof separately. This is a replay of archival analysis. No visitor can expose a sealed observation.

**Paper round.** Three simulated patches have predicted brightness intervals [8,9], [2,4] and [1,2]. A reading of x gives the interval [x−1,x+1]. Choose up to two patches to check against a scene that predicts a bright extra image. Choose your first patch before revealing its reading. Use the second charge only if needed.

<details><summary>Expose patch A</summary>Reading 2.</details>

<details><summary>Expose patch B</summary>Reading 3.</details>

<details><summary>Expose patch C</summary>Reading 2.</details>

Did you disprove this reconstruction? Did you disprove every possible source?

**Replay with the observation.** Give the player six detector pixels in rows −1, 0, 1 and columns −7, −6. Cover the smallest set that allows a fit with only the foreground galaxy. First apply the nominal limits. Then require the same fit to meet both sets of limits. For a wrong choice, trace a surviving weighted test back to its control pixels. For a winning choice, show the remaining image and its largest error fraction. Allow a reset without changing the original error limits. The [proof](#which-pixels-must-be-removed) also checks choices outside the six displayed pixels. One local defect could remove several of them.

### C · Echo Pilot

**Timing and spatial control.** Ride with a pulse of light. One source produces two images with different travel times. A mechanical gate on the detector opens at two positions. Move the source, line up both images, and release the pulse so both arrive during their openings. The first image can be long gone when the second appears.

The first level has a stationary source and one launch button. A ring of ticks shows when a gate will open. Hold to slow the clock. Release to launch. In later rounds drag the source across a simulated caustic, a boundary where the number of images changes. Learn to follow image pairs as they approach one another. Switch to a fixed overhead view for touch. Reward repeated accurate arrivals. Missed light leaves a brief path showing whether the error was in position or timing.

Use an idealized simulation with explicit delay units. Use the two teaching delays per rail for the trial. Label them as invented. If selected, compute the images and delays for a small set of source positions during the event. Calculate relative delays from differences in the [lens arrival-time surface](https://arxiv.org/abs/1605.05333). Display an accelerated clock. Never infer time delay from the drawn path length. Provide an untimed mode that advances one tick at a time. The real F277W image is a static observation. This game supplies no measured time delay.

**Paper round.** A wheel has eight ticks numbered 0 through 7. After 7 it returns to 0. The first image must pass gate 1 at tick 1. The second image must pass gate 2 at tick 4. The near rail has delays 2 and 6. The far rail has delays 3 and 6. Choose a rail and one launch tick so both images arrive on time. On a replay, move the second opening to tick 5.

### D · Counterfeit Sky

**Construction and bluffing.** Two players sit at opposite ends of the same instrument. The maker has two moves to build a second sky that looks identical through a blurred detector. The observer has one move to change the measurement. A solo player faces a recorded opponent with a fixed choice of source.

The maker moves light between source nodes while keeping total amplitude fixed. Both predictions appear on the same plate. A press switches between them. A visible difference returns the light to its last valid position. Hide the maker’s edits from the observer. Let the maker claim which side of the frame stayed unchanged. The observer then chooses a sharper view of one cell. Play three rounds in each role. The maker wins if both scenes still fit that test. The observer wins by producing a verified discrepancy. Swap seats immediately. A pair of visibly different galaxies that still fit the same measurements is the reward.

Start with a small simulation that supports exact sums. Use the two stored dense solutions for a research replay only after restoring all their foregrounds and shifts. They both satisfy the original allowances. Their predicted detector values need not be identical. If an added observation rules out both, report both failures. Never call the surviving scene the true galaxy.

**Paper tutorial with an open test.** Four source cells start at [3,1,1,3]. The detector sees only sums of adjacent pairs [1,2] and [3,4], both equal to 4. Transfer one unit at a time within either pair. In two transfers, make a different nonnegative sky. Before seeing the new sky, the observer marks one cell to measure exactly. The maker sees the marked cell. Can the maker change both pairs without being caught? Can the maker instead hide both transfers in one pair? For competitive play, the observer chooses a cell after the maker commits and makes a claim.

### E · The Last Stable Star

**Strategy under pressure.** Replace the source disc with a cutaway of a neutron star. The same wheel sets the density at which the unknown core begins. The frame becomes a radial ruler. The four shutters expose concentric layers. Each layer carries a lower bound on the mass it must contain.

Choose where to inspect a hypothetical star. Spend one turn tightening the bound on the outer material or the core. The available room for the unknown interior changes. Show a range for the possible improvement before each inspection. Reveal the exact gain after the choice. Offer another turn when a first inspection leaves the result open. The player wins by exposing an impossible mass budget or exhibiting a permitted star, using as few inspections as possible. A trial with no contradiction may still be unresolved. A red glow means a contradiction in the assumed model. It cannot represent physical collapse.

For the trial, use the two teaching regions below. For a possible full version, use three recorded compactness intervals and a few stages of a checked calculation. Replay stages in the required order within each interval. Let the player decide which interval to investigate. A winning proof about all stars needs every interval. The complete record stays available in the evidence view. The animation illustrates static comparisons. It is not a time-dependent simulation of a neutron star.

**Paper round.** In a teaching example the total mass budget is 100 units. The inner and outer regions require at least 61 and 35 units. A single inspection can raise the core minimum by 4 or the outer minimum by 5. Which inspection proves impossibility? What can you conclude if the two minima sum to exactly 100?

### F · Thread the Fold

**Continuous steering.** Your finger controls one light on the source plane. Two images respond on the detector. Fly both through moving gaps between the four brass shutters. Narrow the pair to clear a pinch point. Spread it again to take the outside openings. One hand controls both images. Touching a shutter breaks the streak. Release the finger to pause. Reset the next gate immediately after a miss.

Use an idealized [local fold model](https://arxiv.org/abs/astro-ph/0112531). In normalized coordinates, let a source at (u,v) produce two local images at (u,+√v) and (u,−√v) for v > 0. As v approaches zero, a small change in the source produces a large change in separation. The pair merges at zero. At v < 0 this local pair disappears. There can be other images elsewhere. Hiding the pair cannot count as clearing a gate.

Design a reachable path in source coordinates first. Map it to the detector and add clearance for each image radius, the input sampling rate and mobile controls. Use a fixed simulation step and check the entire crossing of the gate. Test the reference path on both sides of the fold. Give a slow-motion replay of the first miss. The highest score requires both images to clear every gate. Provide an untimed mode with one gate at a time.

**Paper round.** The wheel can set v to 1, 4 or 16. The upper opening accepts y between 2 and 4. The lower opening accepts y between −3 and −1. Both endpoints count. Which setting passes both images? Now move the openings to [1,2] and [−1.5,−0.5]. Find the next setting.

### First playable builds

Use one 3D scene. Each trial gets one level, one decision with a visible consequence, a result and a retry. Use the same camera, rings, plate, shutters, timer and controls. Give every trial the same simple finish. Save the detailed foreground galaxy, stellar cutaway, custom sound and extra levels for the chosen game.

| Hours from kickoff | Work | Test |
|---|---|---|
| 0–2 | Read the phrase. Start the new project. Build and deploy one instrument with view, input, restart and result controls. | Change view, take an action, reset and switch rules without losing control. |
| 2–4 | Build the three pairs below in parallel if possible. Let the owner play completed trials immediately. | At hour 4 identify missing decisions, broken controls and slow resets. Remove optional features from all six. |
| 4–6 | Complete the missing mechanics. Join the six trials on one screen. Test replay and a phone control path. | Each trial must let the player cause at least two different outcomes. |
| 6–7 | Give the owner each trial with no narration. Allow a replay and record feedback. | The owner can choose, combine two games or defer the decision. |

| Shared parts | First game | Second game |
|---|---|---|
| Frame and observation plate | **A.** Spend a token on a border. Block the three edge nodes and retest. Use the recorded decisions. | **B.** Move a pin. Spend two charges on three simulated patches. Decide whether the proposed sky failed. |
| Moving gates and clock | **C.** Choose one rail and time a launch on the eight-tick clock. Show both arrivals. | **F.** Drag one source. Steer the pair through two moving gates. Use the local fold rule. |
| Four cells and the wheel | **D.** Move two units and let a second player inspect a cell. Hide the first player's changes during the choice. | **E.** Select one of two rings to inspect. Show the required mass and remaining capacity. Vary the gains on replay. |

The times are targets. If a trial is late, use its simplest rule on the 3D instrument. Cut optional missions and film effects first. Keep all six trials. Never count a paper answer, a recording or an automatic animation as the owner's play. While selection is pending, finish the shared evidence view and the new scientific experiment.

Each first round can use a single purpose-built level. A hybrid needs one clear action that joins its parts. For example, a player who built two convincing skies in D can turn the instrument around in B and buy a measurement that distinguishes them. Do not require a player to complete six unrelated tutorials.

### Paper round solutions

<details>
<summary>Open after play. The six solutions follow.</summary>

These examples use teaching numbers except where marked as observations.

- **A.** Spend one token. A 28 × 28 frame is the first that works under the original cap, full systematic allowance and central mask. The three covered nodes leave a gap of 0.062636544 − 0.025822624 = 0.036813920. At least one of the three must contribute on the dense mask. A different sky cannot avoid all three. The proof leaves the individual choice open.
- **B.** A reads [1,3], disjoint from [8,9]. B and C overlap their predictions. Checking A rules out that particular scene. Checking only B and C leaves the scene undecided outside those two patches. None of these checks alone excludes every source.
- **B, observation.** Cover (0,−7), (0,−6) and (1,−6). They form an L. With both limits, also cover (−1,−6) and (1,−7). Only (−1,−7) remains visible in the six-pixel display. The fits still have to pass every retained pixel in the full field.
- **C.** Launch on the far rail at tick 6. The arrivals are 9 and 12, which wrap to 1 and 4. For the replay use the near rail at tick 7. The arrivals are 9 and 13, which wrap to 1 and 5.
- **D.** Changing both pairs reveals the change at the marked cell. Two transfers in the unmarked pair can convert [3,1] into [1,3], or the reverse, without detection. The two sums and the marked value are unchanged.
- **E.** Inspect the outer region. The least required mass becomes 101. The core inspection would give exactly 100. Equality gives no strict contradiction and provides no example of a star.
- **F.** Set v to 4 for images at +2 and −2. Then set it to 1 for images at +1 and −1. A setting of 16 would put the lower image outside the first opening.

</details>

### Controls for the research view

- For a lens experiment, offer three research goals. Find a contradiction. Produce a surviving scene. Identify a necessary part of that scene. Each earned mark opens the evidence that earned it. Reward a correct **Unresolved** answer when the information runs out.
- Give the player a move history, undo, reset and a way to retry a prediction. The instrument never changes an error limit to help the player win. Keep the score independent of numerical tolerances. Let visitors share a replay containing choices and input digests.
- In free play, allow the player to paint, dim or move light. Show the amplitude total and peak residual. Compress repeated edits into one history step. A ghost overlay can show where the stored solution puts its light. Loading a solution replaces the whole scene, including the foreground, sky and nuisance shifts. Explain this before the swap.
- The research view opens from any verdict. Show the real cutout, prediction, signed difference, detector weights and source on common coordinates. Keep the image stretch fixed while comparing. Let a visitor jump from the limiting measurement to its two endpoints, weights and error terms. Offer an unaltered linear display. Mark any magnification or contrast enhancement.

**An optional round for any lens trial.** Lock the measured image and lens settings. Give the player a choice between adding more nodes and sliding every node by a quarter spacing. Show the [two verified thresholds](#moving-the-grid-can-change-the-verdict) only after the player chooses. At s = 0.544 reveal the result by keeping the telescope fixed and moving a translucent source lattice. Show the residual before and after refitting. An interpolated frame is only a preview. A verdict belongs to one of the checked endpoints. Ask the player which choice changed the allowed galaxy models.

### Art, motion and sound

Make the frame the one detailed object. Use black enamel, worn brass, pale ceramic bearings, etched ticks and one small serial plate carrying the observation ID. Give the four shutters independent pivots. A narrow reflected light crosses each bevel as the shutter seats. Keep the real observation brighter than the scenery. Render the single band in greyscale or label a false-colour mapping. Use distinct line patterns for the two signs. Reserve warm copper for the active calculation.

Build a real 3D scene with perspective, occlusion and depth. Render the predicted arc from ray coordinates. Keep the observed image on a separate fixed texture. Clip the illustrative rays to the three planes. Change their direction at the lens plane. Label the distances and travel times as schematic. Draw the brightest paths on demand. Do not simulate data with a deformation of the observed texture.

The opening camera turn lasts about 1.2 seconds. Ease to a stop at the side view. A shutter clicks once at each detent. Map the two gauge stops to two tones. End a checked fit with a short chord. Start sound only after input. Mute, reduced motion and captions preserve every cue. In reduced motion, switch views directly.

Keep one instruction and one primary action visible. Use drag or arrow keys for a selected light, Tab to reach controls, Enter or Space to activate, and Escape to close detail. Give touch controls at least 44 CSS pixels per side. Tapping a position must work without dragging. On narrow screens use a fixed side view with a switch to the detector. Read out completed checks in text. Never require colour, sound or a precise camera angle.

### Performance targets

Aim for a first playable transfer under 3 MB compressed. Load additional evidence and missions on demand. Aim for a first interaction within 3 seconds on a 10 Mbit/s connection, 60 frames/s on the M1 and 30 on a recent phone. Reduce render resolution, background particles and ray count before changing scientific sampling. Cache static textures. Recompute the preview when inputs change. Use one render pass for the opaque scene and a small transparent pass for the rays. Test a flat 2D view that retains all controls and the checker. These are targets until measured on the release build.

## 3. From galaxy to detector

A nearer galaxy bends light from a more distant galaxy. One bright region of the source can appear in several places. Gravitational lensing preserves surface brightness in this model. Stretching the image can still change its total flux. Show the same source feature at the ends of the corresponding rays.

### Geometry for a new implementation

Use the published COSMOS-Web Lens Survey (COWLS) target **COSJ100018+022138** in the James Webb Space Telescope (JWST) F277W band. Work in native image units. The discovery headers do not establish an absolute flux scale. Keep array coordinates in row, column order. For the archived convention increasing row increases sky y. Flip display coordinates once. Keep angular units in arcseconds. A screen pixel and a detector pixel are different units.

1. Let i,j be row and column offsets from the central pixel. For subpixel offsets h,k in {−¼,+¼}, use y = 0.06(i+h) − o_y and x = 0.06(j+k) − o_x. For these rays use (o_y,o_x) = (−0.0320002439118, −0.01593327260276) arcsec, as recorded for F277W. Subtract the lens centre (−0.029, 0.080) to obtain dy, dx.
2. Use ellipticity components (0.128, −0.253). Put e = √(e₀²+e₁²), q = (1−e)/(1+e), φ = atan2(e₀,e₁)/2, f = √(1−q²). Rotate (dx,dy) by −φ to get (u,v). Put ψ = √(q²u²+v²+10⁻⁸), and a = 2bq/[(1+q)f].
3. Rotate (a atan(fu/ψ), a atanh(fv/ψ)) back by +φ. This is the deflection of the softened isothermal ellipsoid. For the round limit use b(dx,dy)/√(dx²+dy²+10⁻⁸). Add the shear deflection (γ₁dx+γ₂dy, γ₂dx−γ₁dy). Subtract the total from (x,y) to find the source position. Here b is a lens scale, not a measured dark matter mass. γ₁ and γ₂ describe the distortion from the environment. Keep γ₂ = 0.02095511620674982 for the reference slice.
4. On each source axis use centred nodes with spacing hₛ = 1.2/23 arcsec. A node at p contributes max(0,1−|x−p|/hₛ). Multiply the two axis weights. Average the four rays. Keep the taper one spacing beyond the outer nodes. Never stretch a small grid to fill a wider one.
5. Add 13 nonnegative elliptical foreground Gaussians. Start again at the detector offsets i,j. Do not apply the source ray offsets o_y and o_x to the foreground. For each pair a,b′ in {−2,−1,0,1,2}² set Y = 0.06(i+a/5) + 0.00760 and X = 0.06(j+b′/5) + 0.01460 arcsec. With θ = 1.46573 radians, set X′ = X cos θ − Y sin θ and Y′ = X sin θ + Y cos θ. Use r² = X′² + (Y′/0.46839)². For each index m = 0,…,12 use σ = 0.02 × 300^(m/12) arcsec. Average exp(−r²/(2σ²)) over the 25 samples. Multiply each mean by its own coefficient.
6. Convolve with the full signed 71 by 71 point spread function (PSF). A PSF describes the response to a point of light. Normalize by its signed sum once. Retain all 349 negative samples. For an output offset (i,j), kernel index (p,q) reads input (i+35−p,j+35−q). Use the required 35-pixel border. Add a constant sky level after convolution.
7. Use the [frozen observation mask](experiments/jwst_lensing/bank.json). It has 140 detector samples and eight differences. Rebuild each difference from its two samples. Exclude masked galaxies, nonfinite values, the −99 sentinel and nonpositive noise estimates. Never describe this selection as the whole image.

The [coordinate tests](experiments/jwst_lensing/diagnostics.json) give asymmetric reference points and the source positions of the four catalogue marks. Verify handedness, zero deflection, a unit impulse through the signed PSF, a constant image and the sky cancellation in every difference. A point plotted on an extended arc need not identify the same source feature as a point on another arc. The archived common-point test **failed** at 0.03 arcsec. Keep the failure visible. Do not tune the orientation to make those four marks coincide.

**Check the foreground before convolution.** With i = j = m = 0 and a unit coefficient, the mean should be about 0.264532707711. Reusing the source offsets gives about 0.039929624337. For i = 1, j = −1 and m = 3, the expected mean is 0.421403604907. Use these rounded values to find implementation mistakes. Keep full precision for the proof.

**Check signs before interval arithmetic.** The archived routines `hats` and `hats2` assume 0 ≤ b_min ≤ b_max and γ₁_min ≤ γ₁_max ≤ 0. All their recorded boxes satisfy these restrictions. Reject any other box before using those formulas. For a general implementation, multiply each pair of coefficient and parameter intervals at all four endpoint combinations. Round the smallest product down and the largest up. Sum the resulting bounds outwards. Test a positive shear, a negative shear and an interval crossing zero before using this extension.

### Error model

Retain the reference [measurement procedure](experiments/jwst_lensing/REPORT.md#physical-assumptions-and-error-budget) for a like-for-like comparison. The 676 sky patches estimate variation away from the lens. The pixel bounds use a factor of 4.35. The eight differences use 3.30. Add local noise variances to the corresponding empirical sky variances. For each pixel the systematic allowance is 0.08 plus 0.1 times the largest absolute difference from an axial neighbour. A difference uses the same two systematic shifts as its parent pixels. Store numerical rounding separately.

These are conditional allowances. Their applicability near the bright lens requires validation. Do not give the result a measured confidence level. For a stress test, change only the named allowance and leave the other quantities fixed.

## 4. What a verdict means

One result belongs to one observation, one set of assumptions and one proof. Changing any of those inputs invalidates the displayed result until the checker finishes again.

| Display | Required evidence | Meaning |
|---|---|---|
| Cross · Excluded | A verified strict contradiction | Every source in the stated class fails these constraints. |
| Solid disc · Fits | One verified nonnegative source, foreground and sky | At least one scene fits. Others may also fit. |
| Open circle · Unresolved | No conclusive witness for these settings | Both possibilities remain open. |
| Broken link · Check failed | Bad data, wrong digest, unsupported format or inconsistent evidence | Discard the verdict. Explain the failed check. |

Use shapes and text alongside colour. Never award points for rejecting a model. Award them for a justified decision. A fit at one point cannot colour a whole cell. An exclusion of a box covers its interior and boundary. Overlapping incompatible verdicts for identical assumptions stop the release.

### What the player can verify

Call a short piece of evidence a **witness**. A fitting galaxy is a witness. A weighted sum of measurements can also be a witness. It can expose a contradiction that no allowed galaxy can correct.

Let d contain the selected measurements. Write d = Kx + Hc + e. The vector x contains nonnegative source and foreground coefficients. K predicts their detector response. Hc adds the free sky level. The error e includes the stated allowances. A detector weight vector w cancels the sky if Hᵀw = 0.

- **Exclusion.** Check every column of Kᵀw ≤ 0. Each allowed source or foreground then contributes at most zero. If wᵀd exceeds the maximum allowed error in this sum, the model fails. Show the detector pixels with positive and negative weights separately. Select a pixel to see its signed contribution.
- **Fit.** Check each coefficient, its allowed range, the sky, and each data row. With predictions enclosed by [Lᵢ,Uᵢ], require max(|Lᵢ−dᵢ|, |Uᵢ−dᵢ|) ≤ Rᵢ. Include all numerical errors in the enclosure or charge them once against Rᵢ. If using a systematic shift, supply one common vector of shifts and propagate it to the differences.
- **Lower bound.** Replace zero by v in Kᵀw ≤ v. Subtract the error allowance from wᵀd to bound vᵀx from below. Negate v to obtain an upper bound. Extra constraints Bx ≤ g permit nonnegative multipliers λ, provided Kᵀw − Bᵀλ ≤ v. Subtract λᵀg from the bound. For free variables require equality.
- **Distance.** For a known positive definite covariance C and positive excess m over a model cap, the fit cost is at least m²/(wᵀCw). A lower bound on χ² does not by itself give a probability.

In the lens experiment split the weights into direct pixel weights u and difference weights a. With difference matrix D the effective pixel weights are u + Dᵀa. Charge the statistical limits against |u| and |a| separately. Charge systematic shifts against |u + Dᵀa|. This preserves cancellation when two terms use the same pixel.

### Three independent questions on every result

1. **Did the mathematics pass?** The browser checks the supplied integers. Show the smallest slack, largest residual, limiting row and exact fraction. If the browser only receives interval totals, label this “Checked stored bounds”.
2. **Where did the numbers come from?** A separate calculation can reconstruct the rows from the original inputs. Show its date, data hashes, assumptions and status. Mark any stages accepted as stored fit outputs. File identity alone cannot validate a model.
3. **How often would the method be wrong?** Give the calibration sample, search procedure and error rate if measured. Otherwise display “Coverage unknown”. A numerical tolerance and a probability have different meanings.

### Contract for the fresh checker

Use exact rational comparisons. The graphics preview cannot decide an outcome. Treat input bytes as immutable. Check their SHA-256 digests before decoding. Bind the model, selection, witness, units, scope, parameter coordinates, error budget and source-grid definition to the record. A separately trusted manifest identifies earlier inputs. A newly computed digest cannot establish the origin of its own data.

For the existing `StarcreamCertificate/v1` pairs, support the kinds `feasible`, `infeasible`, `lower` and `distance` only where implemented. Check the actual kind of each example. Mark unsupported kinds as such. Keep new experiment records distinct from this schema unless they satisfy it in full.

- Canonical signed decimal integer strings for proof arithmetic. Positive denominators. Strict booleans. Reject duplicate keys, extra or missing dimensions, negative radii, noninteger or duplicate sparse coordinates and out-of-range indices. Parse long numbers before any conversion to binary floating point.
- Check all rows, including zero coefficients and free variables. For distance proofs check exact covariance symmetry and positive pivots of its rational LDLᵀ factorization. Compare by cross multiplication. A zero exclusion margin means unresolved.
- Run large checks off the render thread. Tag every request with the complete input digest and a sequence number. Discard late replies after edits. Store exact values in exports and round display values towards the conservative side.
- Export the verdict, the local assumption changes, the original references, the witness and the calculation trace. Reopening an export must recompute the result. Never treat an imported verdict as evidence.
- The previous [browser sandbox](starcream/js/sandbox.html) declares `check` twice and omits the infeasibility branch. Its [separate verifier](starcream/js/verify.mjs) has different behavior. Build one checker for the site and the event test runner. Test the actual deployed page, including its first load.

## 5. The lens experiment

### Freeze the comparison

Use [the pre-event lens records](pre-hackathon-research/2026-12-11/lensing-research.json). They include measurement intervals, shifts, predictions, sparse solutions and projection bounds. Use the same closed rectangle throughout the original lens experiment.

| Quantity | Meaning and setting |
|---|---|
| Lens scale b | 1.19975 to 1.20025 arcsec |
| First shear component γ₁ | −0.1785 to −0.1775 |
| Other geometry | Fixed as in section 3 |
| Original mask | 140 detector pixels plus eight differences |
| Dense mask | The original 140, then 448 additional valid pixels in the same annulus, then the same eight differences |
| Error multiplier s | Multiply only the systematic allowance by s. Use 1 in the first grid experiment and 0 in the alternative test. |
| Amplitude cap | Source coefficients plus 13 foreground coefficients sum to at most 32. All are nonnegative. The constant sky is free. |
| Source frame | N = 24 + 2k nodes on each side. Start with k = 0. Add one row or column on each side per step. |

The cap depends on the normalization of the chosen functions. It does not represent the physical luminosity of a galaxy. The test rectangle is near three times the published scale of about 0.40356 arcsec. This is an intentional stress test. A separate dense 24 × 24 example at (0.40356, −0.1778) fits without systematic shifts. It applies at that point only.

### The result to build around

| Same measurements within each row | Exclusion over the entire rectangle | One scene works over the entire rectangle | Smallest k |
|---|---|---|---|
| Original or dense mask, s = 1 | 26 × 26 and smaller | 28 × 28 and larger | **2** |
| Original mask, s = 0 | 28 × 28 and smaller | 30 × 30 and larger | **3** |

“Smaller” and “larger” refer only to this sequence of centred grids at fixed spacing. To embed a solution, insert a zero border and keep every physical coordinate unchanged. Every larger frame then contains every previous source. Exclusion propagates to smaller frames. A contradiction on the original mask also rules out a fit on the dense mask because the original rows are a subset. The reverse inference is invalid.

The first row is a change of one assumption. The statistical and systematic allowances, resolution, lens parameters, observations and amplitude cap remain fixed. In the second row even the eight differences are the same. Only the systematic allowance changes relative to the original mask in the first row. Leave the dense 30 × 30 zero-shift verdict open unless a separate check resolves it.

### Reproduce both directions

The integer examples below use signal units of 10⁻⁹. Use zero-based indexing. For an exclusion let P be the largest upper bound on a weighted model column or zero, whichever is greater. Every allowed scene contributes at most 32P to the sum. The first 140 weights must sum to zero. This removes the constant sky.

| Record | Minimum required after errors | Maximum supplied | Positive gap |
|---|---|---|---|
| `capped_exclusions[2]`, N = 26, s = 1 | 254493212 − 92140453 − 109571633 − 1 = 52781125 | 32 × 396094 = 12675008 | **40106117** |
| `capped_exclusions[0]`, N = 28, s = 0 | 181760672 − 93480266 − 1 = 88280405 | 32 × 1281744 = 41015808 | **47264597** |

The positive gap excludes every allowed galaxy, even if the source can change with the lens settings. For the opposite verdict use the following fixed scenes. Check that each uses at most 32 units. Each percentage below is an upper bound, rounded up.

| Record | Width and mask | Largest statistical allowance used | Largest systematic allowance used |
|---|---|---|---|
| `dense.results[4]` | 28 dense | 92.4458% | 92.1876% |
| `dense.results[3]` | 30 dense | 70.9483% | 54.4105% |
| `wider_source_tests[0]` | 30 original | 90.2656% | 0% |

The 28-node example uses 11 nonzero source coefficients. Ten lie on its outer border. Their sum is 27.3534105987. Its largest source coefficient is at row 27, column 26. The sky is −0.015. Removing the largest coefficient tests one example. A different argument is needed to show that **every** fit requires an edge.

### Where the light must be

Use the [independent projection checks](pre-hackathon-research/2026-12-11/lensing-localization.json). Extend the same 26-node proof to the 28-node frame. For a selected group of nodes, let T be the sum of their amplitudes. Let Q be an upper bound on their weighted columns. All other columns must have upper bounds no larger than P. If Q > P ≥ 0, the projected scene supplies at most 32P + (Q−P)T.

For rows 6 through 14 of column 27, Q = 18936151. Every other column, including every foreground term, has an upper bound at most P = 396094. Therefore

**T ≥ 40106117 / (18936151 − 396094) > 2.16321.**

At least one of these nine nodes must contribute. Closing the entire right edge makes a fit impossible, even if the player changes every other light. The claim concerns a sum over nodes. No individual node follows from this inequality. With s = 0 the corresponding 30-node outer border needs at least 47264597 / (14518236 − 1281744) > 3.57077. Both necessities hold for either mask, including cases where existence is still open.

A stronger result gives the player a smaller target. The reviewer found new detector weights and checked them in two calculations. See `additional_projections[0]` and `[1]`. The first uses the dense mask. The second needs only the original mask.

| Setting | Required group, zero-based row and column | Lower bound on the sum |
|---|---|---|
| 28 × 28, s = 1 | Rows 9–11, column 27 | 36813920/37393813 > **0.98449** |
| 30 × 30, s = 0 | Rows 10–12, column 29 | 23017088/27664859 > **0.83199** |

The three y coordinates agree in the two tests. They are −27/115, −21/115 and −15/115 arcsec. The x coordinate moves from 81/115 to 87/115 arcsec. Cover all three nodes in the first case. No dense solution remains. At least one of the three must have amplitude above 0.32816. The proof leaves the choice of node open. Do not add bounds for overlapping groups.

These statements concern this finite source model. Different grid origins, basis functions or foregrounds can change them. They do not locate a physical star in the distant galaxy.

### Remove the cap and try to break the result

The [amplitude stress test](pre-hackathon-research/2026-12-11/lensing-cap-stress.json) and [sky test](pre-hackathon-research/2026-12-11/lensing-sky-floor.json) separate two restrictions. Put them on different controls. Keep the original s, mask and geometry visible.

1. **Raise the cap.** For the smaller frame in the first round, a second projection gives a positive gap for any cap below 61963623/95139 ≈ 651.296. For the smaller frame in the zero-shift round it works below 135386680/937586 ≈ 144.399. The wider examples still fit for any cap of at least 32. The first grid reversal therefore survives a cap of 650. The narrower three-node claim uses its own proof. At N = 28 its original numerator becomes 36813920 − (cap−32) × 806957. It stays positive through 77.62. Never transfer the larger cap thresholds to a different claim.
2. **Free the sky and remove the cap.** At the centre, a 26 × 26 source with foreground plus source sum 2817.7160143127 and sky −16.8813137967 fits all 588 pixels and eight differences at s = 1. At N = 28, s = 0, a sum of 179.2029271175 and sky −1.1153688401 fit the original mask. These single-point examples disprove an exclusion of the entire rectangle in the unrestricted cases. They give no evidence that the extreme sky levels are plausible.
3. **Limit the sky alone.** Allow unlimited nonnegative source and foreground amplitudes. Require only that the constant sky c ≥ −0.015. The pixel weights in these proofs sum to **−1**. Every other weighted model column is nonpositive. Hence the model supplies at most −c. The data after errors require at least 0.092042690 for N = 26, s = 1, and 0.289112594 for N = 28, s = 0. Both exceed 0.015. The corresponding wider examples already satisfy the sky floor. Both smallest-frame results return under this alternative model. No upper sky limit is necessary.

All exclusions in this test use the original rows and transfer to the dense mask. The fitted scenes retain their stated masks. In a reconstruction trial, separate the positive proof that a scene works from the scientific judgement that a sky level is reasonable. The sky floor is a sensitivity assumption. To turn it into a data-based bound, estimate the background independently and repeat the test over a calibrated range.

A [separate edge calculation](pre-hackathon-research/2026-12-11/lensing-edge-sky.json) uses the sky floor alone. Subtract the maximum contribution of the sky and check that every column outside the selected group has a nonpositive projection. The dense N = 28 case at s = 1 requires a sum of at least 457941675/991337342 > 0.46194 on rows 7–12 of column 27. The original N = 30 case at s = 0 requires at least 322390731/977476518 > 0.32981 on rows 10–12 of column 29. The six-node result for N = 28 does not establish the three-node result without the amplitude cap.

### Tighten the errors without changing the source

The following extra results use only the dense 28-node prediction intervals. Express all changes here in units of 10⁻⁹. Let Sᵢ be the stored systematic floor. Let a be a change in the constant sky. For a proposed s, clamp each original pixel shift divided by 10, minus a, to the interval [−sSᵢ, sSᵢ]. Call this hᵢ. Add a+hᵢ to the old pixel prediction. Add hᵢ−hⱼ to a difference. Check the adverse endpoints of all 596 rows.

- **Keep the sky fixed.** Set a = 0. The exact smallest s for this fixed scene and stored endpoint test is 76884297/93308253 ≈ 0.823982. Pixel 79 requires a negative correction of at least 569409901 − 401137799 − 91387805 = 76884297. The clamped vector attains equality and passes every other row.
- **Let the sky change.** Pixel 68 requires a+h₆₈ ≥ 77198367. Pixel 79 requires a+h₇₉ ≤ −76884297. Subtraction gives s ≥ 154082664/(97311662+93308253). At equality choose a = −278493963548763/190619915. The clamped vector again passes all 596 rows. This gives **s ≈ 0.8083241**. The adjusted sky is below −0.015. This example needs the free-sky version.

These optima are for the stored enclosures with the source and foreground fixed. A different source or tighter enclosures may need less. Keep exact fractions internally because a rounded equality can fail.

### An infinite set of checked skies

Embed the dense 28-node solution A in a 30-node grid by zero padding. Let B be the dense 30-node solution. For any fraction t between 0 and 1, mix the **coefficients, foreground, sky and shifts** with weights 1−t and t. Use the same lens settings for both scenes. Each row of the detector model is linear for fixed geometry. Each interval of permitted errors is convex. Therefore every mixture fits every setting in the stated rectangle.

This gives the player a continuous control with a proof. A valid upper bound on the largest required systematic fraction is (1−t) × 0.921876 + t × 0.544105. A valid upper bound on the largest statistical fraction is (1−t) × 0.924458 + t × 0.709483. At the midpoint the new outer border carries 7.90374654045 amplitude units. The two limits are at most 0.7329905 and 0.8169705. Check the fractions by integer arithmetic. Changing just the visible source while keeping the old shifts would break the proof.

### A deliberate failed test

Take the original-mask 30-node zero-shift solution. Predict the 448 other valid pixels at the centre of the rectangle without a refit. **25** exceed the statistical allowance. **Eight** still fail a per-pixel test if the full systematic allowance is available. This numerical diagnostic invalidates that particular extrapolation. A new fit can still work, as the dense examples show. Those examples use nonzero shifts. These pixels have already been examined. Never call them blind data.

### Read the records correctly

- Coordinates in `box_micro` are [b minimum, b maximum, γ₁ minimum, γ₁ maximum] in millionths. Equal endpoints describe one point. The first array index is zero. Pixel offsets use the centre [104,104]. The annulus uses integer squared radii from 9 through 196 inclusive.
- In `x_nonzero`, divide each stored integer by `x_denominator`. The first N² entries are row-major source nodes. The next 13 are foreground coefficients. Index N²+13 is the free sky. Unlisted entries are zero. For a padded grid move all three index ranges, including the sky.
- The dense arrays have 596 data rows and 588 systematic bounds. To recover the original rows use indices 0 through 139 and 588 through 595. Use `geometry.pairs` in the stored order. The shift h for a difference is hᵢ−hⱼ. The original detector weights and the systematic shifts have denominator 10¹⁰. The observations, predicted intervals, radii, systematic floors and projection bounds use 10⁹.
- Check both adverse endpoint differences. For each prediction [L,U], observation [a,b] and shift h, require max(U+h−a, b−L−h) ≤ R. Use the exact shift and round outwards. For each pixel also check |h| ≤ s times its systematic floor. Independent rounding of the stored endpoints can cost two more units of 10⁻⁹ than the original full-precision comparison. Record the slack actually obtained. Never add tolerance to hide a failure.
- In a physical replay, treat the specified binary64 ray and foreground samples as the model inputs. Enclose the affine ray coefficients on the 2⁻³⁵ grid. For each axis bound the tent function over the ray interval, including its peak if crossed. Bound the four-ray mean on the 2⁻³⁸ grid. Subtract the two kernel rows for a difference before taking interval bounds. Negative kernel weights reverse endpoint order. Preserve the free-sky cancellation exactly.
- A checker with only projected columns and interval predictions must label its result **Checked stored bounds**. It cannot authenticate an arbitrary new source. For a player edit either compute fresh column bounds, use the proved mixture, or show a preview. A release can check the compact records in the browser and publish a separate raw reconstruction procedure.

### Eleven more pixels change the answer again

**Keep the same sky floor and amplitude cap throughout this experiment.** Use c ≥ −0.015, cap 32, s = 1, the full signed kernel, the same four rays per detector pixel and the same closed parameter rectangle. A source model can fit the small field and predict another image in the larger field. The outer observations can test that prediction.

The [larger field record](pre-hackathon-research/second-round/records/lensing-extended-aperture.json) contains 6,680 valid pixels out to a radius of 50 detector pixels, or 3 arcsec. The order is the original dense 588, 6,067 valid pixels with 14 < radius ≤ 50, then 25 valid pixels with radius < 3. The same eight differences follow. These pixels come from the same observation. The radius was chosen after inspecting the available radial ranges. The search for useful extra pixels used the data. Treat the result as exploratory. No simultaneous probability or independent prediction follows.

| Detector constraints | 26 × 26 | 28 × 28 | 30 × 30 |
|---|---|---|---|
| Original 588 pixels and eight differences | Excluded | Fits | Fits |
| Original rows plus the eleven pixels below | Excluded | Excluded | Fits |
| All 6,680 pixels and eight differences | Excluded | Excluded | Fits |

Each cell covers the whole stated rectangle under the same four-ray convention. A successful scene extends to a larger grid by zero padding. An exclusion transfers to a smaller grid. A proof on the original rows plus eleven extra rows transfers to the full set. The winning large-field solution also fits every subset. Thus **the smallest working frame changes from 28 to 30 on each side**. The word “smallest” refers to the nested frames. Eleven additional observations suffice. We have no proof that eleven is minimal.

#### Three steps that make the conclusion possible

1. **Try the existing scenes first.** Without refitting, test the 6,067 extra outer pixels at the centre. The 28-node example fails 51. The worst is offset (32,18), with prediction about 2.01447 and measured value about 0.00268. Its discrepancy is about 11.68 times the sum of the two allowances. The previous 30-node example fails 54. The extreme negative-sky 26-node example fails 5,881. The 24-node example near the published scale passes these outer checks. These are numerical diagnostics on individual scenes.
2. **Test every permitted 28-node scene.** Divide b at 1.2 and γ₁ at −0.178. Include both endpoints in each half. Each of the four closed quarters has a different detector weight vector. All four use the same eleven extra locations. For every lens setting, a scene that fits the original rows must fail at least one of these eleven. The failing location can depend on the scene.
3. **Prove that a replacement exists.** One 30-node scene fits all 6,688 rows throughout the full box. It uses at most 95.40% of both allowances in the interval calculation. A separate 24-node scene at (0.40356, −0.1778) uses at most 70.83%. Both have sky −0.015. A 28-node scene fits at the box centre if its sky can reach −0.1317504455. Releasing the sky condition changes the question again.

The extra locations are row and column offsets from [104,104] in the native array. Increasing row increases sky y. The eight outer locations are (−13,26), (−10,26), (−7,27), (−5,27), (2,−18), (12,−12), (13,−11) and (16,−6). The three inner locations are (−1,0), (1,−1) and (2,0). The inner pixels are near the foreground galaxy. The first four proofs below include these pixels. A separate centre-only proof uses 18 outer locations and no inner locations.

| b half | γ₁ half | Strict gap in units of 10⁻⁹ |
|---|---|---:|
| Lower | Lower | 629626 |
| Lower | Upper | 3335635 |
| Upper | Lower | 1501571 |
| Upper | Upper | 4069073 |

For these four exclusions the direct pixel weights sum to a negative number W. The largest sky contribution is −0.015W. Subtract this term, both error terms, the numerical reserve and 32 times the nonnegative maximum column bound from the projected measurement. The first proof gives 569514579 − 266722286 − 282157248 − 9981290 − 1 − 32 × 313254 = 629626. The weight on the fourth difference uses the same two shifts as its endpoints. In this new file only, pixel shifts h are in 10⁻⁹ units. Keep the original file’s 10⁻¹⁰ convention separate.

**How fragile is the exclusion?** With all other settings fixed, the first gap would close at a systematic multiplier of 1 + 629626/282157248 ≈ 1.00223147. All four original proofs still work at 1.002. At 1.0023 the first one loses its strict inequality. A new inequality might still work. An open proof does not supply a fitting scene. Treat this narrow margin as a reason to test foreground and detector errors.

A [separate calculation](pre-hackathon-research/second-round/records/independent-extended-review.json) rebuilt all detector rows, the 797 projected columns for each exclusion and all 40,128 prediction endpoints for the three scenes. The quoted percentages use the original measurements. Rounding both the observations and predictions outwards in the compact replay increases the safe ceilings to 95.4001%, 70.8301% and 92.3501%. No result changes at the stated budget.

**What is worth publishing?** Earlier work uses [regions without visible images](https://arxiv.org/abs/0707.2538) and [checks for unphysical reconstructions](https://arxiv.org/abs/2012.04665). The [COWLS lens study](https://academic.oup.com/mnrasl/article/544/1/L8/8255611) gives context for this system. The particular result here is a matched pair of an explicit source and a finite contradiction after adding named measurements. The stress scale is deliberately far from the published value. Test the method near plausible lens settings and on another system before drawing physical conclusions about a lens population.

### Test whether more rays change the answer

**A failure that matters.** The four-ray proof describes its stated instrument approximation exactly. To see what that approximation costs, change only the source sampling inside each detector pixel. Keep the signed kernel and the 25 foreground samples. Use 2, 4, 8 and 16 samples on each axis. These give 4, 16, 64 and 256 rays per pixel. Use the centre of each stated lens box.

The [sampling tests](pre-hackathon-research/second-round/records/lensing-ray-sampling.json) hold the source, foreground and sky fixed. First try the supplied shifts. Then let every pixel take the best permitted shift, enforcing the same shifts in the differences. The numbers below are the smallest required statistical multipliers in this second test, rounded to four decimals. A number above 1 rules out this fixed scene under that sampling rule.

| Scene at the stated point | 4 rays | 16 rays | 64 rays | 256 rays |
|---|---:|---:|---:|---:|
| 30-node larger field | 0.8043 | 1.0249 | 1.0257 | 1.0272 |
| 28-node original dense field | 0.7666 | 0.9240 | 1.0238 | 1.0356 |
| 30-node original dense field | 0.2295 | 0.7041 | 0.6917 | 0.6875 |
| 24-node larger field near the published scale | 0.4505 | 0.4776 | 0.4864 | 0.4888 |
| 28-node larger field, sky fixed at the free-sky fit | 0.8560 | 1.0084 | 1.0064 | 1.0093 |

Both the original 30-node larger-field scene and the 28-node free-sky example fail at offset (−6,0) with all three finer rules. The last row holds the fitted sky at −0.1317504455 throughout. It tests one example with the sky floor removed. The near-catalogue point passes even with its original shifts. No inference about the correct lens mass follows. These tests compare individual scenes.

**A way to compute the best shifts.** Put each possible residual in an interval [lᵢ,uᵢ] by subtracting the allowed shift range from the data minus the prediction. Add one fixed zero residual. Connect it to each pixel by an edge of length equal to that pixel’s statistical allowance. Connect each differenced pair by an edge of length equal to its difference allowance. Let dᵢⱼ be the shortest path length. With nonzero lengths the least common statistical multiplier is the maximum of zero and (lᵢ−uⱼ)/dᵢⱼ over distinct ordered pairs. Summing along a path proves necessity. For sufficiency choose eⱼ = maxᵢ(lᵢ−t dᵢⱼ) at that multiplier t. This stays within every interval. The triangle inequality bounds every edge difference. This application uses the fixed error model. It does not cover an arbitrary covariance.

**A replacement that passes five tests.** For the [joint refit](pre-hackathon-research/second-round/records/lensing-joint-refit.json) keep the active 30-node source locations, foreground coefficients and sky −0.015. Adjust the source amplitudes and one common set of shifts at the first four sampling levels. Test the resulting scene at 32 × 32 rays without refitting. At b = 1.2 and γ₁ = −0.178 all 6,688 rows pass at all five levels. The sum of amplitudes is 31.9999000001. The 1,024-ray evaluation uses at most 98.622% of the statistical budget and 98.522% of the systematic budget.

This first test is a numerical fit at one lens setting. The fifth check is a test of a numerical approximation on the same observation. It contains no new telescope data. Neither finite sampling nor a good fit at the centre supplies a proof for continuous optics or an enlarged parameter range.

#### One inequality covers several ways to sample the light

A single set of detector weights can rule out the 28 × 28 family under several sampling rules. For each row use the original 588 pixels, eight differences and the extra pixels indicated. The two rows have different weights. The signs of the gaps give the verdict. Their magnitudes depend on the weight normalization.

| Extra pixels and range | 4 rays | 16 rays | 64 rays | 256 rays | 1,024 rays |
|---|---:|---:|---:|---:|---:|
| [Eleven at the centre](pre-hackathon-research/second-round/records/lensing-common-rays-exact-16.json) | 0.007548255 | 0.007548255 | 0.007548255 | 0.007548255 | 0.007376927 |
| [Four in the narrow rectangle](pre-hackathon-research/second-round/records/lensing-common-rays-four-16.json) | 0.000771149 | 0.000900077 | 0.000988173 | 0.000820781 | 0.000677101 |

The narrow rectangle is **b = 1.2 ± 0.000001 arcsec and γ₁ = −0.178 ± 0.000001**. Include both endpoints. Use offsets (−13,26), (−10,26), (−7,27) and (−1,0). They are four of the eleven extra pixels. For the full rectangle the earlier argument uses four quarters, eleven extra pixels and four rays. We have no proof of the minimum number of additional pixels.

The two linked records contain the first four columns of gaps. Their original replay, the five-scene sampling test and the joint refit share optical routines from `replay_extended.py`. The [separate optical calculation](pre-hackathon-research/third-round/records/independent-optical-bounds.json) supplies the fifth column. It also reproduced **all 6,376** earlier rounded column bounds. There are 784 source columns and 13 foreground columns in each of eight tests.

The new program starts from the open F277W image, signed kernel, stored detector weights, pixel order and statistical radii. It imports no Starcream optical routine. Starting from the same binary64 samples, it rounds the three affine coefficients per coordinate down on a grid with 54 fractional bits. The sum 1 + |b| + |γ₁| is below three. Three grid units therefore cover all three rounding errors before conversion to node coordinates. Bound every tent function over the resulting interval. Use the sign of each combined kernel weight before summing the integer products. Round the final column projection upwards.

**What else the inequality excludes.** Each column predicts the detector response to one unit of light. Put the sets of columns from the tested grids side by side. Let U be the largest nonnegative bound on any weighted column. A mixture with nonnegative amplitudes and one combined limit of 32 contributes at most 32U. This follows by multiplying each bound by its amplitude and adding. One sky and the same error limits apply. Within a row of the table, different components can use different sampling rules and lens settings. Each component must still describe the entire detector. Choosing the integration rule independently at each detector pixel is outside this exclusion.

**Sensitivity of the exclusion.** Each entry changes one assumption. Keep the remaining assumptions fixed. The limits below include the two finer grids in the [next experiment](#one-fixed-reconstruction-across-several-sampling-grids). They hold at all seven levels in the ranges indicated. They apply to the exclusion only. The older four-level test could use a cap of 57 at the centre. That value loses its strict gap at 1,024 rays. At 16,384 rays, the old sky floor of −0.016 also loses the four-pixel proof. These are losses of a particular proof. Neither establishes a fit.

| Range | Amplitude cap | Sky floor | Multiplier on both errors | Kernel L¹ distance per detector pixel |
|---|---:|---:|---:|---:|
| Eleven at the centre | 56 | −0.026 | 1.013 | 0.000140 |
| Four in the narrow rectangle | 33 | −0.0159 | 1.001 | 0.000012 |

**A test for simultaneous changes.** Use the same units as the gaps above. Let A be the increase in the amplitude cap. Let S be the drop in the sky floor. Let T be the increase above one in the error multiplier. Let K be the maximum sum of absolute changes to the normalized kernel coefficients at one detector pixel. All four changes are nonnegative. Let W be the sum of direct pixel weights. Let L be the sum of absolute weights after adding the difference terms. Let E be the sum of the two projected error costs. A sufficient condition is

**A U + S |W| + T E + (32 + A) K L / 2 < smallest gap.**

The original and changed signed kernels must each sum to one on the same support. Their difference therefore sums to zero. Before applying the kernel and adding the sky, the brightness lies between zero and 32 + A. Subtracting (32 + A)/2 from every brightness leaves the change in prediction unaltered. The absolute change is at most (32 + A) K / 2 per pixel. Summing with the absolute detector weights gives the last term. This argument does not require positive kernel coefficients.

Each pixel can have its own kernel change. A difference uses its two parent predictions. It has no separate kernel. The calculation assumes the same data, basis functions and error construction. A new calibration could change those too.

For the four extra pixels in the narrow rectangle, U = 0.000518250, |W| = 0.6478325136, E = 0.570596397 and L = 3.2262238472. Raise the cap by 0.25, lower the sky floor by 0.0002, increase both errors by 0.02% and allow K = 0.000002. The combined cost is less than 0.000478. The smallest gap is 0.000646669. These are sufficient mathematical tolerances. The data supply no probability that the telescope meets them.

### One fixed reconstruction across several sampling grids

**Question.** Can finer sampling reverse the decision about the smallest source frame? The original examples give a warning. Two scenes that worked with four rays failed with sixteen. The following experiment keeps one new 30 × 30 scene fixed. It compares that scene with every allowed 28 × 28 source.

All ranges below are closed and centred at b = 1.2 arcsec and γ₁ = −0.178. A unit of half-width means 0.000001 arcsec in b or 0.000001 in γ₁. Keep the original source spacing, grid origin, foreground model, signed kernel, errors, amplitude cap of 32 and sky floor of −0.015. Use the 588 central pixels and eight differences. For each exclusion, add the indicated pixels. The positive test uses **all 6,680 pixels plus eight differences**.

| Additional pixels for the exclusion | Half-widths in b and γ₁ | Tested rays per pixel | Smallest gap |
|---|---|---|---:|
| Eleven | (20,40) | 4, 16, 64, 256, 1,024, 4,096, 16,384 | 0.001224639 |
| Four | (2,4) | The same seven levels | 0.000301453 |

The four-pixel exclusion covers b from 1.199998 to 1.200002 arcsec and γ₁ from −0.178004 to −0.177996. Compare both tests with the original four-ray rectangle of half-widths (250,500). The four-pixel test covers 0.8% of the original width on each axis. The eleven-pixel test covers 8% on each axis. The centre is a stress test at about three times the catalogue lens scale.

**The positive test.** One interval program checks the fixed 30 × 30 source over half-widths (40,40). The [five-level run](pre-hackathon-research/third-round/records/finite-light-32.json) and the seven-level run use the same Python and C++ source files. Their first five sets of bounds and all 20 diagnostic results match exactly. The longer run adds 4,096 and 16,384 rays per pixel. Both runs keep the foreground, sky and shifts fixed. The source and foreground amplitudes sum to 31.9999000001. The largest systematic fraction is at most 0.985215.

1. Start with the stored model convention for the binary64 ray coefficients. Round both sides of each coefficient on a grid with 28 fractional bits. For every product use all four interval endpoint combinations. Keep both extrema of each tent, including the peak if present.
2. Multiply the nonnegative tent bounds by the stored integer amplitudes. Sum the rays and round the mean outwards. Compute the foreground separately. Enclose its samples with 40 fractional bits.
3. Normalize the signed kernel with rational arithmetic. Bound each coefficient on a grid with 40 fractional bits. Sum the products directly, using the correct endpoint for each sign. Keep the sky separate. Form differences from the adverse endpoints of their parent pixels. Add hᵢ to pixel i and hᵢ−hⱼ to the prediction for difference i−j.
4. Test the results against the stored outward measurement bounds, statistical radii and systematic limits. Record the worst row and the smallest remaining allowance for each grid. The interval inequalities establish existence. The 20 numerical diagnostics check the earlier point calculations only.

**The negative test.** The [expanded calculation](pre-hackathon-research/third-round/records/expanded-optical-bounds.json) uses the original two vectors of detector weights. A pilot test tried 16 widths with four rays. It retained failures as well as successes. The [finer calculation](pre-hackathon-research/third-round/records/fine-optical-128.json) evaluates the same vectors at each sampling level. One unit of its 44-bit grid is 2⁻⁴⁴ times the distance between adjacent nodes. The calculation reserves 59 such units. Rounding the three coefficients costs at most 3 × 115/6 units. Truncating the central position costs less than one more. Every column must have an upper bound. A strictly positive gap then excludes the entire 28 × 28 family.

The [complete fit record](pre-hackathon-research/third-round/records/finite-light-128.json) and the finer exclusion record give the following results. The statistical column is the largest fraction of an allowance used by the fixed fit. It is rounded up. The two gap columns use units of 10⁻⁹.

| Rays per detector pixel | Statistical fraction, 30 × 30 | Gap with eleven extra pixels | Gap with four extra pixels |
|---:|---:|---:|---:|
| 4 | 0.996737 | 1224639 | 322925 |
| 16 | 0.994664 | 4595999 | 716237 |
| 64 | 0.993899 | 2809887 | 660525 |
| 256 | 0.993841 | 2629343 | 475181 |
| 1,024 | 0.993894 | 2496383 | 331981 |
| 4,096 | 0.993913 | 2473951 | 309997 |
| 16,384 | 0.993919 | 2466527 | 301453 |

The pilot also failed to prove exclusion with the same weights at larger half-widths. Examples include (5,10) for four extra pixels and (30,60) for eleven. A failed inequality does not imply that a solution exists there.

**What the intersection proves.** A 30 × 30 scene valid on the larger fit rectangle is valid on either smaller rectangle. It satisfies each subset of the detector constraints. A 28 × 28 exclusion on a subset extends to the full set. Zero padding transfers the two conclusions to the larger and smaller members of the stated grid sequence. Thus the smallest allowed frame is **30 × 30** for the indicated data and ranges. No result here requires a new fit between sampling levels. Neither the smallest arbitrary source support nor the minimum number of extra pixels has been established.

The same result holds for any common weighted average of these response matrices with nonnegative weights summing to one. Each model column still obeys the exclusion. Each residual of the one fitting scene is an average of values inside its permitted interval. The same shifts appear in all of them. This conclusion assumes one common mixture across detector pixels.

**A family of solutions survives three changes together.** On the two expanded ranges, allow any combination of the following changes.

- Vary the 913 source and foreground amplitudes of the 30 × 30 example. Keep each nonnegative and bound the sum of absolute changes by H = 0.00009. Keep the sky and shifts fixed.
- Change each normalized kernel by an L¹ distance of at most K = 0.000003. Use the parent pixels for differences.
- Multiply both error allowances by any common factor from 0.9999 to 1.0001. Put T = 0.0001.

The total amplitude remains at most 31.9999900001. The fixed shifts use at most 0.985215 of their original limits. The greatest statistical radius is R = 0.186007859. The sum of absolute values of the normalized signed kernel is below M = 1.000203. To verify M, sum the absolute values of its 5,041 original binary64 entries and divide by their signed sum using rational arithmetic.

The amplitude change costs at most MH per pixel because every basis value lies between zero and one. Apply the kernel change to the new scene. It costs at most 16K per pixel by the zero-sum argument above. A difference can cost twice as much. Shrinking the statistical allowance costs at most TR. Thus **2MH + 32K + TR = 0.0002946373259**. Every tested statistical row has more than 0.00029825 remaining before the changes. The 30 × 30 scene stays feasible. This includes small increases at previously dark nodes.

For the 28 × 28 exclusion, take the opposite extreme of the error multiplier. Changing the kernel and increasing both error limits costs at most TE + 16KL. With the eleven extra pixels the cost is below 0.000200. With the four extra pixels it is below 0.000212. Both are less than the corresponding minimum gaps on the expanded ranges. The exclusion still covers every permitted set of amplitudes at cap 32.

The tolerance calculation can therefore rule out one family and exhibit a range of fits in another under the same perturbations. The perturbations are small. Their size is a property of this proof. It does not estimate the telescope calibration uncertainty.

#### Which parts have a second calculation?

A separate team rebuilt the measurements from the open image, mask, noise and kernel. It used the published geometry, detector weights, fitting scene and binary64 sample convention. The arithmetic and detector reconstruction were implemented separately. This is an internal replication. The data, mathematical model and original choice of tests are shared.

- The [independent comparison](pre-hackathon-research/fourth-round/records/exclusion/comparison.json) matches all 4 × 7 × 797 = **22,316** rounded column bounds from the third round. They comprise 21,952 source bounds and 364 foreground bounds. It matches the 28 gaps and both original detector budgets. The independent code uses 56 fractional bits for the fixed ray coefficients. Earlier code used 44 or 54.
- The [independent fit](pre-hackathon-research/fourth-round/records/fit/first.json) takes extrema of the combined bilinear brightness in each cell. It uses integer arithmetic for the signed convolution. The old 30 × 30 scene passes all 46,816 checks on the (40,40) box. Its largest statistical fraction is at most 0.996526861693. This bound can differ from the first one because the two methods bound different intermediate quantities.
- The fit code reuses the stored statistical radii. The independent exclusion code rebuilds all of them. The [input audit](#change-several-assumptions-together) checks how rounding and masked neighbours affect the results. The finite outputs depend on the stated numerical convention. An interval around a binary64 coefficient alone need not enclose the exact real value of the corresponding trigonometric function.

### Ten extra pixels over the full range

**How much of the earlier result survives?** In the larger field the same decision now holds across the entire stress rectangle. The rectangle has half-widths (250,500) in millionths. The central values remain b = 1.2 arcsec and γ₁ = −0.178. The minimum side in the nested sequence is **30**. This result uses a new fitting scene and a new inequality. The earlier example still fails.

Use either of the following two sets of additional measurements with the 588 annular pixels and eight differences. Each added pixel is outside the annulus. All coordinates are detector offsets in row, column order.

- **Four pixels.** (−13,26), (−10,26), (−7,27), (−1,0).
- **Ten pixels.** Include those four. Add (−5,27), (1,−1), (2,−18), (12,−12), (13,−11), (16,−6). The earlier set of eleven also used (2,0).

For the full rectangle the [ten-pixel inequality](pre-hackathon-research/fourth-round/records/exclusion/new_weights.json) uses 22 direct pixel weights and one difference, (0,−6) minus (0,−4). Thus 23 distinct pixels contribute. The [four-pixel inequality for both foreground rules](pre-hackathon-research/fourth-round/records/wide/area_discrete.json) uses 14 direct weights and the same difference. It needs 15 distinct pixels. The word “extra” counts the additions to the original annulus. The searches used the same data. Neither count is a proved minimum.

#### Result for real lens equations

Use the printed decimals as exact numbers. The following bounds cover **every core radius from zero to 0.0001 arcsec**. Each of eight source rules works with each of two foreground rules. One rule takes the source mean over the pixel area. The others take a midpoint grid with 2, 4, 8, 16, 32, 64 or 128 samples per axis. Keep the signed detector kernel, cap 32, sky ≥ −0.015 and both original error limits.

| Source rule | Ten extra pixels at (250,500) | Four extra pixels at (50,100) | Statistical fraction for the 30 × 30 fit at (250,500) |
|---|---:|---:|---:|
| Area mean | 0.002496661 | 0.000090822 | ≤ 0.915559 |
| 2 × 2 | 0.001693461 | 0.000218854 | ≤ 0.916384 |
| 4 × 4 | 0.002496661 | 0.000163078 | ≤ 0.906103 |
| 8 × 8 | 0.002496661 | 0.000220390 | ≤ 0.909604 |
| 16 × 16 | 0.002496661 | 0.000220390 | ≤ 0.910546 |
| 32 × 32 | 0.002496661 | 0.000220390 | ≤ 0.910471 |
| 64 × 64 | 0.002496661 | 0.000220390 | ≤ 0.910467 |
| 128 × 128 | 0.002496661 | 0.000219334 | ≤ 0.910462 |

Each middle column gives the smaller exclusion gap over the two foregrounds. The last column gives the larger upper bound on the statistical fraction. The [midpoint exclusions](pre-hackathon-research/fifth-round/records/midpoint-dual.json) use 784 source and 13 foreground columns. The largest upper bound with the ten-pixel vector is 354341 in units of 10⁻⁹. The remaining signal is **13032373 − 32 × 354341 = 1693461** in these units. With unchanged errors, sky and kernel, the proof works at every cap below 13032373/354341, including 36. The stated example requires at least 31.9999999. The gaps are lower bounds. A larger cap can make a bound inconclusive even when exclusion is still possible. The upper limits on the statistical fraction also need not be sharp.

The [midpoint fit](pre-hackathon-research/fifth-round/records/midpoint-wide-refit.json) and the [area fit](pre-hackathon-research/fifth-round/records/area-wide-refit.json) use exactly the same coefficients and shifts. Each of the 16 variants passes all 6,688 inequalities. The minimum remaining statistical allowance exceeds **0.00764156** in native units. The 107,008 checks use the same observation. The [record comparison](pre-hackathon-research/fifth-round/records/model-links.json) also verifies that the same ten-pixel weights and error costs apply to each variant.

**What can be mixed?** A common weighted mean of the 16 response matrices also works. Give each matrix a nonnegative weight. Use weights that sum to one. The same bounds also cover averages over the tested parameter ranges. For a fit, average each residual with one common set of weights. For exclusion, average each projected column. In the exclusion alone, each column can use a different average. One can even split the allowed nonnegative amplitudes between matrices if the combined sum meets the cap. Use one sky and shared shifts. Apply each matrix across the whole detector. Independent choices at individual pixels can destroy the cancellations. Form each difference from the same two parent predictions. An average of matrices need not represent a single lens.

#### Comparison with the earlier finite calculation

The following table uses a cap of 32, sky ≥ −0.015 and both original error allowances. Use one common sampling rule per response matrix. A positive gap excludes every permitted 28 × 28 scene. A statistical fraction below one verifies the stated 30 × 30 fit after checking the shared systematic shifts.

| Extra pixels and half-widths | Source sampling | Foreground | Smallest gap | Upper statistical fraction |
|---|---|---|---:|---:|
| Ten (250,500) | Seven midpoint grids | 25 samples | 0.003379701 | 0.914714 |
| Ten (250,500) | Seven midpoint grids | Area mean | 0.002496661 | 0.968058 |
| Ten (250,500) | Area mean | 25 samples | 0.003136981 | 0.915559 |
| Ten (250,500) | Area mean | Area mean | 0.002496661 | 0.915559 |
| Four (50,100) | Seven midpoint grids | 25 samples | 0.000220390 | 0.905419 |
| Four (50,100) | Area mean | Either | 0.000090822 | 0.905420 |

The seven grids use the specified binary64 ray coefficients with a fixed core radius of 0.0001 arcsec. The area calculation uses the printed decimal geometry as exact and covers **every** core radius from zero to 0.0001 arcsec. Both apply the same discrete, signed kernel after sampling. Use the [area proof](#average-the-light-over-each-square) for continuous positions. The seven finite checks by themselves give no such proof.

**Ten-pixel calculation.** Use budget 0 of the ten-pixel record. The integer signal left after the error, sky and rounding charges is

**573966687 − 267066608 − 284076797 − 9790908 − 1 = 13032373.**

Units are 10⁻⁹. For the seven midpoint grids with the 25-sample foreground, all 797 projected columns have an upper bound of 301646. Multiplication by 32 leaves 3379701. For the area source and area foreground the upper bound becomes 329241. This leaves 2496661. At fixed errors, kernel and sky floor the seven-grid, 25-sample exclusion still holds for a cap of 43. All four ten-pixel rows in this earlier table hold for a cap of 39. The real midpoint result above uses a different bound. The strict upper thresholds furnished by these bounds are 13032373/301646 and 13032373/329241, respectively. Equality gives no contradiction.

**Four-pixel calculation.** Use budget 2 from the [search that includes an area foreground](pre-hackathon-research/fourth-round/records/wide/area_discrete.json). Its required integer signal is 16487174. The [finer area calculation](pre-hackathon-research/fifth-round/records/area-focus-fine.json) gives a largest column bound of 512386. The gap is 16487174 − 32 × 512386 = 90822. Use the entry labelled (50,100). The final entry in that file is (45,90). Do not substitute the earlier four-pixel weights. One earlier inequality passed five levels at (110,110), then failed at 4,096 and 16,384 rays. A failed inequality leaves the fit question open.

**One new galaxy.** The [full-range example](pre-hackathon-research/fourth-round/records/wide/trial1.json) has 13 active source nodes, six active foreground profiles, amplitude sum 31.9999999, sky −0.015 and 6,680 fixed shifts. The largest shift uses at most 0.905424 of its allowance. The [integer fit check](pre-hackathon-research/fourth-round/records/wide/proof1.json) verifies all 6,688 rows on every grid. The smallest remaining statistical allowance is at least 0.007794119765 in native units. The [foreground comparison](pre-hackathon-research/fourth-round/records/wide/foreground_change.json) charges at most 0.053344147405 of a statistical radius for changing the foreground to an area mean. It uses the two foreground intervals for each pixel and adverse endpoint differences for the eight pairs.

The [integral check](pre-hackathon-research/fifth-round/records/area-wide-refit.json) uses the identical scene. Thus the same fit and the ten-pixel exclusion also hold for **any common convex mixture** of the four ten-pixel rows and their covered settings. A convex mixture is a weighted mean with nonnegative weights that sum to one. The proof follows by averaging the bounded residuals and projected columns. Do not assign different mixtures to different detector pixels. This claim concerns response matrices. It does not identify a single physical lens with their average.

#### Why the wider bounds work

The same lens parameters affect all rays. Bounding the effect of each ray separately can obscure cancellations. The two checks retain these cancellations in different ways.

1. For the [exclusion](pre-hackathon-research/fourth-round/records/exclusion/shared.json), write the change in each node coordinate as an affine function of two numbers in [−1,1]. Keep the linear part on each tent. Bound any error from crossing a change in slope by the overshoot times the slope change. The alternative constant approximation costs at most the coordinate change. Use the smaller valid error bound. If the two tent values start at a and d, the product error is at most d e₁ + a e₂ + H₁H₂. Here eᵢ bound the linearization errors and Hᵢ bound the coordinate changes. Sum the constant and both slopes with signed weights. Sum the errors with absolute weights. Only then take the absolute values of the two slopes. Use outward rounding.
2. For the [fit](pre-hackathon-research/fourth-round/records/correlated/audit.json), use the four corner values of the **combined brightness**. With normalized parameters t,u in [−1,1], the weight of corner (p,q) is (1+pt)(1+qu)/4, with p,q each ±1. These weights reproduce 1, t, u and tu. In a single bilinear cell write Y = Y₀+Y₁t+Y₂u and X = X₀+X₁t+X₂u. If M is the mixed node difference, the interpolation error is M[Y₁X₁(t²−1)+Y₂X₂(u²−1)]. Bound its absolute value by |M| times the product of the two coordinate half-widths, rounded up. If a ray can cross a node line, split at all such lines. Use the full brightness range of the resulting rectangles at every corner. Preserve the signs through convolution and the differences. Four point evaluations without this remainder do not suffice.
3. The first fixed scene from the seven-grid study passes at (141,141). At (142,142) one bound is inconclusive. At b = 1.199820 arcsec, γ₁ = −0.177820 and four rays, the [old scene with its old shifts](pre-hackathon-research/fourth-round/records/correlated/boundary.json) uses at least 1.001386272427 of the statistical limit at (35,2). This is a failure of one fixed scene. The new fit uses 53 possible source positions in its search and permits a new set of shared shifts. The two records address different questions.

#### How to verify the real midpoint grids

Divide a pixel into four equal squares. At depth k the centres form a grid with 2ᵏ points per axis. Each centre has weight 4⁻ᵏ for that grid. The parent centre at depth zero is used only to test support. Each evaluated centre has ψ > 0.

For a square with angular half-width h set r = √2 h and p = ψ(centre) − r. If p ≤ 0, continue to the next level. Otherwise the derivative of the unit deflection has norm at most √2 c/p. Each of its two rotated rows has norm at most c/p, with c = 2q/(1+q). The distance in source node units from the centre ray to any ray in the square is then at most

**(115/6) r [1 + max|γ₁| + |γ₂| + max|b| √2 c/p].**

Enclose the centre over the full lens range. Add this distance to the enclosure. The fit can omit a square if no occupied node can contribute. The exclusion can omit it if the enclosure misses the support of the entire grid. At each level verify that the number visited at the next level equals four times the number retained.

For each retained midpoint use the parameter bounds from the area calculation with both spatial slopes zero. Keep signed derivatives on affine branches. Bound changes at uncertain branches by the change in position. Include the product of the two changes. The signed kernel and the detector weights act on the signed terms before taking absolute values. The real midpoint and area calculations share interval operations and foreground bounds. Their agreement does not test those shared operations independently.

### Average the light over each square

A midpoint calculation replaces a whole detector square by a few rays. It can miss a change in the source between the rays. In the area test, take the uniform mean of the lensed source over the square. Separately take either the original 25 foreground samples or the uniform mean of the foreground. Convolve these means with the same discrete kernel. These are two mathematical response models. Neither describes all stages of a telescope exposure.

The [COSMOS-Web discovery analysis](https://academic.oup.com/mnras/article/543/1/203/8220897) uses a mosaic and an empirical response estimated from stars. Pixel response, image combination and spatial variation can affect this array. Do not interpret area integration followed by this array as a correction to the actual camera. Some pixel response can already be present. [Minor](https://arxiv.org/abs/2408.11090) studied the effect of sampling on a different lens. That observation supplies no calibration here.

**Test near the published scale.** The [24 × 24 example](pre-hackathon-research/fifth-round/records/area-near.json) works for 0.40156 ≤ b ≤ 0.40556 arcsec and −0.1798 ≤ γ₁ ≤ −0.1758. Its maximum statistical fraction is at most 0.930182 with the 25 samples and 0.936988 with the area foreground. The [seven real midpoint rules](pre-hackathon-research/fifth-round/records/midpoint-near.json) use at most 0.935702 with either foreground. The same scene and shifts apply to all 6,688 rows. All checks cover the full core-radius interval. Thus the need for a 30-node frame in the stress test does not establish a large galaxy at the published lens scale.

**How the area calculation works**

1. Fix the printed decimal geometry. Let ε denote the squared core radius and z = (u,v) the rotated position. In the formula for the unit-scale deflection let c = 2q/(1+q), d₁ = |z|²+ε and d₂ = |z|²+ε/q². The gradient of component i is (c/ψ)(eᵢ − zᵢ z/dᵢ), where eᵢ is a coordinate unit vector. The off-diagonal derivatives can differ when ε > 0. The softened rule is a numerical model. It need not be the gradient of a single-plane lens potential. The zero-core case removes this discrepancy away from the centre. A value at that single point does not affect an area integral.
2. Along a unit direction t put w = z·t. The magnitude of the derivative of zᵢ w/dᵢ is at most 2|z|/dᵢ ≤ 2/ψ. Also |∇ψ| ≤ 1. This gives a second-derivative bound of 3c/ψ² per deflection component. Rotate back, multiply by b and convert to node units. Bound the numerator by 72 on the stress rectangle and by 26 near the published scale.
3. For a subsquare of angular half-width h, subtract 1.415h from the lower bound on ψ at the centre to get p. If p > 0, use the affine approximation in position. The maximum remainder is at most R = 72h²/p² on the stress rectangle. The mean absolute remainder is at most R/3 because the mean squared distance from the centre is 2h²/3. Use 26 in place of 72 near the published scale. Refine the square where the bounds are loose. When p ≤ 0 or R > 2 at depth 13, allow the full range [0,1] for each product of tents. In the ten-pixel run with the new scene, 79 of these small squares lie in detector pixel (−1,1). Their combined area is 79/67108864 of one pixel.
4. Account for every **line** where a tent changes slope. At (−8,28) the 30-node coordinates cross column 30 without crossing a row boundary. A method that tests only intersections of two grid lines can miss this case.
5. For independent uniform U,V on [−1,1], let X = A + BU + CV. Set M = max(|B|,|C|), m = min(|B|,|C|), a = M−|A|. The mean positive part of X is max(A,0) plus a correction J. Direct integration gives J = 0 when M = 0 or a ≤ −m. For −m < a < m use (a+m)³/(24Mm). For a ≥ m with M > 0 use (a² + m²/3)/(4M). For a tent combine the three positive parts at X+1, X and X−1 with weights 1, −2 and 1. Use intervals for all uncertain branches.
6. When both tents stay on affine branches, the mean of the product equals the product of their means plus sₓsᵧ(BₓBᵧ+CₓCᵧ)/3. The s values are the slopes. Otherwise bound the absolute covariance by √[(Bₓ²+Cₓ²)(Bᵧ²+Cᵧ²)]/3. The variance of a tent cannot exceed the variance of its argument because its absolute slope is at most one. Apply the Cauchy–Schwarz inequality.
7. Enlarge each support test by the full allowed changes in position, parameter slopes and curvature. Retain the signed first derivatives with respect to the two lens parameters on branches that are affine throughout this range. For an uncertain branch, bound its change by the absolute change in its argument. A product of two changes costs at most the product of their absolute bounds. Changes of spatial slope use the mean |U| = 1/2. Include the mean curvature error from step 3 with the peak of the opposite tent. Sum the signed linear terms before taking absolute values.
8. Each source row stores three intervals for the constant and the two slopes. Five nonnegative coefficients bound the remaining errors in B, G, B², BG and G². Here B,G are the two lens half-widths in millionths. Add the errors to the absolute slope costs. Use signed weights on intervals and absolute weights on error coefficients. For a difference, subtract the opposite endpoints of its parent intervals and add the errors. The [second arithmetic check](pre-hackathon-research/fifth-round/records/area-integer-replay.json) uses the four corners of each parameter box. It checks the stored bounds, including failed tests. It shares the computed optical inputs.
9. For a foreground Gaussian of width σ put A = 0.06/(0.46839σ). The normal moment of order 2n bounds the pure derivative of the Gaussian by A²ⁿ (2n)!/(2ⁿ n!). Apply the one-dimensional Gauss–Legendre error twice with positive normalized weights. The mean error is at most 2 A²ⁿ (n!)³/[(2n+1)((2n)!)² 2ⁿ]. The selected 3 to 16 nodes per axis give a bound below 2 × 10⁻¹¹. Rational sign tests isolate the Legendre roots. Integer comparisons enclose each width. Series with remainders enclose the elementary functions.
10. The area calculation assumes round-to-nearest binary64 arithmetic with correctly rounded basic operations and square root. Each basic result x receives an outward reserve |x| 2⁻⁵⁰ + 10⁻²⁹⁰. The relative part exceeds the error of the operation and the final endpoint rounding. The additive part covers subnormal values. Half-angle series through degree 53 bound the inverse functions. The first omitted absolute tail is at most 2 × 0.56⁵⁵/[55(1−0.56²)]. For the Gaussian exponential, the code uses a series after dividing the argument by 64 and then squares six times. The legacy foreground samples are an additional convention. The area proof encloses them separately.

<details>
<summary>Why step 7 covers a change in both the centre and the spatial slopes</summary>

Fix one subcell. Let X₀ and Y₀ be the two tent values on the nominal affine rays. First change only the constant part of each affine ray. Call the resulting tent values X₁ and Y₁. Then change the spatial slopes to get X₂ and Y₂. Finally include the curvature remainder to get X₃ and Y₃. The upper limits X* and Y* in `Axis::tent` cover **all four** stages. Each uses the full radius of possible shifts plus the curvature bound.

1. Expand X₁Y₁ − X₀Y₀ as (X₁−X₀)Y₀ + X₀(Y₁−Y₀) + (X₁−X₀)(Y₁−Y₀). On a fixed affine branch the first two terms give the signed coefficients after averaging. In the other cases use the absolute change of the constant times the opposite nominal mean. The product term costs at most (|x_b|B+|x_g|G)(|y_b|B+|y_g|G). These are the three quadratic coefficients in `Product::term`.
2. Write X₂Y₂ − X₁Y₁ exactly as (X₂−X₁)Y₂ + X₁(Y₂−Y₁). Let Sₓ and Sᵧ bound the sums of the absolute changes of the two spatial slopes on each axis. The mean absolute change of this product is at most (SₓY* + SᵧX*)/2. This follows from the unit slope bound and the means of |U| and |V|. In particular X* already bounds the shifted X₁. Multiplying a constant shift by a change of spatial slope needs no extra charge.
3. Apply the same identity to X₃Y₃ − X₂Y₂. Use the mean curvature remainder and the same peaks. Add the three changes. No independence assumption about the two tent values is needed.

</details>

### Change several assumptions together

The [independent input check](pre-hackathon-research/fourth-round/records/exclusion/frozen.json) reconstructs all 6,688 statistical radii, 6,680 systematic limits, 13,376 measurement endpoints and both original projection budgets. It uses exact fractions for the sky variances. The [boundary audit](pre-hackathon-research/fifth-round/records/boundary-audit.json) also tests the following possible sources of error.

- **Neighbours.** The original formula uses all four neighbours for the brightness gradient. Of 26,720 neighbour references, 129 point into the extra-galaxy mask. None has a nonfinite value, sentinel or invalid noise estimate. Removing the masked neighbours affects 98 selected pixels and changes 30 limits. The largest fraction of a changed limit used by the new fit is at most 0.514837. The overall fraction stays below 0.905424. Tighter limits preserve every exclusion.
- **Rounding.** The original statistical radii round up. Each exceeds the corresponding unrounded radius by less than 10⁻⁹. This is safe for an exclusion. Reserve 10⁻⁹ of native slack when verifying a fit against the unrounded formula. All successful levels in the audit pass this stricter condition. The row of the greatest ratio need not have the smallest native slack.
- **Blank sky.** All 676 geometrically eligible guard rings pass the ring test. Their 5 × 5 interiors do not overlap. Their outer rings can overlap. The pixel variance is the largest of 25 variances. The original difference variance uses just the middle horizontal pair at separation two. The audit computes all 15 such pair variances. The local noise map and the empirical blank sky can include some of the same noise. The following sensitivity calculation assigns no probability of coverage.

**Earlier test for the binary64 grids and the area mean.** This calculation uses the earlier finite comparison. For the real equations use the next test. Use the ten-pixel inequality, the new 30 × 30 example and the full stress rectangle. Keep the same shifts. Allow every change below at once.

- Use either neighbour convention. Use any difference variance between the smallest and largest of the 15 estimates. Multiply the resulting statistical and systematic limits by factors from 0.9975 to 1.0025.
- Raise the amplitude cap to 33. Change the nonnegative fitting amplitudes by a total absolute amount at most 0.00075. Lower the sky floor to −0.0151. Change the fitting sky by at most 0.0001 in either direction.
- Keep each kernel normalized by its signed sum. Its distance from the original normalized kernel, measured by the sum of absolute differences, can be at most 0.00001 per pixel. Form every difference from its parent pixels.

The largest difference-radius increase is at most 0.000260. The largest loss is at most 0.000396. The original statistical and systematic projection costs sum to E = 0.551143405. The absolute sum of difference weights is J = 0.1778006327. The absolute sum of folded pixel weights is L = 3.0645570735. Their signed sum has magnitude W = 0.6527271927. Use T = 0.0025, K = 0.00001, S = 0.0001 and H = 0.00075.

The exclusion starts with 0.013032373 − 33 × 0.000329241. Charge TE + (1+T) × 0.000260J + 33KL/2 + SW. The remaining gap exceeds **0.00017229**. The fit starts with at least 0.0029191152 of statistical slack. Charge 2 × 1.000203H + 33K + 0.186007859T + S + 0.000396 + 10⁻⁹. At least **0.00012779** remains. The kernel term uses the zero-sum change and the brightness range [0,33]. This calculation covers the four ten-pixel rows of the earlier finite comparison and common mixtures. The seven earlier binary64 grids use a fixed core radius of 0.0001 arcsec. A common physical core with the area calculation must then have that radius. These are tolerances of the mathematical proof. They are not estimates of instrument uncertainty.

#### Simultaneous test for all real sampling rules

The [combined check](pre-hackathon-research/fifth-round/records/model-links.json) repeats the test for the **16 real variants** over the full stress rectangle. Keep the ten extra pixels, cap 33, K = 0.00001 and S = 0.0001. Set H = 0.003 and T = 0.001. The final amplitudes must remain nonnegative. Each changed kernel must have sum one on the same input stencil. Use one common sampling rule or common mixture across the field. Each difference must use the two predictions from its direct rows. The two parents may have different perturbed kernels. The two neighbour choices and the entire horizontal pair variance range remain available. The pixel variance stays fixed.

- For exclusion, start with 0.013032373 − 33 × 0.000354341. The cost from the previous formula is 0.001168342434064002. More than **0.00017077** remains.
- For the fit, start with the minimum slack above 0.00764156. The cost is 0.007013226859. More than **0.00062833** remains. For a direct pixel the change due to the amplitudes costs at most 1.000203H. A difference can cost twice that amount. Apply the kernel change to the new brightness in [0,33]. Its positive and negative changes each have mass at most K/2. Thus a difference costs at most 33K. The fixed shifts still fit after the reduction of the systematic limits.

These tolerances apply to the ten-pixel test. In the four-pixel test the gap at (50,100) is only 0.000090822. Raising the cap by one costs 0.000512386. The four-pixel inequality would then be inconclusive. Neither analysis includes all possible estimates of the blank sky, spatial variation of the noise or uncertainty from selecting the weights on the same image.

### Moving the grid can change the verdict

**How much does the choice of a coordinate grid matter?** At the published lens settings, use 54.4% of the original systematic allowance. The original grid fails even if it extends without limit. Move every row of nodes by **−3/230 arcsec**. A 24 × 24 source now fits. The data, lens, foreground family, kernel, grid spacing and amplitude cap stay fixed. The two fits may use different coefficients. This is a test of how the model represents light. The calculation does not show that the galaxy moved.

Fix b = 0.4035608056006097 arcsec and γ₁ = −0.1777856049171243. These printed decimals define the test point. They do not state the measurement precision. Keep the other lens settings from section 3. The result covers every core radius in [0,0.0001] arcsec. Take uniform area means of the source and foreground before convolution. Use all 6,680 direct pixels, the eight differences, sky ≥ −0.015 and combined amplitude cap 32. The cap depends on the basis normalization.

Multiply every systematic limit by s. Keep the statistical limits fixed. Use the same shifts in the direct measurements and their differences. For each grid let s⋆ be the infimum of s for which a fit exists. The [rational check](pre-hackathon-research/eighth-round/records/catalogue-replay.json) gives the following closed intervals. Decimal endpoints round outwards.

| Row displacement | Exact lower bound | Exact upper bound | Interval for s⋆ |
|---|---:|---:|---:|
| [Zero](pre-hackathon-research/eighth-round/records/catalogue-base-proof.json) | 314617559/575308682 | 46060605/84178202 | [0.546867392833, 0.547179719995] |
| [−¼ spacing](pre-hackathon-research/eighth-round/records/catalogue-shift-proof.json) | 310091189/572573051 | 466553009/860906350 | [0.541574893296, 0.541932358845] |

The two intervals are more than 0.004935 apart. The reversal holds at every s from the second upper bound through values strictly below the first lower bound. At s = 0.544 the original exclusion has a gap of 0.001649635992. The shifted example uses amplitudes totalling 31.9999998. Its sky is −0.015. This comparison permits a new fit after the grid moves. A failed search for a fit would leave the question open.

#### Why a larger grid cannot repair this example

1. Put h = 6/115 arcsec. The node coordinates on the two axes are (i+½)h+Δ and (j+½)h for any integers i,j. Take Δ = 0 or −h/4. Subtracting Δ from both the row coordinate of each input and the row coordinate of the lens centre preserves the lens-centred position. It subtracts Δ from the final source coordinate relative to the nodes. Keep the foreground and detector fixed.
2. For each detector inequality subtract the statistical and sky costs and a rounding unit from the signal floor. Call the resulting integer D. Round the full systematic cost up to E. Let P be the largest nonnegative upper projection of any unit source or foreground column. All three quantities use units of 10⁻⁹. Any feasible s must satisfy **D ≤ 32P + sE**.
3. The two triples (D,P,E) are (513033975,6200513,575308682) and (502527189,6013625,572573051). Use the area proof on the central 576 nodes and 13 foreground profiles. For the other nodes keep only the positive weights after projection through the kernel. A tent is nonnegative. This omission can only raise its upper projection.
4. Subdivide each contributing input square. Enclose its source positions. The unit tent on an axis is at most one minus the distance from the node to the interval in grid units, clipped to [0,1]. Multiply the two bounds. Take the largest bound over the subsquares for each input and node. The maximum projected column outside the central frame is at most 173419 or 182595 in the same units. Nodes beyond the enclosed coordinate range have no positive contribution. This covers every nonnegative summable sequence on the lattice with the specified combined cap.
5. To prove feasibility, store the integrated bounds for all 6,688 measurements. Reduce each statistical radius by 10⁻⁹. Use the smaller systematic floors from the guarded neighbour check. For each pixel intersect its permitted shift intervals. For each pair constrain the difference of its parent shifts. Check the final integer vector with denominator 10¹⁰. The 24 × 24 example embeds in every larger frame of the same lattice. Thus the intervals apply separately to every such frame and to the unbounded lattice.

The [search over origins](pre-hackathon-research/eighth-round/records/catalogue-scan.json) used this observation to choose the displaced grid. This test gives two verified examples. It gives no probability for a randomly chosen grid and no preferred physical origin.

#### How much does the cap matter at half allowance?

Set s = 0.5. Centre the rectangle at b = 0.403560, γ₁ = −0.177800. Half-widths again use millionths. Use the original grid. Integrate the source. Allow either the 25 foreground samples or the foreground area mean. The [central bounds](pre-hackathon-research/eighth-round/records/half-area.json) and the [exterior bounds](pre-hackathon-research/eighth-round/records/outer-area.json) give these results at cap 32.

| Sky condition | Half-widths | Smallest positive exclusion gap |
|---|---:|---:|
| ≥ −0.015 | (1000,1000) | 0.003124675 |
| ≥ −0.015 | (500,500) | 0.012767843 |
| Any constant | (250,250) | 0.000680731 |

The free-sky vector has exactly zero weight sum. The exterior calculation covers (2000,2000). Its two upper bounds outside the 24-node frame are 0.000156390 and 0.000514733. Neither changes the largest interior projection. The table only claims the smaller rectangles where the interior calculation also gives a positive gap.

At (500,500) a [single 24 × 24 example](pre-hackathon-research/eighth-round/records/positive-50-64.json) with combined amplitude 56.8472977864 and sky −0.015 fits under cap 64. With the area source its statistical fractions are at most 0.995918 and 0.996415. This gives an example where the cap alone changes feasibility. For the four-ray source one row remains unresolved with each foreground. Keep that limitation visible.

### Let every source component move

**Could a better grid origin restore a fit at half the systematic allowance?** No, under the following conditions. Even if every component moves separately, a fit requires **s ≥ 147815639/287227379**, or about **0.514629**. The [quarter-spacing fit](#moving-the-grid-can-change-the-verdict) gives an upper bound of 0.541932 on the best possible s for this larger class. It need not be the best example.

Use the printed lens point b = 0.4035608056006097 arcsec and γ₁ = −0.1777856049171243. Keep the other parameters. Allow every softening radius from zero to 0.0001 arcsec. Here `core_radius_arcsec` names a numerical softening parameter. Use the uniform area mean of the source, either foreground rule, the signed response and the sky floor −0.015. Keep all 6,680 direct measurements and eight differences. Keep the statistical radii and multiply only the systematic limits by s. Each difference uses the changes at its two parent pixels.

A source component has peak one. At position (x,y), a component centred at (a,b′) has brightness

**max(0,1−|x−a|/h) × max(0,1−|y−b′|/h), with h = 6/115 arcsec.**

The centres can be anywhere on the plane. Allow a finite sum, a countable sum or an integral with a finite nonnegative coefficient measure. Add the total coefficient mass to the 13 nonnegative foreground amplitudes. Limit this sum to C = 32. This cap depends on how the model represents brightness. It fixes neither the total flux nor the actual peak.

The [projection for all centres](pre-hackathon-research/tenth-round/records/translated-proof.json) gives the necessary inequality

**574454758 s + 6708786 C ≥ 510312430.**

The numbers use the same scale of 10⁻⁹. The right side is the measured signal less the statistical and sky costs and one unit for rounding. The two coefficients on the left bound the systematic cost and the largest response of any single source or foreground component. At s = 0.5 a fit would require C ≥ 33.252670602401. At C = 32 the gap is 0.008403899. At the nominal s = 1 the inequality is inconclusive.

<details>
<summary>How the calculation includes every real centre</summary>

The [full argument](pre-hackathon-research/tenth-round/records/notes/TRANSLATED_PROOF.md) uses a calculation grid with q = 128 units per h. This grid bounds the response between its nodes. It does not restrict the source positions.

1. In a small detector square replace each ray coordinate by an affine function with a bounded error. Around its centre its affine change Z has mean zero and |Z| ≤ r. Write F(t) = max(q−|t|,0) and G(t) = max(r−|t|,0).
2. For each positive part in the decomposition of F, convexity gives a lower bound at the mean. The line between the two extreme points gives an upper bound. Thus the mean of F(t−Z) lies between F(t)−G(t) and F(t)+[G(t−q)+G(t+q)]/2.
3. Use the upper pair for positive projected weights and the lower pair for negative weights. Bound the covariance by the product of standard deviations. Bound each change of argument by its absolute error. This step permits correlated coordinates within a square.
4. Between two consecutive integers a change of slope d can change a linear interpolation by at most |d|/4. The upper estimate needs a correction of 1/2 at its central corner. The lower estimate needs 1/4 at each outer corner. Apply each correction to both endpoints of the affected interval. Multiply by at most q on the other axis and divide by q².
5. The product of the linear interpolants is a weighted average of four node values. The weights are nonnegative and sum to one. The largest corrected node therefore suffices. A separate bound covers all centres outside the finite calculation by retaining all possible positive contributions there.

The proof uses integer sums after the optical enclosures. Each calculation grid is a numerical device. Neither the spacing of this grid nor the value at its largest node is a measurement of the galaxy.

</details>

#### How much new light would a fit need?

The [transfer calculation](pre-hackathon-research/tenth-round/records/shape-limits.json) uses the same inequality. Fix C = 32 and s = 0.5. Add an arbitrary nonnegative image V before convolution. Give this image **no coefficient charge**. It may represent a missing source component, extra foreground light or a defect in the optical model. Let L = Kᵀw for the detector weights w after folding the differences into their parent pixels. Any fit must satisfy LᵀV ≥ 0.008403899.

- The positive entries of L sum to at most 0.661066760215. Thus at least one input mean of V is ≥ **0.012712632831**.
- The largest entry is at most 0.108023173655. Thus the sum of V is at least 0.077797186619. For uniform means this gives an integral over the input image of at least **0.000280069871 native units × arcsec²**.
- If V can have either sign, Σ|Lⱼ| ≤ 1.685952682629 gives max |Vⱼ| ≥ 0.004984658873.

These are necessary changes **within the model**. No location, type of light or physical substructure follows. They concern the image before convolution. A high amplification by the lens can change the relation to intrinsic flux.

#### What if the response or the lens changes?

The first two tests use C = 32 and s = 0.5. The [combined test](#let-each-pixel-change-its-own-response) below uses smaller changes in the lens settings.

1. **Clipping the negative entries.** Keep all other settings fixed. Use one common mixture of the clipped response P and the original K. Across the input square, sum the positive entries of (P−K)ᵀw and multiply by 32. The maximum cost is 0.006531463129. The remaining gap is at least **0.001872435871**. Thus clipping alone cannot restore the half-allowance fit. This result concerns the fixed-width class. An unrestricted source has a different [response dependence](#how-the-position-of-the-negative-entries-changes-the-answer).
2. **Several small changes together.** Change b by at most 0.000002 arcsec and γ₁ by at most 0.000002. Change each half-width independently by at most 0.00001 of h. Lower the sky floor to −0.0151. At each detector pixel allow a normalized response on the same stencil within absolute distance Σ|ΔK| ≤ 0.00005 of K. Every difference still uses the same parent pixels. Each response row must sum to exactly one. At least **0.001151598473** remains. These widths measure what this calculation proves. They are not estimates of calibration error.

To check the second test let A = Σ|Lⱼ| and let J be the sum of |Lⱼ| times the largest lens-centred radius in input pixel j. The record gives J ≤ 0.582507739652 arcsec. Use the [joint bound on the deflection](#step-3-a-source-with-no-second-image-in-the-field) and the shear bound |z| per unit change. Let aₘ be the maximum unit deflection. It is 2q atanh(f)/[(1+q)f]. Summing the first 80 terms of atanh(f)/f and bounding the positive tail by f¹⁶⁰/[161(1−f²)] gives 1.025164022220 ≤ aₘ ≤ 1.025164022223. First move the ray at the original widths. Then change the widths at the new ray position. The product of the two tents changes by at most √2/h times the distance moved. A relative width change of at most δ changes each peak-one tent by at most δ. For bounds B on |Δb| and G on |Δγ₁| the cost is at most

**32[√2(aₘBA+GJ)/h + 2δA].**

The response term costs at most 16 × 0.00005 × Σ|wᵢ|. The height is in [0,32] and the row change sums to zero. Subtracting 16 from every height proves the factor 16. The earlier bound aₘ ≤ 1.05 gives the more conservative gap 0.001078959749. The sky term costs 0.0001 |Σwᵢ|. Apply the response change last to the already changed scene. This accounts for all products of the changes.

#### Let each pixel change its own response

**Even independent clipping cannot restore a fit at s = 0.5.** Keep the fixed-width source family with arbitrary centres and C = 32. Let each detector pixel use its own response between K and P. Each difference still uses its two parent pixels. For this bound, allow every input height to vary independently in [0,32]. The largest increase in the weighted prediction then occurs at full clipping in every pixel. A stronger argument below allows separate changes to individual entries.

**Check the maximum.** Fold the difference into its parent weights w. The support has 27 pixels. Write Δᵢ for row i of P−K. For row fractions tᵢ between zero and one the largest change over all input heights in [0,32] is

    32 Σⱼ max(0, Σᵢ tᵢ wᵢ Δᵢⱼ).

This is a bound on the fit change because the input heights of a real scene need not vary independently. The displayed expression is convex in each tᵢ. Moving one coordinate to an endpoint cannot decrease its maximum. An exact search can therefore cover 2²⁷ choices. Start with full clipping as a candidate. At each partial choice add the current sum of positive entries to the sum of the remaining individual positive masses, including the signs of w. This bounds every completion by subadditivity. Visit the largest absolute weights first. The [integer check](pre-hackathon-research/tenth-round/records/shape-limits.json) visits 593 nodes and proves an upper cost of 0.006531463129. Full clipping attains the exact maximum before rounding. Charging all rows separately by absolute variation would give more than the initial gap.

**Allow individual response entries to change.** For each row use

    K′ᵢ = (Kᵢ + tᵢ Jᵢ)/(1 + tᵢ),    0 ≤ tᵢ ≤ t.

Each Jᵢ is any nonnegative row of sum one on the same stencil. Let η be the absolute sum of the negative entries of K. It lies between 0.000101452548 and 0.000101452549. Choosing t = η includes removal of any fraction of each negative entry independently, followed by normalization. The added weight can also go to other positions.

The key restriction comes from fitting the data. Let V be the input image with foreground, 0 ≤ V ≤ H = 32. Write zᵢ = K′ᵢ V, excluding the sky. Then −ηH ≤ zᵢ ≤ (1+η)H. Exactly,

    (1+t)zᵢ − Kᵢ V = tᵢ Jᵢ V + (t−tᵢ)zᵢ.

The right side lies in [−tηH, t(1+η)H]. Put W₊ = Σ max(wᵢ,0) = 1.1481258761 and W₁ = Σ|wᵢ| = 2.6600709144. The detector data require wᵀz ≥ D = 0.223085051. The original optical bound gives wᵀKV ≤ H × 0.006708786. Thus every fit must satisfy

    (1+t)D ≤ H × 0.006708786 + tH(W₊ + ηW₁).

This bound uses the signed measured signal. It avoids charging a full correction against every negative detector weight. Divide the violation by 1+t to return to detector units. The table uses the exact negative mass η from the normalized file. The first row also covers full clipping. It improves the earlier 0.001872435871 bound by using the measured signal.

| Allowed changes at s = 0.5 | Lower bound on the remaining gap |
|---|---:|
| Independent additions with t = η, including entry-by-entry clipping | 0.004697809340 |
| Independent additions with t = 0.00022 | 0.000368190649 |
| The combined test below | 0.000202503488 |

For the combined test take t = η. Permit |Δb| ≤ 0.000001 arcsec, |Δγ₁| ≤ 0.000001 and relative width changes up to 0.000005. Lower the sky floor to −0.0151. After the addition and normalization, allow another change per pixel of absolute sum at most 0.000045. Each row must still sum to one. Increase the original optical upper bound by half the preceding lens and width cost. Reduce D by 0.0001 |Σwᵢ| + 16 × 0.000045 W₁. Apply the same inequality. These are deterministic model variations. The experiment supplies no measured bound on the telescope response.

### Which smooth profiles can rectangles represent?

**Give each component its own size as well as its own position.** Return to the printed b and γ₁ above. Keep the same uniform area rule, statistical radii, shared pixel shifts, two foreground rules, signed response, sky floor and range of softening. Allow any nonnegative mixture of unit-height source rectangles with sides parallel to the source axes. The sum of the mixture weights plus the foreground amplitudes is C. Both coordinates of every rectangle endpoint can vary continuously.

The [finer rectangle calculation](pre-hackathon-research/tenth-round/records/rectangle-fine.json) gives

**609604741 s + 9220047 C ≥ 403906761.**

At C = 32 this gives **s ≥ 108865257/609604741**, about 0.17858335. The [first calculation](pre-hackathon-research/tenth-round/records/rectangle-proof.json) gave only 62291881/609604741, about 0.10218. These two bounds illustrate the effect of numerical resolution. Neither calculation finds the exact maximum for a real rectangle. At s = 1 neither excludes the model.

Each product f(x)g(y) of two nonnegative unimodal functions bounded by one has a rectangle representation of cost at most one. Here unimodal means that every positive superlevel set is an interval or empty. Draw two independent thresholds uniformly between zero and one. A point belongs to the product of the two superlevel intervals with probability f(x)g(y). This gives the representation. It includes products of tents with arbitrary widths, asymmetric profiles and aligned Gaussians. The product's own superlevel set need not be a rectangle.

**How the optical bound works.** The [rectangle proof](pre-hackathon-research/tenth-round/records/notes/RECTANGLE_PROOF.md) encloses each small detector area within one auxiliary grid unit of an assigned source position on each axis. Count a positive contribution wherever it could enter a rectangle. Subtract a negative contribution only if it must enter. Removing two layers from every side of the enlarged index rectangle suffices. At the boundary, clamped nodes cannot enter the smaller rectangle. For uncertain cells retain the possible positive contribution. Interval sums and a search over row limits then cover the continuum of rectangles. Twice the auxiliary rate reduces the cell width by half. It leaves the admissible sky unchanged.

#### An exact cost for an aligned profile

A [Sérsic profile](https://arxiv.org/abs/astro-ph/0503176) describes how a galaxy becomes fainter with radius. Normalize its peak to one. A change of length scale absorbs the usual positive radial coefficient. For axes of lengths a and b′, write

**F(x,y) = g(u+v),  u = ((x−x₀)/a)²,  v = ((y−y₀)/b′)².**

For a Sérsic index n > 0 take g(t) = exp(−tᵏ), with k = 1/(2n). The following calculation also works for other radial laws.

Define the **rectangle cost** as the infimum of the total nonnegative coefficient mass in an exact representation by indicators of rectangles with sides parallel to the axes. Infinite mixtures are permitted. Assume g is continuous on [0,∞), twice continuously differentiable for t > 0, nonincreasing from 1 to 0, with g′ tending to 0 at infinity. Then

**rectangle cost = ∫₀^∞ t |g″(t)| dt.**

If the integral diverges there is no finite-cost representation. The cost is for the entire plane. Representing a function only at a finite set of points is a different problem. For comparison, [Pavlides and Wellner](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318987/) study mixtures of uniform densities on rectangles anchored at the origin. Here the rectangles can move and each has height one.

<details>
<summary>Proof of the optimal rectangle cost</summary>

Translations and positive changes of scale on the axes preserve rectangle cost. Work with centre zero and a = b′ = 1.

**Necessity.** The mixed derivative of a rectangle indicator, in the sense of distributions, has at most four unit corner masses with alternating signs. Acting on a smooth test function of absolute value at most one gives a value of magnitude at most four. A representation of mass M therefore gives a mixed derivative of total variation at most 4M. This argument also covers open boundaries and degenerate intervals. In each open quadrant the mixed derivative of F is 4xy g″(x²+y²). The integral of its absolute value there is

    ∫₀^∞ ∫₀^∞ |g″(u+v)| du dv = ∫₀^∞ t |g″(t)| dt.

Sum over four quadrants. Restricting the derivative to these open sets cannot increase total variation. This proves the lower bound, even for an infinite integral.

**Sufficiency.** Assume a finite integral. Let h = −g′ ≥ 0. For every x and y,

    F(x,y) = ∫₀^∞ 1{x² ≤ r} h(r+y²) dr.

For r > 0 the nonnegative function fᵣ(y) = h(r+y²) has zero limits at both ends of the real line. Its derivative has total absolute integral 2∫ᵣ^∞ |g″(t)| dt. The positive and negative parts of that derivative have equal mass Dᵣ = ∫ᵣ^∞ |g″(t)| dt.

To obtain an interval mixture, use the positive derivative as the density of left endpoints. Use the magnitude of the negative derivative as the density of right endpoints. Their cumulative masses differ by fᵣ(y) ≥ 0. Pair the two endpoints at the same cumulative mass z in (0,Dᵣ). The left endpoint is no larger than the right endpoint. The mass of intervals [left,right) containing y is exactly fᵣ(y). Both endpoint distributions have densities. For each fixed y, the mass of endpoints equal to y is zero. Closing both ends therefore leaves the represented function unchanged at every point. Empty intervals cost nothing and can be omitted. Generalized inverses can be defined by infima over rational positions, so the endpoints are measurable in r and z.

Multiply each such interval by [−√r,√r] on the first axis. Integration over r yields the desired rectangles. Their total mass is at most ∫₀^∞ Dᵣ dr = ∫₀^∞ t |g″(t)| dt. The value at r = 0 is immaterial. This proves equality. Nonnegative integration justifies changing the order of integration. The detector projection is a finite signed sum on bounded integrands with a finite coefficient measure.

</details>

#### Consequences for galaxy models

For the Sérsic family the exact cost is 1 if n ≥ 1/2. For smaller n it is **2k exp(1/k−1) − 1**. Indeed, h(t) = k t^(k−1) exp(−tᵏ) is decreasing for k ≤ 1. For k > 1 it first increases, then decreases. Its maximum occurs at t₀ᵏ = 1−1/k. Integration by parts on either side of t₀ gives the formula. The cost increases with k > 1.

Use a common sum of peak amplitudes of at most 32, including the foreground. For a Sérsic profile written with brightness Iₑ at the effective radius and radial coefficient bₙ, the charge starts from the central brightness Iₑ exp(bₙ). The cap applies to that brightness before any rectangle cost. It does not limit integrated flux. If every source component costs at most c ≥ 1, substitute C = 32c in the rectangle inequality. One can also charge the components individually. The [arithmetic record](pre-hackathon-research/tenth-round/records/shape-limits.json) bounds the exponential with alternating series and rounds the limits down.

| Allowed aligned Sérsic indices | Upper cost per unit peak | Necessary s, rounded down |
|---|---:|---:|
| n ≥ 0.5 | 1 | 0.178583 |
| n ≥ 0.4 | 1.046827 | 0.155919 |
| n ≥ 1/3 | 1.149594 | 0.106181 |
| n ≥ 0.3 | 1.234401 | 0.065136 |
| n ≥ 0.27 | 1.338088 | 0.014952 |

At n = 0.25 this earlier rectangle inequality is inconclusive. The [disk test](#circular-and-tilted-galaxies) covers the circular case. A circular profile has no preferred direction. An elliptical profile in this table must have its axes parallel to the source axes. The formula gives the exact cost of representing each profile. It does not give an exact fit threshold, or the minimum cost of a sum of several profiles.

<details>
<summary>Rotated ellipses with index at least one half</summary>

For any orientation let ρ be the ratio of minor to major axis length. A cost of **1/ρ** suffices when n ≥ 1/2. This bound need not be sharp. In particular, any mixture with ρ ≥ 0.8 under the same amplitude limit requires s ≥ 0.057586. If ρ ≥ 0.75, it requires s ≥ 0.017253.

First use an elliptical Gaussian with covariance Σ and unit peak. Write d for its smaller eigenvalue. Convolve the unit-peak circular Gaussian with covariance dI with a Gaussian probability law of covariance Σ−dI. This law can be supported on a line. Addition of independent Gaussian vectors gives covariance Σ. The peak of the convolution is d/√det Σ = ρ. Multiplication by 1/ρ restores unit height. Each translated circular Gaussian has rectangle cost one.

**If the angle is known**, put r = Σ₁₂/√(Σ₁₁Σ₂₂). Replace dI by the diagonal matrix D = (1−|r|) diag(Σ₁₁,Σ₂₂). The remainder Σ−D has nonnegative diagonal and zero determinant. The same argument gives cost at most √(det Σ / det D) = √[(1+|r|)/(1−|r|)]. The product Σ₁₁Σ₂₂ is largest at equal diagonal entries because their sum is fixed. Thus |r| ≤ (1−ρ²)/(1+ρ²). The new bound ranges from one for aligned axes to 1/ρ at 45 degrees.

For 0 < k < 1, put J = ∫₀^∞ (1−exp(−u))u^(−1−k) du. This is finite and positive. Scaling the variable gives tᵏ = ∫₀^∞ (1−exp(−ut))u^(−1−k) du/J. Restrict the integral to [1/m,m]. The resulting measure ν has finite mass A. Exponentiating the negative integral gives

    exp(−A) Σⱼ₌₀^∞ (∫ exp(−ut) dν(u))ʲ / j!.

This is a probability mixture of Gaussian radial factors with the same axis ratio and orientation. The term j = 0 is a constant. Increasing rectangles cover that term in the limit. The functions converge pointwise to exp(−tᵏ) and stay between zero and one. Dominated convergence transfers the detector bound. To obtain an exact mixture, take a weakly convergent subsequence of the rate distributions on the compact interval [0,∞] with infinity added. For t > 0 use value zero at infinite rate. Continuity of g at zero excludes an atom at infinity. Its limit zero at large t excludes an atom at zero. For k = 1 the first Gaussian construction already suffices.

</details>

### Circular and tilted galaxies

**Changing the shape changes the exclusion.** In this test the source can contain many galaxies. Each galaxy can have its own centre and size. Let s multiply the systematic error limits. A fit requires s above a calculable lower bound. This test gives no probability that the model is correct.

Use the open F277W image, 6,680 direct rows and eight differences. Use the original four neighbours and the same shift for a pixel in each equation. Keep b = 0.4035608056006097 arcsec and γ₁ = −0.1777856049171243. Allow a core radius from 0 to 0.0001 arcsec. Average the source over each detector pixel. Use the signed response, either foreground rule and a constant sky of at least −0.015. Keep the sum of peak amplitudes at most 32, including the 13 foreground amplitudes. This limit depends on the representation. It does not bound the total flux.

**For circular profiles with uniform detector-area means**, a fit requires s ≥ 159549100/590922517 > 0.27000003. A nonincreasing circular profile of unit peak is an average of filled disks. At each height, take the disk where the brightness exceeds that height. Integrate from zero to one. This includes every positive circular Sérsic index. The [disk proof](pre-hackathon-research/thirteenth-round/records/shapes/DISK_PROOF.md) bounds the response for all centres and radii. It gives 368213260 ≤ 6520755 × 32 + 590922517 s. At s = 0.27 the gap is only 20.41 × 10⁻⁹. The search target was chosen to test 0.27. The [single-disk example and upper enclosure](pre-hackathon-research/thirteenth-round/records/shapes/disk.json) put the maximum weighted disk response between 0.003836 and 0.006521. The upper endpoint need not be close to the maximum. A high Sérsic index can use much of the peak budget because the central brightness is Iₑ exp(bₙ). An independent numerical check found about 0.02628 for a small disk around one ray under the four-ray rule. These weights give no such exclusion for that sampling rule.

**For disks and rectangles together with uniform detector-area means**, let C be the total mass of a nonnegative mixture of unit-height disks and axis-aligned rectangles, plus the foreground amplitudes. The [joint proof](pre-hackathon-research/thirteenth-round/records/shapes/JOINT_PROOF.md) gives one inequality for both shapes.

    403906761 ≤ 7811325 C + 609604741 s.

At C ≤ 32 this gives **s ≥ 153944361/609604741 > 0.25253143**. It includes products of two linear tents of arbitrary widths. Each tent is an average of interval indicators. The [coordinate change](pre-hackathon-research/thirteenth-round/records/shapes/WARPED_PROOF.md) improves the numerical rectangle bound. It leaves the physical lens unchanged. The disk calculation uses the original angular coordinates.

At s = 0.25 the joint gap is 0.00154317575. The [shifted tent fit](#moving-the-grid-can-change-the-verdict) belongs to this joint family. Thus for the joint family with an area-mean foreground the infimum of s lies in [0.25253143, 0.541932358845]. This upper bound uses tents. It gives no fit for disks alone.

**Foreground sensitivity.** These weights depend on the bright foreground core. In a separate numerical check, shifting only the foreground centre by +0.003 arcsec along y (0.05 pixel) removed the positive lower bound from both tests. This check was a sample. Losing the inequality does not give a fit. Neither inequality excludes s = 1. The observations alone do not establish a defect in the background galaxy profile.

#### Galaxies at any angle

Here the source still uses uniform detector-area means. The rectangle cost c is the infimum of the total rectangle coefficient mass needed to represent a unit-peak profile. If an infimum is not attained, apply the inequality to budgets approaching it. For a common upper cost c ≥ 1 use C ≤ 32c. Disks and foregrounds can each retain cost one when charged separately.

For a Gaussian of covariance Σ define r = |Σ₁₂|/√(Σ₁₁Σ₂₂) and h = r/√(1−r²). If ρ is the minor-to-major axis ratio, h ≤ (1/ρ−ρ)/2. Equality holds at 45 degrees. The [Gaussian proof](pre-hackathon-research/thirteenth-round/records/tilted/TILTED_PROOF.md) bounds the cost from below by the total variation of the mixed derivative divided by four. It constructs a mixture for the upper bound. For small h, c = 1 + h² log(1/h) + O(h²). As h grows without limit, c/h tends to √(2π/e). The exact cost for a general finite tilt remains open.

For n ≥ 1/2, a positive mixture over Gaussian scales preserves the upper bounds. At any orientation, c ≤ 1 + 0.65(1/ρ−ρ)/2 for ρ ≥ 0.82. For ρ ≤ 0.82, c ≤ 0.926251/ρ. The [inclined profile proof](pre-hackathon-research/thirteenth-round/records/tilted/INCLINED_PROOF.md) also covers smaller indices. It bounds the variation of the interval weights by an angular integral. The triangle inequality in this step can overestimate the cost, even at zero tilt.

| Minimum Sérsic index n | Minimum ρ | Upper cost per unit peak | Necessary s, rounded down |
|---|---:|---:|---:|
| 1/2 | 0.90 | 1.043168 | 0.234830 |
| 1/2 | 0.80 | 1.157814 | 0.187821 |
| 1/2 | 0.75 | 1.235002 | 0.156171 |
| 1/2 | 0.60 | 1.543752 | 0.029571 |
| 0.4 | 0.85 | 1.315995 | 0.122960 |
| 0.4 | 0.80 | 1.436499 | 0.073549 |
| 0.4 | 0.75 | 1.584729 | 0.012769 |
| 1/3 | 0.90 | 1.500466 | 0.047320 |

Use the `fine_s_million` fields in the [Gaussian table](pre-hackathon-research/thirteenth-round/records/tilted/tilted.json) and the [inclined table](pre-hackathon-research/thirteenth-round/records/tilted/inclined.json). Every row also allows circular disks in the same mixture. The bounds exclude fits below the listed limits. They give no construction at equality.

### Can a dark centre produce any image?

**Yes, in one precisely specified model.** This result applies to a range containing the published lens scale. It changes what we can infer if we remove the source grid and every brightness limit.

Choose any 101 × 101 array of real numbers on detector offsets −50 through 50. Fix b from 0 to 0.44 arcsec, |γ₁| ≤ 0.20 and |γ₂| ≤ 0.025. Keep the centre, offsets, ellipticity and orientation in section 3. The core radius can be anywhere from zero to 0.0001 arcsec. Use the exact signed array for the discrete point spread function after the pixel means.

For **each** such lens and array there is a smooth, nonnegative source that gives the whole array exactly. The source is zero throughout the closed disk of radius **1.032 arcsec** around the source origin. It is also zero outside a finite region. Use zero foreground, sky and systematic shifts. One source gives the result for all seven real midpoint grids **and** the exact area average. Each axis has 2, 4, 8, 16, 32, 64 or 128 midpoints. A different lens or array can require a different source. The construction permits arbitrarily large brightness and arbitrarily fine detail.

This is a failure of inference in the mathematical model. Small negative entries in a finite response array can cancel very bright light. The construction gives no evidence that the observed galaxy contains that light. A nonnegative intensity response cannot turn a nonnegative input into arbitrary negative numbers. The source grids and amplitude limits in the other experiments exclude this construction.

**Limits of this model.** Keep the response centred on the specified pixel. Use a 35-pixel border on all sides. Ignore response outside the supplied array. The lens law must hold across the participating input pixels, which extend to about 7.3 arcsec. The error model fixes the noise independently of the proposed brightness. It does not charge the extra photon noise that bright components could cause before cancellation. The signed array specifies a numerical model. It does not establish that the telescope can hide that light.

#### Step 1. A row with two opposite signs

The [exact kernel check](pre-hackathon-research/sixth-round/records/signed_rows.json) uses the open kernel alone. Two decoders agree on every entry. Of the 4,169 nonzero entries, 349 are negative. The outer nonzero rows have offsets −34 and +34. Each has 31 nonzero entries at columns −15 through 15. The signed sum of the entire kernel is positive. Divide every entry by that sum.

For either outer row write kₘ for its entries. For inputs v at columns −65 through 65 the 101 output values are (Tv)ⱼ = Σₘ kₘ vⱼ₋ₘ. Set the first 30 inputs to zero. In order of increasing j, solve for vⱼ₊₁₅. Its coefficient k₋₁₅ is positive. Thus any output row has a real solution.

Now form P(t) = Σₘ kₘ t^(m+15). On **both** rows P(0) > 0, P(1/64) < 0 and P(1) > 0. The record gives these three values before normalization. Dividing by the positive signed sum preserves all signs and all zero equations. A positive root t exists. Put zₗ = t^(65−l). Then (Tz)ⱼ = t^(50−j) P(t) = 0. Every component of z is positive. Add Lz to the real solution, with L the maximum of zero and all −vₗ/zₗ. This makes every input nonnegative without changing any output.

An independent integer check avoids rounding a root. After clearing denominators, choose 30 positive initial integers close to a geometric progression. Include the 101st power of the leading coefficient as a factor. Solve the remaining 101 equations by integer division. Verify every division, all 131 signs and all 101 output zeros on each row.

#### Step 2. A dark strip in front of the detector

Let U be the lensed image before convolution. Start with zero everywhere. For detector rows i = 0,…,50, subtract the effect of previously assigned inputs. Supply the resulting residual from input row i+34, using the first outer row of the kernel. It cannot change any earlier output. For i = −1,…,−50 do the same with row i−34 and the other edge.

All nonzero inputs lie in rows −84 through −35 or 34 through 84 and columns −65 through 65. The original border contains all these positions. This construction has no periodic boundary. Set the measured pixels to the required 6,680 values. The eight differences follow automatically. The other detector values can be chosen freely.

#### Step 3. A source with no second image in the field

A separate argument is necessary. A gravitational lens can map different image positions to the same source position. The independent pixel assignments in step 2 would then conflict.

Measure angles in arcseconds. Write z for an image position relative to the lens centre C. Write R for the rotation in section 3 and Γ for the shear matrix. Let A = I−Γ. The source position is β(z) = C + Az − b R α(Rᵀz). The unit-scale deflection α uses the two inverse functions in section 3. Let ε be the squared core radius. Here 0 ≤ ε ≤ 10⁻⁸. Define the deflection to be zero at the single undefined central point when ε = 0.

1. Since Γ² = (γ₁²+γ₂²)I, the smallest singular value of A exceeds 0.79. Also |C| < 0.086. The kernel check verifies 0.558 < q < 0.559 and 0.829 < f < 0.830.
2. The norm of α is below 1.05. A positive ε can only reduce the absolute values of the components. At ε = 0 write the direction as (cos θ, sin θ) in the first quadrant. The derivative of the pair of inverse functions before multiplication by 2q/[(1+q)f] is f(−sin θ, cos θ)/ψ. Its dot product with the pair is nonnegative by atan x ≤ x and atanh x ≥ x for nonnegative arguments in their domains. Thus the largest norm is on the second axis. The rational check bounds the prefactor by 0.87 and atanh f by 1.2.
3. On the selected input squares |z| > 2, including the closest edges. Hence |β(z)| > 0.79 × 2 − 0.44 × 1.05 − 0.086 = **1.032**.
4. For any other image point z′ at distance at least 1.17, |β(z)−β(z′)| ≥ 0.79 × 1.17 − 2 × 0.44 × 1.05 = 0.0003. For a shorter segment every point on it has radius r ≥ 0.83. In rotated coordinates w put P = wwᵀ/r². Differentiation gives

   **Dα = 2q/[(1+q)ψ] × [I − P + diag(ε/(r²+ε), ε/(q²r²+ε)) P].**

   Thus ‖b Dα‖ ≤ 2b[1+ε/(qr)²]/[(1+q)r] < 0.69. Integrating the derivative along the segment gives |β(z)−β(z′)| ≥ 0.10 |z−z′|. This proves uniqueness even against points outside the detector. The derivative is invertible on each selected square.

#### Step 4. One smooth source for both ways of sampling

Inside each open input square choose a smooth function from zero to one. Make it equal to one around every midpoint in the seven finite grids and zero near the boundary. Add a nonnegative smooth function away from the samples. The first function has mean less than one. Scale the addition so that the sum has mean one. Multiply the result by the assigned input value. Transfer it to the source plane by the smooth inverse of β on that square. Extend by zero and add the finitely many functions. Step 3 ensures that no other point sees the added light. This gives the claimed smooth source.

The nearest midpoint is at least 0.06/256 arcsec from a square boundary. The separation estimates give at least 0.0000234375 arcsec in the source plane. For the seven grids, the construction can include finitely many displaced evaluations. Each displacement must be at most 0.000010 arcsec in the source plane. The argument also covers other samples at least 0.06/256 arcsec from the edges of their input square. This last statement requires that error bound. It does not assign an accuracy to a mathematics library.

#### Which other kernels can have this problem?

For freely chosen nonnegative input pixels on the integer lattice there is an exact criterion. It concerns **all finite output windows**. The input can use the full border needed for the convolution. It gives a test for the response matrix before imposing a lens or a brightness limit.

Represent a nonzero finite kernel K by the Laurent polynomial p(X) = Σₖ Kₖ Xᵏ. This notation allows negative powers. Take the convex hull of the nonzero tap positions. For each nonempty face F, including the whole hull, retain just the terms on that face to form p_F.

**Every nonempty finite output window can take every real value vector if and only if some p_F vanishes at a point with all coordinates positive.**

To prove this, fix an output window. Its attainable vectors form a closed cone generated by finitely many columns. It fails to fill the output space exactly when some nonzero weight vector w on that window has Kᵀw ≥ 0 component by component. This follows by separation of a point from a closed convex cone. The array Kᵀw contains the coefficients of p(X⁻¹) times the polynomial of w. The product cannot vanish identically. Conversely, any such polynomial multiplier has finite support and fits in some finite output window. Translation only multiplies it by a monomial. The [Handelman theorem as presented by De Angelis and Tuncel](https://link.springer.com/chapter/10.1007/978-1-4613-0165-3_24) states exactly when a nonzero multiple with nonnegative coefficients exists. It exists if and only if **no** face polynomial has a positive zero. Reflection of all exponents preserves this test. To check the sign convention, the full polynomial has constant sign on the connected positive orthant if there is no zero. Each face polynomial is a limit of positive rescalings along a normal to that face. It has the same strict sign if it has no zero. If necessary apply the positive form of the theorem to −p and reverse the sign of the multiplier. A monomial shift removes negative exponents. If the hull lies in a smaller affine subspace, translate one exponent to the origin and use a lattice basis for the span. The Laurent polynomial statement also applies directly in that case. The two implications give the result.

For the obstruction used here there is a short direct check. In a product of two nonzero polynomials, the terms on an exposed face are the product of the two corresponding face polynomials. A positive zero on that face survives multiplication. A nonzero polynomial with nonnegative coefficients is strictly positive there. This contradiction rules out the separating weights.

The classification alone gives no location for the light. Steps 1 to 4 supply the location and the common intrinsic source for this kernel. For a kernel without any such zero, the theorem guarantees an obstructed window somewhere. It does not identify the smallest window. The role of light outside an observed field is well established in [astronomical image reconstruction](https://doi.org/10.1051/0004-6361:20052717). The polynomial criterion uses an existing theorem. No priority claim is made.

### Where the data require light without a source grid

The [dark-centre construction](#can-a-dark-centre-produce-any-image) needs unusually bright inputs far from the centre. The open data give lower bounds on how bright these inputs would have to be. This is a different test from counting source nodes.

Let U be the lensed source brightness in each input pixel **before** convolution. Allow every U to be a separate nonnegative number. Define the outer set as the 21,396 input positions in the 171 × 171 square whose centres are farther than 50 detector pixels (3 arcsec) from the origin. This set refers to the model before convolution. It is not a set of observed pixel values. The inner set includes the masked positions. Use the signed kernel, the nominal measurement allowances, the 13 foreground functions and sky ≥ −0.015. There is no upper bound on the inner source brightness or on any nonnegative foreground amplitude.

**What would it take to make a patch dark?** If every U in one patch is zero, the three lower bounds in its row must all hold. The sum has no area factor. These are necessary conditions, rounded down. They need not be attainable.

| Input rows and columns, inclusive | Smallest required outer peak | Smallest required outer sum | Smallest required outer mean |
|---|---:|---:|---:|
| −1 to 1, −7 to −5 | 4,304,625 | 78,040,142 | 3,647 |
| −2 to 2, −7 to −5 | 7,307,668 | 132,488,210 | 6,192 |
| −5 to 5, −9 to −6 | 906,573 | 16,579,637 | 774 |

**One conditional example.** Limit the peak of the outer U values to 100,000 native units. This is a test assumption. The measured image does not supply that limit. Use b = 0.403560 ± 0.002 arcsec, γ₁ = −0.177800 ± 0.002 and the fixed γ₂ from section 3. Allow any core radius from zero to 0.0001 arcsec. For the real ray map and either foreground rule, the [three projections](pre-hackathon-research/sixth-round/records/localization.json) give these lower bounds.

| Patch | Sum of U on patch | Largest U on patch | Radius of enclosing source disk about (0,0) |
|---|---:|---:|---:|
| 3 × 3 | 0.327546975760 | 0.084301565603 | 0.134323 arcsec |
| 5 × 3 | 0.540258030836 | 0.122558414112 | 0.146266 arcsec |
| 11 × 4 | 0.038183105244 | 0.007420015277 | 0.336471 arcsec |

The source supplies U through a nonnegative weighted mean of brightness along the rays in a pixel. The mean cannot exceed the supremum over those ray positions. Thus the second row requires a source brightness supremum of at least **0.122558414112** somewhere in the disk of radius **0.146266 arcsec**. A continuous source attains its maximum on this closed disk. The disk centre is a model coordinate, not an inferred galaxy centre. The [24-node example](#average-the-light-over-each-square) supplies an actual fit in the stated range. Its source amplitudes sum to less than 32. The nonnegative bilinear weights sum to at most one at each position. Thus it satisfies the assumed outer limit.

**An integral of the intrinsic brightness.** With uniform pixel-area averages the third patch also requires an integral of at least **0.000005498367 native units × arcsec²** in a disk of radius 0.225746 arcsec about (y,x) = (−0.02,−0.14). Point samples alone cannot imply this integral bound. Arbitrarily narrow bright features can have small integrals. No conversion to physical luminosity is justified.

**Check the projection.** For each patch, let d be direct detector weights and t the weights on the eight differences. Add each difference weight to the first parent and subtract it from the second. Call the resulting vector w. The [stored weights](pre-hackathon-research/sixth-round/records/projections.json) give w and t with denominator 10¹⁴. Recover d by reversing the operation. For the first two patches only the difference (0,−6) minus (0,−4) has a nonzero weight. The third needs no difference. These projections use 636, 687 and 638 nonzero folded weights, respectively. Each projection has one positive detector weight. Its offset is (0,−6), (0,−6) and (0,−7), respectively.

1. Let V denote the data, R the statistical radii, S the systematic limits and W = Σwᵢ ≤ 0. Form A = ΣwᵢVᵢ − Σ|dᵢ|Rᵢ − Σ|tₖ|Rₖ − Σ|wᵢ|Sᵢ − (−0.015)W. The difference radii have their own indices. The shared shifts enter once. The lower values of A in patch order are 0.044605429324, 0.074010610370 and 0.005865727276.
2. For each input compute Lⱼ = Σᵢ wᵢ K[i−j]. Here K is the normalized signed kernel. Check ΣL = W. Every foreground projection has a strictly negative upper bound. Thus A ≤ ΣLⱼUⱼ. All L on inner inputs outside the patch are nonpositive.
3. For a set X let P(X) = Σⱼ∈X max(Lⱼ,0) and Q(X) = maxⱼ∈X max(Lⱼ,0). Its contribution is at most P(X) times the peak or Q(X) times the sum. For a dark patch, divide A by P or Q of the outer set. For an outer peak limit B, subtract B times the outer P from A. Divide the remainder by P or Q of the patch. All signs and products through convolution use exact rational values.
4. For the foreground, allow the full range [0,1] outside the central 41 × 41 square for each unit profile. Inside that square, enclose the five narrowest profiles over every subcell of width 0.012 arcsec. For the broader ones use the 25 subcell centres. Reserve a mean error no larger than 0.012²(1+0.46839⁻²)/(24σ²). This uses the Gaussian second derivative on each axis. Bound exp(−v) between max(0,1−v) and 1/(1+v) at the exponent divided by 2²⁴. Square the bounds 24 times with outward rounding. The real calculation also includes a 2⁻³³ reserve per sample. Different numerical evaluations must stay within this reserve to use that extension.

**Check the conversion to source coordinates.** Use the notation of the dark-centre proof. Set g = √(γ₁²+γ₂²), P = zzᵀ/|z|² and p = 2bq/[(1+q)ψ]. Differentiation gives Dβ = B−E where B = I−Γ−p(I−P). The correction E comes from the diagonal term of Dα. Its norm is at most pε/(q|z|)².

- The quadratic form q²u²+v² has determinant q² and y,y entry m = q² sin²φ + cos²φ. Completing the square gives ψ² ≥ q²zₓ²/m. The calculation verifies √m < 0.592. All three patches have |zₓ| > 0.334. Thus p < 0.95 and ‖E‖ < 10⁻⁶. The eigenvalues of B are in [1−g−p,1+g]. Hence ‖Dβ‖ < 1.2.
- Divide each input pixel into 12 × 12 squares. Evaluate the real lens map at each centre for all core radii. For equal numerical half-width w, enlarge the angular bound by 1.2 × 0.06 × 1.415/24 + w(1.05+|z|). This covers motion over the square and the changes in b and γ₁. Round each outer radius up to the next millionth of an arcsecond.
- The third patch has |zₓ| > 0.394, g < 0.182 and p < 0.783. Thus the least eigenvalue of B exceeds ‖E‖. Integrating the positive quadratic form along each segment proves that two different points of this convex patch cannot have the same source position. There can still be images elsewhere.
- The determinant of B is at least 1−g²−p(1+g). In its eigenbasis the correction costs at most 2‖E‖+‖E‖² because B is positive with trace at most two. Hence det Dβ ≥ 0.040 throughout the third patch. Multiply its sum bound by 0.06² arcsec² and by 0.040. The change of variables counts each point in the mapped patch once. Nonnegative brightness allows extension to the enclosing disk.

The larger half-width 0.010 in both parameters gives enclosing radii of 0.146985, 0.159086 and 0.350803 arcsec about the origin. The determinant bound drops to 0.012. The integral about (−0.02,−0.14) is then at least 0.000001649510 native units × arcsec² within radius 0.240078 arcsec. These are necessary conditions wherever a fit exists. The patch search used the same image. This result does not measure confidence, a mass, a unique source position or a source size.

### How the position of the negative entries changes the answer

**Two responses can have identical positive entries and identical total negative weight, yet give opposite answers about a dark centre.** In both cases one bounded source model fits the open data. This result concerns which other galaxies a model permits.

Use K for the 71 × 71 array after exact normalization. Its positive entries sum to 1+η. Its negative entries have combined magnitude η ≈ 0.00010145254835. No individual negative magnitude reaches 0.0000032. These values describe the array in the file. The [discovery analysis](https://academic.oup.com/mnras/article/543/1/203/8220897) does not establish the required accuracy for each of these small entries.

#### Two signed responses with the same total negative weight

Make a control response G. Keep each positive entry of K. Of the 349 negative entries, keep the 55 at a radius of at most 31 pixels. Set the remaining negative entries to zero. The retained entries account for about 51.83% of η. Multiply their magnitudes by the same factor to restore η. The new sum is one. The sum of absolute changes from K is **0.00009773461207** to the precision shown. Define G(t) = (1−t)G + tK, with 0 ≤ t ≤ 1. Every member has the same positive part, the same negative mass and the same sum of absolute values.

| Fixed quantity or question | G at t = 0 | G(t) for any t > 0 |
|---|---|---|
| Can the same 24 × 24 example fit? | Yes | Yes |
| Can nonnegative input pixels give every real 101 × 101 target with zero foreground and sky? | No | Yes |
| Can the measured data fit a source that is dark to radius 1.20 arcsec near the published lens scale, with no brightness cap? | No | Yes |

Use the nominal error limits and sky ≥ −0.015 for the measurement question. Use the near rectangle of half-widths 0.002 and the other settings of the location test. The [exact control calculation](pre-hackathon-research/sixth-round/records/relocate.json) verifies the following statements.

1. At t = 0, sum the predicted outputs on the complete 101 × 101 square. Every input column has a nonnegative sum. The program checks all 29,241 sums by integer rectangular sums. A target with negative total is impossible in the source-only convolution. This comparison alone says nothing about the measured target.
2. For the actual measurements at t = 0, two direct-pixel inequalities prove that source light is necessary. They use 724 and 699 detector weights. At every input outside the chosen patch the projected weight is nonpositive. Every foreground column has a strictly negative upper bound. The first test requires a source supremum of at least **0.109426213262** in the disk of radius 0.146266 arcsec. For uniform pixel means the second requires an integral of at least **0.000005821555** in the disk of radius 0.225746 arcsec about (−0.02,−0.14). Both tests permit unlimited outer and inner brightness. They use the original statistical and systematic limits on direct pixels. They omit the eight differences.
3. To obtain each inequality, start from the corresponding folded weights in the location test. If an unwanted input has positive projected weight, increase the magnitude of a negative control weight where the positive response to that input is largest. A control is a detector pixel other than the single positive weight. Allow a control with initial weight zero. Each step requests 101% of the needed change, rounded up in units of 10⁻²², with a minimum step of 10⁻¹⁶. Use the largest request on each control. Recompute the entire projection with integers at the end. The first test reduces the number of positive entries outside its patch from 59 to 10, 2, 1, 2 and then 0. The second gives 79, 10, 3, 2 and then 0. Only the final signs and margins enter the proof.
4. At every t > 0 the [oblique construction](#a-larger-dark-disk) still works. Its two negative boundary coefficients are proportional to t. Neither is within radius 31. All other retained negative entries of G have |5i+7j| ≤ 264. Their terms therefore have nonnegative powers in the scaling argument even without a factor of t. For the bound on the sum of magnitudes count the positive part once and allow both negative parts. The sum is at most 1+3η < 2. The same smooth source construction applies.
5. For the 24-node example the height before convolution is at most 23.8812160402. If a normalized response changes by an absolute sum δ, the positive and negative changes each sum in magnitude to δ/2. The effect on a difference of pixels is at most 23.8812160402δ. After paying for the full distance between G and K, at least **0.004046559757** of statistical slack remains. The coefficients, sky and systematic shifts stay fixed. This covers all 16 real sampling variants over the near rectangle.

The same positive and negative totals therefore cannot diagnose the problem. Even G and G(t) arbitrarily close to it give different answers. G is a mathematical control. The calculation does not select a better camera calibration.

#### Compare the original response with a nonnegative one

Set all negative entries to zero and divide the positive entries by 1+η. Call this control P. Define **K(λ) = (1−λ)P + λK** for 0 ≤ λ ≤ 1. This is a second family. Here the total negative weight changes with λ. A positive λ keeps every sign of the original response.

The [endpoint checks](pre-hackathon-research/sixth-round/records/mixtures.json) verify that all projected weights outside each of the three patches are nonpositive for P. The foreground projections remain negative. With no brightness cap, the 5 × 3 test gives a source supremum of at least **0.124271409876** in the disk of radius 0.146266 arcsec. With area means the 11 × 4 test gives an integral of at least **0.000006180688** in the disk of radius 0.225746 arcsec about (−0.02,−0.14).

Each original projection has just one positive detector weight. Where it meets a negative tap, clipping leaves no positive term. Elsewhere clipping can only reduce the unnormalized projected sum, since all other detector weights are nonpositive. Dividing by the larger positive sum cannot increase a positive part. Thus the signed bounds for the patch apply throughout the interpolation. Outer positive weights are zero for P. By convexity the outer contribution is at most λ times its signed bound.

For a dark 5 × 3 patch and λ > 0, the outer peak must therefore reach **7,307,668/λ** and the outer sum must reach **132,488,210/λ**. Every signed lower threshold in the earlier table applies after division by λ. Conversely, the oblique construction permits a dark larger disk if outer light is unlimited.

The 24-node scene fits every K(λ). Its source peak is at most 1.671873592. Adding the sum of its foreground coefficients gives the height bound above. The distance from K to P is exactly 2η. The maximum loss is 0.002422810225 per direct pixel and 0.004845620450 per difference. At least 0.001534960693 of statistical slack remains. This is an existence test with a bounded source. The statements about necessary light at the clipped endpoint allow arbitrary nonnegative sources.

#### A larger dark disk

Here is a constructive proof for K(λ) when λ > 0. It also supplies step 4 for G(t). Use coordinates (i,j), n = 2i+3j and m = 5i+7j. The [outermost nonzero layers](pre-hackathon-research/sixth-round/records/oblique.json) have only two entries each.

| n | Negative offset e₋ | Positive offset e₊ |
|---:|---|---|
| −134 | (−22,−30) | (−19,−32) |
| 134 | (22,30) | (19,32) |

An input at u contributes to the output o = u+e. Process outputs with n ≥ 0 in increasing order of n. Use the layer at −134. Inputs at n+134 cannot affect earlier layers. For n < 0 go in decreasing order and use the layer at +134. The input sets are disjoint and each sweep leaves the opposite side unchanged.

Take s = +1 on the first sweep and −1 on the second. Order each output layer by increasing g = sm. Consecutive outputs differ by e₊−e₋ = s(3,−2), the primitive lattice step. For output oⱼ use inputs uⱼ = oⱼ−e₋ and uⱼ₋₁ = oⱼ−e₊. These indices all fit inside [−85,85]². After subtracting earlier contributions, solve

**b(λ) U[uⱼ₋₁] − λa U[uⱼ] = rⱼ.**

The coefficients a and b(λ) exceed 10⁻¹². At λ = 1 the two pivot magnitudes on each side are between 3 × 10⁻¹² and 2.23 × 10⁻¹¹. Either ratio of the two is below eight. The recurrence has a strictly positive null vector with successive ratio b(λ)/(λa). Adding enough of it to any solution gives nonnegative inputs.

For a size bound let c be the smallest g among the outputs in this sweep. Multiply outputs by λ raised to g−c and inputs by λ raised to g−319−c. Each earlier positive entry gets a factor with exponent g(e)+319. Each earlier negative entry gets exponent g(e)+320 after extracting λ. The two exponents are nonnegative. Both pivots now have exponent zero. For a positive residual divide by b and continue to the left with ratio a/b. For a negative residual divide its magnitude by a and continue to the right with ratio b/a. Sum the nonnegative solutions for the individual residuals. If all earlier scaled inputs were at most B times the output norm, a layer of length k needs at most k × 10¹² × 8^(k−1) × (1+2B) times that norm. Starting at B = 1 the integer check bounds B by 10⁹⁰⁰⁰. The largest input exponent is 617. This gives a finite upper bound of 10⁹⁰⁰⁰ λ⁻⁶¹⁷ times the maximum absolute output.

Every input used has |2i+3j| ≥ 134. The entire pixel has lens-centred radius greater than 0.06(134/3.606 − 1.415/2) − 0.089 > 2.098 arcsec. The uniqueness and smooth interpolation arguments above now give a dark source disk of radius **1.109 arcsec** over the broad lens family, or **1.20 arcsec** over the near rectangle. The earlier row construction gives 1.032 arcsec. These are sufficient radii. None is a maximum.

A negative entry alone does not give this property. For example, the one-dimensional response [1, −0.1, 1] has no positive root on any face. For this telescope array the two exposed pairs have opposite signs. Each pair alone gives a face polynomial with a positive root. The general criterion then agrees with the explicit construction.

### How fast the required brightness grows

This question uses only the interpolation K(λ) from the **clipped** response P to the original K. The answer is for the exact sign pattern of these stored samples. Changing which tiny samples are nonzero can change the argument. Do not apply the exponents to G(t) or to a new telescope response.

For output set I, write A(λ) for convolution by K(λ) restricted to I. Let ‖x‖∞ be the largest absolute entry. Set foreground and sky to zero. Define

**M(I,λ) = sup over ‖y‖∞ ≤ 1 of inf { ‖U‖∞ such that U ≥ 0 and A(λ)U = y }.**

The target y can include negative values. The input is a 171 × 171 array of pixel means. For each row below, there are finite positive constants c and C such that **c λ⁻ʰ ≤ M(I,λ) ≤ C λ⁻ʰ** for all 0 < λ ≤ 1. This defines the growth exponent h.

| Output set | Pixel count | h | Signed coordinate vectors in upper proof | Height H in the recorded proof |
|---|---:|---:|---:|---:|
| Whole square | 10,201 | 101 | 20,402 | 175 |
| Disk of radius 50 pixels | 7,845 | 85 | 15,690 | 152 |
| Actual measurement mask | 6,680 | 85 | Use the complete disk | 152 |

The same exponents hold if the inputs at radii less than 36 pixels are zero. The [integer calculation](pre-hackathon-research/sixth-round/records/order.json) checks the signs and the finite dependencies. It uses shifts of binary arrays for the first calculation. It checks the resulting equations again by array slices. The height refers to this order of calculation. Other orders may be shorter. The [reverse check](pre-hackathon-research/sixth-round/records/leading.json) scans each of the 29,241 inputs. It recovers every retained term, including 95,686 for the square and 203,045 for the disk.

<details>
<summary>Proof of the lower and upper exponents</summary>

**Depth.** Start with every output active. In one step remove all outputs that have a negative contact from an input with no positive contact to any active output. Repeat until no output remains. Let dᵢ be the removal step of output i. Let bⱼ be the largest dᵢ at a positive contact from input j, or zero if none exists. Check both equations directly.

- bⱼ = max({0} ∪ {dᵢ at positive contacts from j}).
- dᵢ = 1 + min{bⱼ at negative contacts into i}.

**Lower bound.** Require −1 at one output of greatest depth h and zero elsewhere. All positive coefficients exceed μ = 10⁻¹⁵. At least one input supplying a negative term must reach 1/(λη). It has bⱼ ≥ h−1. At a positive contact of depth bⱼ, at least μUⱼ of positive response must be cancelled. A negative contact therefore needs an input at least μUⱼ/(λη), of depth at least bⱼ−1. Repeat h−1 times. This gives c = μ^(h−1) η^(−h). In particular 10 raised to 15−12h suffices since η < 0.001.

**Rescaling.** For an upper bound keep only inputs of radius ≥ 36, with the original depths. Multiply each input by λ raised to h−bⱼ and each output by λ raised to h−dᵢ. The positive terms have extra exponent bⱼ−dᵢ. The negative terms have extra exponent bⱼ+1−dᵢ. Both exponents are nonnegative. Let B keep just the terms with exponent zero. Call the remaining matrix E. The absolute column sums of B are below two. The absolute row sums of E are at most 2λ. Each retained nonzero coefficient of B has magnitude above μ.

**Signed coordinates.** Generate a vector with one entry +1 or −1 and zeros elsewhere. Use a column of B with an entry of the desired sign. Cancel every other entry by adding nonnegative multiples of opposite signed coordinates already obtained. Divide by the pivot magnitude. Start with columns that have just one entry. The checker verifies the order, support, signs and all cancellations in a second pass. This produces every signed coordinate for the square and the disk. For the measured subset extend any requested target by zeros to the disk. The lower calculation uses the measured set itself.

**Size and correction.** A generator of height k costs at most 10 raised to 16k in maximum input norm. The pivot division costs at most 10¹⁵. The sum of unwanted magnitudes is below two. Induction uses the bound 10¹⁵[1+2 × 10^(16(k−1))] ≤ 10^(16k). Adding the signed generators for each target coordinate gives a nonnegative input S(z) with BS(z) = z and ‖S(z)‖∞ ≤ L‖z‖∞, where L = 10^(16H+5). No linear dependence of S on z is required.

If λ ≤ 1/(4L), put z₀ = z and zₖ₊₁ = −ES(zₖ). The norm drops by a factor of at least two each time. The sum of the nonnegative inputs converges. The residuals cancel, so the sum solves the rescaled system. Undoing the scale costs at most λ⁻ʰ. For larger λ use the oblique construction. Since λ⁻⁶¹⁷ ≤ (4L)^(617−h) λ⁻ʰ there, the constant C = 10⁹⁰⁰⁰(4L)^(617−h) covers both ranges. This constant is too large to estimate the brightness for an actual exposure.

All occupied input pixels lie beyond lens-centred radius 0.06(36−1.415/2)−0.089 > 2 arcsec. The earlier smooth interpolation supplies a dark disk of radius 1.032 arcsec. The growth estimate concerns the input means. It does not measure the peak of the interpolating function.

</details>

#### A lower bound for this observation

The worst-case example above uses a negative target. For the **actual measured values**, a [different test](pre-hackathon-research/sixth-round/records/measurement.json) allows the nominal errors, the 13 foreground functions and sky ≥ −0.015. Assume the 5 × 3 input patch is dark. For 0 < λ ≤ 10⁻¹⁵, the outer peak of the source must be at least

**5 × (3 × 10⁻¹¹)⁴⁹ × λ⁻⁵⁰.**

At λ = 10⁻¹⁵ the bound exceeds 10²³⁵ native units. This illustrates the mathematical cost of the cancellation. For λ near one use the earlier 7,307,668/λ bound. The exact growth rate for this observation remains open. The upper construction needs at most a constant times λ⁻⁸⁵.

Write K(λ) = (1+λη)P − λT, with T the absolute negative part of K. Let V = U + F include foreground light. The [140 folded weights](pre-hackathon-research/sixth-round/records/measurement-weights.json) require wᵀK(λ)V ≥ 0.002486758311 after the error and sky charges. The clipped projection satisfies wᵀPV ≤ 0 for this dark patch. The [location calculation](pre-hackathon-research/sixth-round/records/localization.json) places that patch inside the 0.146266 arcsec source disk for the near rectangle. The sum of the absolute negative detector weights is less than 1.471. Therefore some input at a negative contact of a negative detector weight must have Vⱼ > 10/λ. All those detector weights have depth at least 50. This input has bⱼ ≥ 49.

Every predicted detector value before sky is at most 6 at the measured positions. At a positive contact of depth bⱼ the smallest positive coefficient of P times Vⱼ exceeds 12. Cancellation therefore needs another input at least (3 × 10⁻¹¹/λ)Vⱼ with depth at least bⱼ−1. Iterate 49 times. A maximizing input must have depth zero, since another step would increase it. The check puts all such inputs outside radius 50.

At the central input each foreground mean exceeds 0.001 under either foreground rule. The central subcell alone suffices. Its coordinate magnitudes are at most 0.02060 and 0.01360 arcsec. Its exponent magnitude is below 3.5. It has weight 1/25. The central kernel coefficient exceeds 0.1. Hence the sum of the foreground amplitudes is at most 10,000(6+λη max V), and each normalized foreground profile is at most one. Even a numerical upper limit of 1+2⁻³³ per profile leaves their combined value below half the maximum of V. Subtracting this contribution gives the stated source bound.

### Can a single bad pixel remove the evidence?

**One bad pixel is insufficient.** The [stronger two-zone test](#how-many-unreliable-pixels-can-change-the-answer) below also survives any two. The current test gives tighter location bounds for a single deletion. Here a bad pixel can take any value. The location need not be known. Use only the direct measurements. The two [disjoint tests](pre-hackathon-research/sixth-round/records/disjoint.json) use 466 and 638 detector pixels. No pixel occurs in both tests. Thus at least one complete test remains after any one deletion. Use either of these error rules for this comparison.

- The original direct-pixel rule adds the statistical radius to the original systematic limit. Freeze these limits before a deletion. Changing an input used to compute neighbouring limits would be another experiment.
- The two-zone rule allows a total absolute error of **0.400** at a measured radius of at most four detector pixels. It allows **0.185** elsewhere. The zones contain 49 and 6,631 measured pixels. This control has no gradient, difference measurement or blank-sky estimate.

Keep the near rectangle with half-widths 0.002, both foreground rules and the sky floor −0.015. Require a source peak before convolution of at most 100,000 on the outer set for the signed interpolation. The surviving inequality gives a lower bound on the source supremum within radius 0.336471 arcsec. Use the smaller of the two bounds. The two source patches can overlap.

| Error rule | Any K(λ), outer limit 100,000 | P alone, no outer limit |
|---|---:|---:|
| Original direct limits, held fixed | 0.007420015277 | 0.008339958324 |
| Two zones | 0.019931933045 | 0.020851876092 |

**Spatial variation of the response.** The [direct calculation](pre-hackathon-research/sixth-round/records/direct.json) also allows a separate kernel at each measured pixel. Require that its sum be one and its distance from K be at most 0.00025 in the sum of absolute differences. Keep the same stencil. Assume that the combined source and foreground input before convolution lies in [0,32] throughout. This is a different brightness assumption from the outer cap. For any vector w the extra charge is at most 32 × 0.00025 × Σ|wᵢ|/2. Use 32 also on the outer set. Under the two-zone limits after one arbitrary deletion the surviving test requires a supremum of at least **0.009166724346**. If the 11 × 4 test survives and the inputs use area means, the integral about (−0.02,−0.14) is at least 0.000006792710 within radius 0.225746 arcsec. At half-width 0.010 the integral bound becomes 0.000002037813 within radius 0.240078 arcsec, conditional on a fit.

**Existence.** Use the same 24 × 24 scene with sky −0.015 and no separate systematic shifts in this comparison. The earlier statistical radii plus the absolute values of the old shifts bound the direct residuals by 0.360987976 and 0.179487170 in the two zones. The pre-convolution height bound is 23.8812160402. The extra cost per pixel is at most 23.8812160402 × 0.00025/2. The scene therefore fits all 6,680 direct measurements even with these kernel changes. This verifies that the set under test is nonempty.

#### What a probability statement would require

The following is a **conditional calculation**. There is no empirical probability of coverage for this exposure. Suppose that, on a fixed 209 × 209 field, the absolute bias is at most 0.155 inside radius four and 0.065 elsewhere. Suppose each remaining error has two-sided tail probability at most 2 exp(−z²/2) at threshold zσ. Let the upper bounds on σ be 0.043 for radius squared ≤ 10, 0.0214 for 10 < radius squared ≤ 16, and 0.0211 outside. Use detector pixels for these distances. These bounds cover the nominal statistical radii divided by 4.35 on the 6,680 measured pixels. That comparison cannot validate the tail or bias assumptions.

At z = 5.68 each bias bound plus zσ is within the two-zone allowance. By the [union bound for sub-Gaussian errors](https://www.math.univ-toulouse.fr/~epauwels/M2RI/poly.pdf#page=14), the probability of any exceedance on this field would be at most 2 × 209² × exp(−5.68²/2) < 0.008623. This sum does not require independent pixels. The checker uses the first 80 positive terms of the series for exp(5.68²/2) in the denominator. On the resulting simultaneous event, selecting a subset or a linear inequality on that field cannot itself create a violation. This does not cover selection among galaxies, bands or error laws. It does not verify the lens geometry, foreground family or kernel.

A separate sensitivity test keeps the original observed gradient allowance and uses 5.68σ with the same three upper scales. Use only direct pixels and the outer limit 100,000. The original 5 × 3 weights still require a peak of at least 0.008548681737 for any K(λ). The other two original projections are inconclusive with these larger statistical costs. Do not infer an integral from this last test.

### How many unreliable pixels can change the answer?

**Three specific missing pixels permit a fit with zero source light. Any two still require light.** This is the exact minimum number of missing measurements for a dark patch under the two-zone test below. The result concerns a particular set of 6,680 positions on one image. It does not identify any faulty pixel.

Use the two-zone direct limits of 0.400 and 0.185. Freeze the positions and limits before the test. Discard all eight differences. A bad pixel has no constraint. This includes the possibility that someone replaced its value with an arbitrary number. Retain the other direct measurements. Keep the 13 nonnegative foreground amplitudes, either foreground rule and a constant sky ≥ −0.015.

Choose **one** K(λ) for the field. Limit the outer source peak to 100,000 as before. For P alone remove this limit. Use all 171 × 171 input positions. Allow any nonnegative source pixel means. The [three tests](pre-hackathon-research/ninth-round/records/corruption.json) use disjoint sets of detector pixels. The positive detector positions are adjacent. Each belongs to just one test. All three tests use the same observation that supplied the weights. The three positive positions occupy one corner of a 2 × 2 block. A single image defect that covers that block could disable all three tests. Counting corrupted pixels cannot tell us how many distinct defects occurred.

| Positive detector weight | Number of pixels in the test | Input rows | Input columns | Remaining signal after the outer cost, rounded down |
|---|---:|---|---|---:|
| (1,−6) | 860 | −8 through 8 | −12 through 0 | 0.001811467765 |
| (0,−7) | 452 | −3 through 3 | −8 through −4 | 0.035808896916 |
| (0,−6) | 293 | −2 through 2 | −7 through −5 | 0.023128124597 |

Each smaller input patch lies in the first one. At most two errors leave at least one test intact. The surviving test gives the following simultaneous lower bounds on the first 17 × 13 patch.

| Response and outer assumption | Largest source mean | Sum of source means |
|---|---:|---:|
| Any K(λ), outer peak ≤ 100,000 | 0.002123009260 | 0.013099398702 |
| Clipped P, no limit | 0.003950552961 | 0.024375712797 |

For a source on the near lens rectangle, all the rays through this patch lie within **0.599381 arcsec** of the source origin. Thus the first numerical column also bounds the supremum of the intrinsic brightness in this disk. For uniform pixel means, multiply the second column by 0.06² to obtain a lower bound on the integral on the **image** plane. No lower bound on a source-plane integral follows here.

**A fit after three deletions.** Remove (0,−6), (0,−7) and (1,−6). All source amplitudes can now be zero. Choose any fixed sky c between −0.015 and +0.015. The [foreground-only example](pre-hackathon-research/ninth-round/records/bounded.json) interpolates the two vectors below. Divide each integer by 10⁸. The entries run from foreground component 0 through 12.

```text
−0.015    0 0 2129262700 119589349 0 50837174 73015939 0 0 0 297146 0 19069997
+0.015    0 0 2129932850 119234628 0 50868163 72997254 0 0 0 944517 0 15428223
```

Use weight (c+0.015)/0.030 for the second vector and the remaining weight for the first. With a fixed response each prediction is affine in these coefficients and the sky. At a fixed sky the prediction is affine in the response. Thus both endpoint skies and both response endpoints suffice. Test both foreground rules. The eight checks on 6,677 pixels give a maximum error fraction of 0.995728109461 and a minimum slack of 0.000790299749. This example also works when the sky can vary subject only to its floor. A zero source makes the lens parameters irrelevant to the example.

<details>
<summary>Proof and sensitivity to the input limits</summary>

For one test put W = Σwᵢ ≤ 0. Define A = ΣwᵢVᵢ − Σ|wᵢ|Bᵢ + 0.015W, with observed values Vᵢ and direct limits Bᵢ. Back-project the [integer weights](pre-hackathon-research/ninth-round/records/witnesses.json) through each kernel endpoint. For each input j put Lⱼ = Σwᵢ K[i−j]. The sum of L equals W. Every allowed foreground column gives a nonpositive contribution. Between the patch and the outer set every L is nonpositive. For P this holds everywhere outside the patch.

Let D and T be the sum and maximum of the positive L values on the patch. Let O be their sum in the outer set. Take the larger bound at the two kernel endpoints for each quantity. Convexity then gives

**A ≤ min(D × patch peak, T × patch sum) + O × outer peak.**

Use O = 0 for P alone. Exact integer projections and outward bounds on the foreground means prove the signs. The [numerical proof](pre-hackathon-research/ninth-round/records/notes/PROOF.md) gives the quadrature error, integer sizes and ray bounds. In particular, the geometry uses a bound for each input column. This larger patch approaches the lens more closely than the earlier 11 × 4 patch.

**Changes to the error limits.** Keep the kernel fixed. Each direct limit can change independently. Use either a multiplier or an addition in the following intervals. The right endpoints are excluded. These intervals are sufficient. Their endpoints are not measured levels of uncertainty or proven failure points.

| Outer limit | Multiplier | Addition |
|---|---|---|
| 100,000, or P alone with no limit | [0.995728109461, 1.004703530295) | [−0.000790299749, 0.000874055454) |
| 32 on the outer source only | [0.995728109461, 1.008750272210) | [−0.000790299749, 0.001626060145) |

**Simultaneous changes to response and limits.** Here require **total** light before convolution, including the foreground, to lie in [0,32] everywhere. The sky is separate. At each detector position use a normalized kernel on the same stencil, at absolute distance Σ|ΔK| ≤ 0.00009 from one common K(λ). Allow a separate change of each direct limit. Use one of these two tests for the whole field.

- Add a value in [−0.0000413,+0.0001860].
- Multiply by a factor in [0.999777,1.001001].

The [joint calculation](pre-hackathon-research/ninth-round/records/joint-limits.json) verifies both directions of the count. A zero-sum change of kernel costs at most half its absolute distance times the input range. Each inequality therefore spends at most 16 × 0.00009 × Σ|wᵢ| before paying for the change in the limits. The foreground-only fit has height ≤ 16.644170422989. It spends at most 16.644170422989 × 0.00009/2 per row. The smallest remaining absolute slack for the additive test is just over 0.000000012. The two sets of limit changes cannot both be charged at their full values.

**All three changes together at smaller values.** Keep the total height in [0,32]. At each row allow a normalized response within 0.00008 of a common K(λ) in the same absolute distance. Multiply each original error limit by any factor in [0.9998,1.0002]. Then add any value from −0.00005 to +0.00005. These changes can occur together. The calculation subtracts (16 × 0.00008 + 0.00005)Σ|wᵢ| and 0.0002 Σ|wᵢ|Bᵢ from each reserve at outer limit 32. The smallest remaining reserve exceeds 0.00053655. For the zero-source example the remaining fraction of each original limit exceeds 0.00020288.

**Existence before deletions.** The [scaled positive example](#a-check-before-any-deletions) works at every sky in [−0.015,+0.015] for all the two-zone changes above. Its direct slack is at least 0.004185239787. Even charging 0.99 × 23.882 × 0.00009/2 for response and 0.004272 × 0.400 for the largest possible reduction of a limit costs less than 0.002774. The proof of uniqueness below uses the specified limits and a common response. The sensitivity tests above establish the count under their own assumptions.

</details>

### Which pixels must be removed?

**There is only one successful set of three.** This statement has a precise meaning. Force the background source to be dark. Keep the foreground galaxy. Allow a limited number of measurements to impose no constraint. Find the smallest such set for which the remaining measurements admit a fit. There are about 50 billion triples among 6,680 pixels. The proof rules out all but one without fitting each triple.

Start with the direct measurements. [Restore the differences](#restore-the-eight-differences) after the direct test. The nominal limit at pixel i is Bᵢ = Rᵢ + Sᵢ. Use the adopted statistical radius Rᵢ and the original neighbour rule for Sᵢ in [§3](#error-model). Let Zᵢ be the two-zone limit, 0.400 at radius ≤ 4 and 0.185 elsewhere. Freeze all indices, neighbours and limits before any deletion. The following results use a common K(λ), either foreground rule and the 13 nonnegative foreground amplitudes. The proof of necessity allows unlimited foreground amplitudes and any constant sky ≥ −0.015. The fits use less than 32 in total amplitude. They work at each fixed sky in [−0.015,+0.015], or if the fit may choose the sky above the floor.

| Direct limit at each pixel | Minimum deletions for zero source everywhere | Unique set in row, column order | Retained pixels | Upper bound on largest residual fraction |
|---|---:|---|---:|---:|
| Nominal Bᵢ | 3 | (0,−6), (0,−7), (1,−6) | 6,677 | 0.998606428698 |
| Two zones Zᵢ | 3 | Same triple | 6,677 | 0.995728109461 |
| Larger of Bᵢ and Zᵢ | 3 | Same triple | 6,677 | 0.998606428698 |
| Smaller of Bᵢ and Zᵢ | 5 | Same triple plus (−1,−6) and (1,−7) | 6,675 | 0.992079907837 |

The two rules allow different foreground fits. One fit must meet both rules to pass the last row. This explains how the count can increase even when each rule alone has the same unique triple. The last row concerns zero source **everywhere**. A smaller dark region needs a separate test.

#### How to prove uniqueness

For each of the three targets use four [weighted tests](pre-hackathon-research/sixteenth-round/records/core/quad.json). Each test gives weight +1 to that target and negative weights to control pixels. For a given target the four control sets are disjoint. None contains another target. Every weighted signal A, as defined above, remains at least 0.005228887136 with the larger limit at each row. Every foreground column contributes at most zero. If a target survives, deleting three control pixels still leaves a contradiction. This forces the entire triple. The [nominal example](pre-hackathon-research/sixteenth-round/records/core/nominal.json) and the preceding two-zone example prove sufficiency.

For the smaller limits, allow up to five deletions. First use six tests with disjoint controls to force (0,−6). Five tests that omit that target force (0,−7). Four that omit both force (1,−6). The [25 remaining tests](pre-hackathon-research/sixteenth-round/records/minimum/minimum.json) use 24 other pixels. No one pixel is in all tests. Both extra deletions must therefore come from those 24 pixels. Only one of the 276 pairs hits all 25 supports. The [five-deletion fit](pre-hackathon-research/sixteenth-round/records/minimum/minimum-checked.json) proves that this necessary pair suffices. Each fit uses linear interpolation of foreground coefficients between the two sky endpoints. The residual is affine in each of sky and response with the other fixed. Check the four corners for each foreground rule.

#### A smaller dark region

Now allow arbitrary nonnegative source means outside the tested region. Use the same outer restriction as in the [two-zone test](#how-many-unreliable-pixels-can-change-the-answer). Require a source peak ≤ 100,000 only beyond radius 50 for the common kernel mixture. For the clipped kernel P alone, remove this restriction. Do not limit the inner source. The following bounds hold after any two deletions **and after every triple except the designated triple**.

| Limit used in the proof | Input sites in the union | Source disk radius | Lower bounds on peak and sum for K(λ) | Lower bounds for P alone |
|---|---:|---:|---|---|
| [Nominal](pre-hackathon-research/sixteenth-round/records/patches/compact.checked.json) | 106 | 0.282457 arcsec | 0.000481559800 and 0.002817236515 | 0.000797133567 and 0.004663416054 |
| [Larger at each pixel](pre-hackathon-research/sixteenth-round/records/patches/larger.checked.json) | 202 | 0.574094 arcsec | 0.002936481747 and 0.018120054779 | 0.003514359908 and 0.021685946441 |

For each possible first surviving target, encode the tests invalidated by a control pixel as a set. Combine up to three, two or one such sets, according to how many earlier targets were removed. No allowed union invalidates all tests. Apply the preceding bound on A to one surviving test. The [patch proof](pre-hackathon-research/sixteenth-round/records/patches/PROOF.md) encloses every ray from the union of its possible positive input sites. This uses the near lens range and includes core radii from zero to 0.0001 arcsec. The peak bounds the required supremum of source brightness within that disk. The sums are over input pixels and have no area factor. The two rows use different patches and weights.

The designated triple permits zero light everywhere under either original rule or the larger rule. Consequently that triple is also the unique smallest deletion set for darkness within the corresponding disk. For an arbitrary choice of one rule per pixel, the lower bound from the larger rule still holds. A new upper example may be necessary. With at most two deletions the [original 17 × 13 patch](pre-hackathon-research/sixteenth-round/records/core/PROOF.md) gives a larger nominal peak bound of 0.011317907672 and sum bound of 0.069833791037. For P alone these become 0.013146384994 and 0.081115861005.

#### A check before any deletions

Multiply every source and foreground amplitude in the 24 × 24 near example by **0.99**. Use the same amplitudes at every sky in [−0.015,+0.015]. The [positive fit](pre-hackathon-research/sixteenth-round/records/core/positive.json) works even with the smaller limit in every direct row. The largest residual fractions are at most 0.943737622040 for Bᵢ and 0.988395347602 for Zᵢ. The absolute reserves are at least 0.009877760986 and 0.004185239787, respectively. The check covers every common K(λ), all 16 sampling and foreground combinations, b = 0.403560 ± 0.002 arcsec, γ₁ = −0.177800 ± 0.002 and core radius from zero to 0.0001 arcsec.

The image supplied both the tests and their numerical settings. These counts measure sensitivity to missing measurements under the chosen error rules. A single local defect could affect the entire triple. The calculation gives no probability of a defect or of a real detection.

#### Restore the eight differences

**The unique triple and the unique set of five still work.** Restore all eight nominal pixel differences. Remove a difference only if one of its two parent pixels is deleted. Use one systematic shift per retained pixel in every equation that contains it. For three deletions impose the nominal direct and difference tests. For five impose the two-zone direct limits as well. In both cases only the difference between (0,−6) and (0,−4) is lost.

| Scene | Direct tests | Difference tests | Factor on both nominal direct allowances | Sufficient factor on the difference allowances at that direct factor |
|---|---:|---:|---:|---:|
| 99% positive scene | 6,680 | 8 | 0.943737622040 | 0.371247627398 |
| Positive scene at any scale from 99% to 100% | 6,680 | 8 | 0.973895033697 | 0.311435491065 |
| Zero source after three deletions | 6,677 | 7 | 0.998606431653 | 0.001456315961 |
| Zero source after five deletions | 6,675 | 7 | 0.992079114879 | 0.001252094832 |

Each line uses one shift vector across the entire sky interval and all optical settings. The second line also uses one vector across all the listed amplitudes. The additional two-zone limits apply without scaling to the first and last lines. The [fit record](pre-hackathon-research/sixteenth-round/records/differences/all_rows.json) uses slightly smaller nominal allowances to protect against rounding. Its [integer shifts](pre-hackathon-research/sixteenth-round/records/differences/shifts.json.gz) pass the unscaled limits directly. The table bounds the unrounded solutions. Its factors concern fixed examples and conservative intervals. A different source may give smaller factors.

<details>
<summary>Why the same shift works in every equation</summary>

For each retained pixel let [aᵢ,bᵢ] enclose observation minus prediction. For a pair take the difference at a common sky before combining the sky endpoints. Use [aᵢₖ,bᵢₖ] for that interval. Let t scale both direct allowances, and let q scale the difference allowance. The shift hᵢ must lie between

    Lᵢ = max(−t Sᵢ, bᵢ − t Rᵢ)   and   Uᵢ = min(t Sᵢ, aᵢ + t Rᵢ).

For each pair draw an arrow from k to i with weight bᵢₖ − q Rᵢₖ. Draw the reverse arrow with weight −aᵢₖ − q Rᵢₖ. Each arrow requires the end shift to exceed or equal the start shift plus the edge weight. A cycle must have nonpositive total weight. A path from j to i cannot have weight above Uᵢ − Lⱼ. These conditions suffice. Set hᵢ to the largest Lⱼ plus path weight ending at i, including the path of length zero. Removing a cycle cannot reduce the weight. Only simple paths and cycles need checking.

The [full proof](pre-hackathon-research/sixteenth-round/records/differences/PROOF.md) checks this finite set and substitutes the resulting shifts in the original equations. In each line the required difference factor is smaller than the required direct factor. The differences therefore leave the smallest common factor unchanged for those intervals. Every joint fit must pass the direct tests. Thus the proofs of necessity and uniqueness remain valid, including the nominal source disk of radius 0.282457 arcsec.

</details>

#### How much optical error can the pixel counts tolerate?

Use one normalized response on the same 71 × 71 grid. Compare it with any common mixture of the signed and clipped responses. Both sums must equal one. Define total variation as half the sum of the absolute entry changes. New nonzero entries are allowed on that grid. Keep the measurement limits and foreground fields fixed.

- With the nominal limits, the unique minimum for zero source remains three through total variation 0.000008714588 with fixed shifts. It remains three through 0.000016493734 if the shifts can adjust.
- With both direct limits, the unique minimum remains five for total variation **strictly below 0.000007216378** with adjustable shifts. The exclusion sets this limit. The five-deletion example alone tolerates 0.000087842471.

One adjusted shift must still apply to all equations that use the pixel. The examples cover sky from −0.015 to +0.015. Necessity uses only the lower sky limit and allows any nonnegative foreground amplitudes. The [sensitivity proof](pre-hackathon-research/sixteenth-round/records/sensitivity/PROOF.md) also gives separate tests for relative errors, which preserve zero entries, and for foreground changes. These are sufficient mathematical limits. They do not estimate calibration errors.

### Measure something new at the event

These are research options. The owner can play every trial before choosing a game. Use the event phrase to fix one new experiment. Keep the result separate from the play score.

**Experiment 1. Which parts of the frame are necessary?** Use four shutters on the 28-node frame. Left and right own 28 nodes each, including their corners. The other two own 26 each. Label the latter by row 0 and row 27 to prevent an orientation error. Closing a shutter fixes its coefficients to zero. Freeze the dense mask, s = 1 and cap 32.

1. Before searching, write the event question, its connection to the phrase, the bit order and the stopping rule in the new project. State exactly which implications come from the earlier results.
2. Enumerate all 16 states. The right-closed states already inherit an exclusion. The stored dense example uses the left, right and row 27 edges. It needs no row 0 node. In the order [left, right, row 0, row 27], use 1 for open. Every state of the form `*0**` is excluded. States 1101 and 1111 fit. The six states to check are 0100, 0101, 0110, 0111, 1100 and 1110. Start with 0100. A fit there settles the minimum immediately. These facts alone bound the minimum between one and three open shutters. Do not take credit for these deductions as new event measurements.
3. Search the remaining states for a source or a separating inequality. For an exclusion a subset of rows can suffice. For a fit check all 596. Try the centre first. Then hold the solution fixed and bound the rectangle. Subdivide if needed. Separate “one solution everywhere” from “each subregion has its own solution”. Never extend a point result to a region by animation.
4. A verified fit transfers to a superset of open shutters. An exclusion transfers to a subset. Record the parent proof for every transfer. Report the smallest successful count only when every smaller count has failed by proof. For a complete answer at each lens setting, require both directions over the whole rectangle. Otherwise give a range and show the untested states.
5. Publish the table, including unresolved states, with one-click reconstruction. Count newly checked states, inherited states and unresolved states separately. Show a before-and-after comparison with the pre-event table.

**Experiment 2. How much systematic error is necessary?** Fix N = 28 and the dense mask. Minimize the maximum normalized pixel shift with the statistical allowances unchanged. The current exclusion covers s < 47264597/143362360. The same dense source with the adjusted free sky works at s = 154082664/190619915. Search between them. A whole-box exclusion raises the lower limit. A checked fixed fit lowers the upper limit for the entire box. A fit at the centre lowers the limit only there. Stop at a gap below 0.01 or the time budget. Export the final two proofs and the remaining bracket. Solver failure cannot move either endpoint.

**Experiment 3. Test a modelling assumption with a physical consequence.** Repeat one comparison with a different source-grid origin, a new integration rule or a second measured PSF. The midpoint tests through 128 × 128 in this document predate the event. Change one input at a time. Rebuild every affected column. Then test one more public unsealed system with independently fixed settings. Keep all failures. A result sensitive to the first change is useful evidence about model dependence.

### Additional pre-event results

- The [archived 24-node test](experiments/jwst_lensing/red_7_5.certificate.json) did not need the amplitude cap. Its remaining margin is 248757930 − 93099210 − s × 131874201 − 1. The witness stops excluding at s = 155658719/131874201, about 1.18036. Across the eight archived rectangles, 8, 5, 4, 2 and 0 original proofs survive at s = 1, 1.10, 1.15, 1.18 and 1.181. Losing a proof leaves an open question.
- Seven new closed rectangles in `continuous_green` have explicit fits on the original rows. One covers b from 0.403440 to 0.403680 and γ₁ from −0.178040 to −0.177560. Keep the mask visible.
- For nonnegative pre-blur background light the peak lower bound improves from 0.17138364 to at least **181901298/1001736396**, about 0.181586 native units. Allowing 117 foreground columns together gives at least **151245078/1000590120**, about 0.151156. Divide the remaining weighted signal by the sum of the positive parts of the weighted detector response. This gives no location or absolute luminosity.
- The [seven-lens colour experiment](experiments/jwst_lensing/REPORT.md#seven-lens-colour-survey) found positive images that each signed kernel can send to zero on the selected pixels. Adding arbitrarily many copies defeats an aperture upper bound in that unrestricted model. Finite support or an amplitude limit changes the question. Keep the negative result visible.

## 6. The blind test

**Do not open the held-out data during preparation.** Keep PRIMER F410M counterimage B sealed for COSJ100018+022138 and S07/COSJ100041+022807. Do not send the original images to a browser, cache, thumbnail generator, build server or AI model. A black overlay is not a blind.

The primary question is whether the brightness measured at B agrees with a prediction made from other images of the same source. The event can run a blind test on public archival measurements if the team has preserved its own blind. State that scope. The telescope did not take new observations for the game.

### Before access

1. Designate a data custodian or separate process. Define B, a guard region for registration and PSF leakage, permitted reference regions, bad-pixel actions and a single outcome rule in advance. Keep the entire target off the public build. Prepare masked derivatives in isolation. Log access and hashes. If a leak occurs, mark the result retrospective.
2. Select the geometry and candidate weights on unsealed discovery images. A published fit that used B in another band can support a **held-out filter test**. It cannot support a claim that the team predicted the location without using B. A fully blind position prediction needs a new extended-arc fit to A, C and D alone, with all B information excluded. The catalogue point test has already failed.
3. In the held-out band use only the permitted reference pixels until the prediction is fixed. Rebuild that band’s response, sampling, masks and uncertainty model. Changing filters changes the PSF and the source brightness. Do not transfer weights without proving the inequality for the actual band. Use the full allowed range of geometry or state which geometry the result assumes.
4. For an aperture u at B, find reference weights a with K_Bᵀu ≥ K_Aᵀa for every nonnegative source and foreground column. Include all free sky columns in the equality H_Bᵀu = H_Aᵀa. Then the observed contrast uᵀd_B − aᵀd_A is at least the negative error allowance. Reverse the inequality with a second set of weights for the upper side. Include covariance between regions, numerical error, registration, foreground, PSF and any bounded contamination across the guard. If only one direction holds, report a one-sided limit.
5. Check image units and weights on the permitted pixels. For MJy/sr multiply by 10¹⁵ times the verified pixel area in steradians to obtain nanojanskys per pixel. A 0.06 arcsec square is about 84.6 nJy per MJy/sr. Check the weight convention, blank-sky scatter, background slopes, PSF wings and resampling. A factor-of-two diagnostic alone cannot establish coverage.
6. Freeze the target list, indices, cuts, transformations, all weights, input identities, prediction in measurement units, error terms, code revision, calibration, outcome table, missing-data rule, number of tests and stopping rule. Register the exact bytes or their SHA-256 digest with an independent public timestamp **before** access to B. Retain the public receipt. A local hash identifies a file. It does not establish when the prediction was made.

### Decide whether the observation can answer the question

Proposed event rule, to fix before opening B. Require a positive reference prediction from permitted data. If using the previous tightness test, require the lower limit divided by that prediction to be at least 0.8 in identical units. Do not divide by a fitted B observation. Also require a nonempty predicted region and show by injection tests that it can distinguish the stated alternative. An arbitrarily wide interval is not a successful prediction.

For a statistical claim, decide on one family error rate in advance, for example 0.01. Include all targets and tails. For K two-sided tests a conservative per-tail allowance is 0.01/(2K). Use a validated noise model or independent calibration that repeats the whole selection procedure. An empirical rank from N exchangeable controls has minimum p-value 1/(N+1). For two targets and two tails, 200 controls cannot resolve 0.0025. At least 399 are needed even for rank resolution. More are needed for precise calibration. Nearby correlated sky samples do not automatically supply that many independent tests.

| Situation | Public result |
|---|---|
| Prediction or validation fails before release | **Still sealed.** Explain the failed requirement. Show a labelled simulation of the process if useful. |
| Exposure occurs before the commitment | **Retrospective only.** Preserve the incident record. |
| Valid observation falls outside the allowed region | **Contradiction under the stated model.** Investigate the instrument and model before attributing a cause. |
| Observation falls inside an informative allowed region | **Consistent.** This test alone does not establish the lens model. |
| Missing data, failed calibration or inconsistent checks after opening | **Inconclusive.** Record the failure and do not reset the blind. |

A designated operator performs one reveal, after authorization. Every visitor then plays a **replay** of that recorded event. A visitor may guess the outcome before replay. Keep the visitor’s guess separate from the preregistered scientific prediction. S07 needs its own complete registration and validation.

## 7. The other missions

Keep all six initial game trials available for the owner. After the owner chooses a game, complete its scientific check, export and phone controls before adding a second full research mission. Each result below has a different mathematical scope. A common interface must preserve those differences.

### The cosmic ruler

**Can a different expansion history rescue a long ruler?** The ruler r_d is the distance that sound travelled in the early plasma, expressed in present-day distance units. A megaparsec (Mpc) is a unit of distance. The score χ² measures disagreement with the measurements, with smaller values indicating a closer fit. Compare the best possible score with r_d ≥ 145 Mpc to the best possible score with r_d > 0. Allow the same nuisance parameters in both fits.

Start with [two measured distances](datasets/cosmology/mean.txt). Put two illuminated marks on a curved rail at redshifts 1.484 and 2.33. The measured transverse distances divided by the ruler are 30.51190063 and 38.988973961958784. Ask the player to put the distance maximum before the first mark. This would require the second distance to be no larger than the first. The two marginal variances are 0.583020277 and 0.282685779. The cross term is zero. The least cost of this order constraint is the squared observed difference divided by the sum of the variances. It exceeds **83.00828**. Let the player move the maximum beyond the first mark. The argument then loses its premise. This is a small, independent fallback game.

**Full pre-event result.** Use the [new curvature calculation](pre-hackathon-research/2026-12-11/curvature_ladder_evidence.json) and [independent numerical review](pre-hackathon-research/2026-12-11/independent-ladder-review.json). The comparison uses the released Dark Energy Spectroscopic Instrument (DESI) Data Release 2 point distances and the calibrated Pantheon+SH0ES supernova data. There are 1,657 selected supernova rows, including 77 calibrator rows. Use the released covariances, independent likelihood blocks and a common absolute magnitude. Assume distance duality, which relates luminosity and angular distances, and positive expansion at every redshift.

| Allowed geometry | Best free χ², approximate | Best χ² with long ruler, approximate | Enclosure of the extra cost |
|---|---:|---:|---|
| Flat | 1167.42261250 | 1182.13355561 | [14.710943096745, 14.710943113842] |
| Any constant spatial curvature before the first antipode | 1167.40992734 | 1182.13355561 | [14.723628263814, 14.723628275090] |

The second row lets the fit choose the curvature in each calculation. The free fit improves slightly. This explains why the difference increases. The table gives infima, the values the scores can approach arbitrarily closely. It assigns no probability and measures no present expansion rate.

**How to audit the calculation**

1. Sort the 1,405 distinct redshift nodes. The radial distance χ grows because its derivative c/H is positive. The transverse distance D_M increases in flat or open space. In closed space it is R sin(χ/R). Requiring χ < πR through redshift 2.33 permits at most one maximum. Split the samples into an increasing and a decreasing chain. Permit limits with ties. At the turn there is no need for an inequality between the last left and first right samples.
2. Combine the supernova predictions and transverse distances through t = M + δ + 25 + 5 log₁₀(D_M/Mpc). Here M is the calibrator absolute magnitude and δ is the difference between the flow and calibrator magnitudes. The early turns fall into four groups. Use an increasing supernova prefix and a descending distance pair for each group. Check the remaining nine split indices 1396 through 1404 directly.
3. For a lower bound, cancel free offsets with the supplied weights. On each chain in increasing order, check nonnegative cumulative weights and zero total. This bounds the weighted sum for every permitted node sequence. Complete the covariance square. Bound each remaining scalar minimum and its small-distance branch as specified in `verification_recipe`.
4. For an upper bound, check an ordered sequence and its cost. The closed example uses R = 10,000 Mpc. Use the two branches of the inverse sine to recover ordered radial distances. Perturb ties by arbitrarily small amounts. A positive derivative can match the radial measurements at the nodes. Between nodes a positive interior contribution can supply the required distance integral. The derivative at zero can be prescribed independently.
5. Take the minimum over all splits on each side. Subtract the upper free bound from the lower constrained bound for the lower difference. Reverse the endpoints for the upper difference. The independent calculation checked four input digests, the covariance bound, 45 lower witnesses, 13 upper examples, three thresholds and 24 bias tests. It used exact integer checks and 84-digit numerical arithmetic. This is a computational cross-check.

**Play the calibration control.** Allow a uniform offset |δ| ≤ A in both fits with no penalty. In the enlarged geometry class the first A at which the extra cost falls to 9 lies in (0.0360764, 0.0360765] magnitude. For 4 it lies in (0.0801524, 0.0801525]. For 1 it lies in (0.1243512, 0.1243513]. At A = 0.08 the cost is still above 4.01378. These are sensitivity thresholds. They do not measure calibration errors.

For a separate stress test let each of six transverse predictions have its own multiplicative factor between 1−p and 1+p. With A = 0, extra cost remains at least 10.03929, 5.86242 and 1.82432 for p = 1%, 2% and 3%. For p = 1% and A = 0.02 the floor is 7.15058. These are lower bounds. They do not constrain the actual survey bias.

**Limit of the point model.** Arbitrarily rapid changes between nodes may invalidate the use of single effective redshifts. Use survey windows or restrict the expansion rate of change, then recompute both scores. A stronger lower bound on one score does not establish a larger difference. See [DESI’s analysis](https://arxiv.org/abs/2503.14738), [Bansal and Huterer](https://arxiv.org/abs/2602.06293) and the [earlier flat calculation](experiments/attack_hubble_tension/REPORT.md).

Keep the [13-distance result](experiments/cosmology_breakthrough/REPORT.md#b1-exact-high-hubble-constant-exclusion) separate. It gives an absolute DESI χ² ≥ 39.7046271192 for H₀ ≥ 73 km/s/Mpc, r_d ≥ 145 Mpc and physical baryon plus cold dark matter density ω_cb ≥ 0.137. It also assumes flat general relativity, separately conserved components and ρ + p ≥ 0 for the additional components.

### How the measurement changes the cosmic ruler result

**What if each distance is an average across a redshift interval?** The published measurement is a compressed summary of many observations. The earlier test evaluated a model at one redshift per distance. That approximation deserves a test when expansion can change sharply between observations.

The [response experiment](pre-hackathon-research/second-round/records/transverse-response.json) keeps the original observed values and covariances. It changes only the six transverse model predictions. The radial and volume distances still use their original redshifts. Use flat geometry, one absolute magnitude, distance duality and arbitrary continuous positive H. Permit the same set of responses in the fit with r_d ≥ 145 Mpc and the fit with r_d > 0.

| How to predict each transverse distance | Half-width or displacement in redshift | Additional χ², rounded |
|---|---:|---:|
| Original single redshift | 0 | 14.71094 |
| Fixed uniform average | ±0.02 | 18.33133 |
| Independently adjustable average | ±0.02 | 8.46470 |
| Fixed uniform average | ±0.04 | **19.02668** |
| Independently adjustable average | ±0.04 | **2.97116** |
| Fixed earlier evaluation for every row | −0.04 | 34.36224 |
| Fixed later evaluation for every row | +0.04 | 2.93957 |
| Fixed uniform average | ±0.06 | 18.80717 |
| Independently adjustable average | ±0.06 | 0.27949 |
| Fixed later evaluation for every row | +0.06 | 0.00672 |

For the uniform average, weight every redshift in the relevant interval equally. Average the distance ratio itself before taking a logarithm. In the adjustable case, each prediction can use any nonnegative weights summing to one. This includes all the weight at a single point. The two fits can choose different weights. In the displaced experiment the same fixed shift applies to both fits. That choice is useful for testing the effect of a shared rule.

**Why the direction can change.** Subtract the free-ruler minimum from the long-ruler minimum. The following values show why the assumptions matter. Each number is rounded separately.

| Prediction rule | Free ruler χ² | Long ruler χ² | Extra cost |
|---|---:|---:|---:|
| One redshift | 1167.4226 | 1182.1336 | 14.7109 |
| Fixed uniform average over ±0.04 | 1166.2029 | 1185.2296 | 19.0267 |
| Adjustable weights over ±0.04 | 1162.0493 | 1165.0205 | 2.9712 |
| Same shift of +0.04 for both fits | 1162.0809 | 1165.0205 | 2.9396 |

The fixed uniform average replaces the point rule. It lowers the free-ruler score by about 1.22 and raises the long-ruler score by about 3.10. The adjustable case includes the original point rule. It lowers both scores. The long-ruler fit gains more. Each fit can select its own weights. Subtracting those minima does not minimize the difference for a single shared response.

A common shift of +0.04 gives a still smaller difference. The two long-ruler scores agree to the precision shown. The shifted free-ruler score is slightly higher. The same ordering of differences occurs at +0.06. These examples isolate sensitivity to the assumed response. They do not measure the actual response of the survey or an error in its redshifts.

**How to check the result**

1. With positive expansion in flat space the distance increases with redshift. Every allowed weighted average lies between the endpoint values. Any value between them occurs at some point. Insert these possible points into the ordered distance list. Check the sign of each weight and the cumulative sums at the adverse endpoint.
2. For a uniform window, split it at supernova redshifts. In each gap the distance lies between its neighbours. Integrate these two step bounds with the exact gap lengths. The closure permits a steep positive transition within each gap. The proof checks that two supports do not require different transitions in the same gap. Preserve positive radial derivatives at the measurement points when approximating the limiting sequence.
3. Converting a sum of distances to magnitudes introduces a logarithm of a weighted sum of exponentials. A tangent alone can give the wrong bound for one sign of the weight. The calculation charges an explicit quadratic remainder against the available supernova covariance term. Verify the sign, the remainder and the matrix bound in the stored method. Reconstruct the upper sequence separately.
4. Subtract opposite endpoints of the two score intervals. All 19 response choices have both lower and upper checks for both ruler domains. An [independent check](pre-hackathon-research/second-round/records/independent-window-review.json) rebuilt the inputs and recomputed all 38 lower and 38 upper bounds at 84-digit precision. Its separate check found no duplicate entries among the uniform weights. The archived primary replay now rejects repeated node indices before summation.

**For the player.** Keep two rails at the same width. The first rail fixes the averaging rule. The second lets the fit move its weights. Let the player predict the direction of the change before sliding the switch. Display both absolute costs beside the difference. Label the switch “Assumed survey response”.

**For a paper.** Test the estimator with mock observations passed through the actual survey analysis. Include correlated redshift and angular response and repeat the fit with the full measurement covariance. Use [the DESI analysis](https://arxiv.org/html/2503.14738v2) to identify how the published distances were obtained. A [multiple-redshift analysis of the Lyman-alpha forest](https://arxiv.org/abs/2607.19619) provides a separate route to testing sensitivity to the binning. Avoid counting overlapping observations twice.

### Keep the mean redshift fixed

**How much of the change comes from moving the mean?** Allow any nonnegative distribution of unit mass in each redshift interval. Fix its mean at the published redshift. At half-width 0.04, the **difference of the two infima** is between **10.5061982105 and 10.5061982107**. Each fit can choose its own response. An infimum is a lower limit that a sequence of fits can approach. A single fit need not attain it. Allow the mean to move anywhere in the same interval and the cost falls to about **2.97116**. The interval width alone cannot explain the result.

Use the same flat model, six transverse rows, 1,657 supernova rows and all covariance entries as above. For transverse row j, use the average of D(z)/r_d with respect to its distribution μⱼ. Here D is the comoving transverse distance. A single point can carry some or all of a distribution's mass. The fits in this table may choose different distributions within each stated class. A symmetric response gives equal weight to offsets of opposite sign.

| Response constraint | Half-width | Best free χ² | Best long χ² | Additional χ² |
|---|---:|---:|---:|---:|
| Fixed mean | 0.02 | 1164.72127 | 1176.82768 | 12.10641 |
| Fixed mean | 0.04 | 1163.51762 | 1174.02382 | 10.50620 |
| Fixed mean | 0.06 | 1163.16690 | 1171.62275 | 8.45585 |
| Symmetric | 0.04 | 1163.90114 | 1174.86227 | 10.96113 |
| Mean within 0.001 | 0.04 | 1163.42572 | 1173.62782 | 10.20211 |
| Mean within 0.005 | 0.04 | 1163.09569 | 1171.92251 | 8.82681 |
| Mean within 0.010 | 0.04 | 1162.75912 | 1169.79674 | 7.03762 |
| Mean within 0.020 | 0.04 | 1162.28501 | 1166.95612 | 4.67110 |
| Any mean | 0.04 | 1162.04934 | 1165.02050 | 2.97116 |

The entries are rounded independently. The [centred example](pre-hackathon-research/fifteenth-round/records/mean-40000-0.checked.json) uses 135.917668753051 Mpc for the free ruler and 145 Mpc for the long ruler. These are examples that approach the lower bounds. No confidence level or fit to the actual survey response follows from these numbers.

**Scope.** The calculation fixes the mean of redshift z. It averages only the transverse distance ratio. The radial rows still specify point derivatives. The model allows a distance curve that is nearly flat across an interval and steep in a small part of it. An average radial response could exclude these curves. Its effect on the difference is unknown. The narrow intervals describe arithmetic bounds for this model. They give no survey measurement precision. The result 10.5062 is not a lower bound for every [shared response](#use-exactly-the-same-response-for-both-fits).

#### Why two weights are sufficient for an extremum

Choose one redshift interval. Work in offsets from its centre. If the required mean is m, put weights (q−m)/(q−p) and (m−p)/(q−p) at p < m < q. These weights add to one and give exactly the required mean. A single weight at m is also allowed.

1. For an arbitrary law with that mean, the total distance-weighted masses on the two sides agree. Couple (m−p)dμ(p) to (q−m)dμ(q). Divide the coupled measure by (m−p)(q−m)/(q−p). Each pair now restores the original probability masses. Keep any mass at m separately. Every average is therefore a mixture of the pair averages and the central one.
2. For an allowed range of means, the least and greatest averages occur in the limit at the smallest and largest allowed means. Mixing with an endpoint moves the mean in the desired direction. Distance increases with redshift.
3. Between supernova redshifts, bound D by its values at the two neighbouring nodes. Split at m and at the nodes. Within each pair of gaps, the weight of q decreases as either p or q increases. The two adverse limits occur at gap edges. Preserve the mean when approaching an edge. A forced atom at a node uses the actual node value. For symmetry, split the absolute offset at each node distance and check the exact cuts as well.
4. The [finite proof](pre-hackathon-research/fifteenth-round/records/PROOF.md) covers all pairs. At half-width 0.04 it checks 15 final cases for the free ruler and 109 for the long ruler. A quadratic bound controls the logarithm of a sum of distances. The remaining supernova covariance term pays for this bound. Each upper construction checks the seven other distance predictions for positivity.
5. These are limiting scores. Positive continuous derivatives can concentrate almost the entire distance change at one end of a gap. Keep the prescribed radial derivatives in small intervals. Each pair of adjacent windows has an intervening supernova node. The final window is above the last such node. This permits the separate interpolation choices used in the proof.

#### Use exactly the same response for both fits

Write F(μ) and L(μ) for the free and long infima with six fixed response laws. **Subtracting the two separately optimized scores need not give the smallest value of L(μ)−F(μ).** The following example keeps the mean fixed at each centre and changes only one response between experiments. In each experiment both fits use that same response.

| Shared law at half-width 0.04 | Free χ², rounded | Long χ², rounded | Extra χ², enclosed |
|---|---:|---:|---|
| [A](pre-hackathon-research/fifteenth-round/records/common-A-1_100000000.checked.json) | 1163.517621 | 1174.023819 | [10.5061982105, 10.5061982107] |
| [B](pre-hackathon-research/fifteenth-round/records/common-B-1_100000000.checked.json) | 1163.805024 | 1174.023819 | [10.2187948684, 10.2187948686] |

Row 1.321 has two narrow uniform intervals. The earlier interval moves from an offset near −0.02189 in A to −0.00783 in B. The second lies near +0.04. Rebalance the weights to preserve the mean. The long score stays in its previous interval. The free score increases, so the difference decreases. The [construction](pre-hackathon-research/fifteenth-round/records/PROOF.md) also checks wider intervals. At width 0.00005 the differences are about 10.52143 and 10.23403.

**One statement for every shared response.** For any six fixed centred laws within ±0.04, including discrete and singular laws, the [outer bounds](pre-hackathon-research/fifteenth-round/records/RANGE.md) give

    2.2197788092 ≤ L(μ) − F(μ) ≤ 32.6105004961.

The bounds do not locate the extreme laws. The positive lower endpoint follows from L(μ) ≥ 1174.0238189532 and F(μ) ≤ 1171.8040401440. The second inequality needs one construction that works for every law. Use one ordered set of supernova predictions for each ruler domain. Break all ties by an arbitrarily small strictly increasing perturbation. Narrow the intervals for the prescribed derivatives faster than the size of this perturbation tends to zero. In each gap, concentrate the distance change near either end. The two limiting averages bracket all intermediate choices. At the measurement nodes both limits have the prescribed distance. Project the observation to this interval and bound the residual by the worst admissible pair of weights. The other seven predictions stay positive throughout that residual range. The upper endpoint uses the reverse comparison with L(μ) ≤ 1196.1281212387 and F(μ) ≥ 1163.5176207426.

**For play.** Put two movable weights on the rail and show the mean as a third mark. Let the player change one weight and move the second to keep the mean fixed. Then lock the response across both ruler fits. Display both scores when the difference falls. A rise in the free score can make the long ruler look less costly. Keep this control separate from any prediction about the survey.

### The weight of a star

**How far can a specified description of matter extend into a neutron star?** Hold the outer material fixed. At higher density allow any cold equation of state in the stated class. An equation of state relates pressure P to energy density ε. Require the squared sound speed in units of the squared speed of light to be at most 1/3. Allow upward density jumps at a fixed pressure. Equivalently, require ε−3P to be nondecreasing as pressure increases through the centre.

Define n⋆ as the supremum of matching densities for which a permitted equation of state supports a stable mass limit of at least 2.08 solar masses and a stable 1.4-solar-mass star with tidal deformability Λ ≤ 580. Tidal deformability measures the response to a companion’s gravity. The comparison uses the specified high-density endpoint at a chemical potential of 2.6 GeV with scale parameter X = 2. Densities below are in units of nuclear saturation density n_sat.

**Prescribed analytic extension.** The [core and envelope comparison](#a-stronger-bound-from-the-core-and-the-envelope) gives **1.46439 ≤ n⋆/n_sat ≤ 1.4669981024171** for this model. The first calculation below defines the inputs and explains the earlier proof.

**Earlier comparison.** The [previous interval](experiments/attack_qcd_phase_boundary/REPORT.md) was [1.46425, 1.996821352410]. The first round gave **1.46439 ≤ n⋆/n_sat ≤ 1.55498846976**. The interval is about 83% narrower. This is a reduction of a mathematical interval under the stated model. It has no observational confidence level.

- **Outer material.** Use the soft [Hebeler table](starcream/qcd/hebeler.csv) through 1.1. Omit the 0.00625 row and extend the first retained line to zero pressure. Interpolate ε linearly in P. Above 1.1 put n/n_sat = 1.1u², P = 2.163u³ and ε = (167.8−2 × 2.163)u² + 2P. Pressure and energy density use MeV/fm³. This extension is a specific fit. The [original inputs](https://arxiv.org/abs/1303.4662) and [high-density matching conditions](https://arxiv.org/abs/2111.05350) do not uniquely determine it.
- **Constructive side.** The [lower witness](pre-hackathon-research/2026-12-11/soft-lower.json) joins at 1.46439 with zero density jump. It uses the limiting sound speed, a jump above both central pressures and a second segment up to the endpoint. The same relation supports a star of mass about 2.08000015039 solar masses and a 1.4-solar-mass star with Λ between 579.5269 and 579.5429. The original four interval checks used 256 fractional bits. The final replay reproduced the six stored JSON objects, including the model and certificate. In the archived replay instruction, read `physical.parameters` as `raw["stronger.model.json"].physical.parameters` in this JSON file. The stability calculation assumes rapid phase conversion. A separate numerical integration recovered the heavy star radius of about 11.94849 km and Λ near 579.535 for the lighter star. That cross-check alone does not establish stability.
- **Exclusion side.** Fix the soft relation through 1.1 × (7431/6250)². The [comparison proof](pre-hackathon-research/2026-12-11/soft-upper-1.555.json) excludes every regular, static, spherical, isotropic star in general relativity with mass at least 2.0799995 solar masses under the sound-speed condition. No high-density endpoint, tidal test or stability requirement is needed for this implication. The strict gap below 2.08 covers a mass supremum. Extending the prescribed curve farther only removes choices.
- **Review.** The [independent replay of the sharper limit](pre-hackathon-research/2026-12-11/independent-1555-replay.json) reproduced the first contradiction in all 123 intervals. The slowest interval required 116 passes. The [intermediate proof at 1.58](pre-hackathon-research/2026-12-11/soft-upper-1.58.json) also passed a [separate check](pre-hackathon-research/2026-12-11/independent-stellar-review.json) of 115 intervals on two arithmetic grids. The [earlier bound of 1.61](pre-hackathon-research/2026-12-11/soft-upper-1.61.json) is retained as research history. No external peer review is implied.

**How to play the proof.** Use geometric units G = c = 1. Compactness Z = M/R compares a star’s mass, expressed as a length, to its radius. Give the player a sphere with a cutaway. The player chooses an interval of compactness. For that entire interval start with the smallest permitted density at each pressure. The equations of hydrostatic balance require a minimum rise in pressure towards the centre. That rise requires more interior mass. Repeat the two bounds until the required total mass exceeds the largest value permitted by the chosen compactness interval at the same radius.

In this earlier proof the 38 low-compactness intervals use 128 radial cells. The 85 high intervals use 480. The two covers touch at 0.05 and span 0 to 1/2. They include the limiting endpoints for the inequalities. Show a covered interval only after a strict contradiction. The displayed sphere illustrates the calculation. A sample of individual stars cannot establish the result.

**Why the correction works.** Write t = r/R, D = m(r)/(R t³), E = 4πR²ε, V = 4πR²P and C = E−3V. Use consistent geometric units. For 0 < t ≤ 1 let W(s,t) = min(1,(s/t)³)−s³. Then

**D(t) − Z = ∫ W(s,t)(−dV(s)) + ⅓ ∫ W(s,t)(−dC(s))**, with both integrals over [0,1].

The kernel is nonnegative. Both pressure and C decrease or stay constant outwards. A density jump adds a nonnegative contribution. Lower bounds on the pressure gradient and the decrease in C therefore improve the mass floor. At low compactness the calculation can also subtract an upper bound on the exterior mass from the minimum total. The exact normalization, layer construction, iteration and rounding directions are in the proof record.

**What improved the bound.** Let H(P) = ∫₀ᴾ dP′/(ε+P′) be the relativistic enthalpy variable. For compactness in [a,b], direct radial integration gives H(s) ≥ ¼ log[(1−2as²)/(1−2a)]. In the prescribed outer layers ε ≥ 60P. For a crossing at s > 2b this gives H(s) ≤ (21/40) log[(1−2b)/(1−2b/s)]. The sharper calculation uses these bounds to restrict the radii at which a pressure layer can occur. It then bounds the contribution of that layer to the second integral with directed rational arithmetic. A contradiction needs a strict mass excess. Failure to reach one must leave the interval open.

**What remains open.** The bracket does not identify n⋆. Changing the outer relation changes the problem. An example based on a pointwise pressure band already survives to 1.583394217440 under its own assumptions. Rotation, anisotropic stress and a different speed limit need separate proofs. Do not present the result as a property of every neutron star.

### A stronger bound from the core and the envelope

The new [core comparison](pre-hackathon-research/second-round/records/stellar-core-1.467.json) separates matter whose properties we assume from matter whose properties we want to constrain. The outer layers obey the specified soft relation. In the unknown core, ε−3P can increase inwards by any amount. The proof allows abrupt jumps. It does not require the largest mass to occur on any particular sequence of trial stars.

The new conditional interval is **1.46439 ≤ n⋆/n_sat ≤ 1.4669981024171**. The width falls from 0.532571352410 in the original report to 0.0026081024171. This is a 99.51% reduction of the **mathematical bracket for this prescription**. The precision of the calculated endpoints does not describe our knowledge of nature. In a short presentation use 1.46439 to 1.467 and keep the model name beside it.

#### A proof that accounts for the unknown core

1. The target mass L is 2.0799995 solar masses. Apply the earlier whole-star comparison through total compactness Z = 0.20. There are 38 closed intervals and 128 radial cells. No core assumption is needed on this branch beyond the common density condition above the shorter prescribed extension.
2. A more compact star must reach the matching pressure. The upper bound on enthalpy there is below 0.05. The logarithmic inequality above ensures core compactness z ≥ [1 − (1−2Z) exp(4H_match)]/2 ≥ 0.125. The next calculation covers z from 0.12 to 0.5. These two sets of intervals use **different** compactness variables. This inequality connects them.
3. Fix a range of possible core compactness. Integrate the prescribed envelope outward with bounds on its pressure, enclosed mass and inverse radius. Write v = M_core/L. If v ≥ 1, a lower bound below one already holds. For v ≤ 1 the largest possible total mass in units of L has the bound v + Bv³. B is computed from the envelope. A star reaching L needs 1 ≤ v + Bv³. Bisection gives a lower bound on v, then on the core radius. Repeat with the improved lower bound.
4. Apply the nonnegative kernel identity inside the core, with radii now divided by the core radius. Keep the boundary pressure. At each radius a lower bound on the pressure gradient also bounds the slope of the mean density. This gives a linear lower function across each cell. Integrate that function against s and s⁴. Raise the corresponding pressure and interior mass bounds. A positive excess at the core boundary contradicts the assumed range of z.
5. The calculation uses 122 closed core intervals, 182 radial cells and at most 75 passes. Every interval ends with a strict contradiction. The proof uses directed integer rounding at 10⁻²⁸. The match is at 1.1 × (1154831/1000000)². Any later match keeps the same prescribed outer layers, so the exclusion still applies. The calculation uses no upper bound on the size of a density jump. It does require nonnegative energy density, finite regular central conditions and no horizon.

The portable research checker reproduced all 38 and 122 contradictions. The [independent calculation](pre-hackathon-research/second-round/records/stellar-independent-review.json) used 36 decimal places and a separate expansion of the cell integrals. It reproduced the first strict contradiction in every interval. Its smallest excesses in compactness units exceeded 0.00001112 on the lower branch and 0.00000005733 in the core. It did not repeat the earlier lower example’s stability and tidal calculations. This is an internal computational check.

#### Scientific claim and next attempt to disprove it

[Bedaque and Steiner](https://arxiv.org/abs/1408.5116) studied the tension between heavy stars and the sound-speed limit. [Blaschke and Wojcik](https://arxiv.org/abs/2604.03204) discuss the effect of the assumed onset of stiff matter on mass bounds. The useful result to examine here is the finite comparison argument over all permitted continuations for one explicitly specified outer relation. Priority and broad applicability remain open.

A different low-density relation can move the answer by more than the entire new interval. The [pressure-band test](#how-far-can-pressure-stay-inside-a-band) lets that relation vary. The bracket for the prescribed curve applies only to that curve.

### How much must the sound speed exceed the limit?

A matching density is difficult to measure. Turn the question around. Fix the outer relation through a chosen density. Ask how slowly sound could travel everywhere inside the remaining core of a star of 2.08 solar masses.

The [six speed tests](pre-hackathon-research/second-round/records/stellar-speed.json) use the same analytic soft outer material. For a proposed upper bound q on the squared sound speed in units of c², put α = 1/q. Replace ε−3P by ε−αP in the core. The positive pressure term in the mean-density identity acquires a factor α/3. The gradient uses C + (α+1)V, where C = E−αV. Rebuild the core calculation for each q. A common lower-compactness proof uses the weaker limit q = 0.45.

| Fixed outer relation through n/n_sat | Excluded upper limit q | Number of core intervals |
|---:|---:|---:|
| 1.50 | 0.338 | 65 |
| 1.60 | 0.355 | 45 |
| 1.70 | 0.375 | 41 |
| 1.80 | 0.395 | 39 |
| 1.90 | 0.420 | 98 |
| 2.00 | 0.440 | 47 |

For each excluded cap there must be two core pressures P₁ < P₂ with Δε < ΔP/q. Here ΔP = P₂−P₁ and Δε = ε₂−ε₁. When Δε > 0 this implies ΔP/Δε > q. The first inequality also covers a zero energy difference. For a piecewise smooth relation with positive dε/dP and only upward jumps in energy density, dP/dε must exceed q somewhere. Otherwise the smooth segments and jumps together would imply Δε ≥ ΔP/q. For example, if this specific outer relation holds through twice nuclear saturation density, sound must travel faster than √0.44 c, about **0.6633 times the speed of light**, somewhere inside the core. The number 0.44 refers to a squared speed ratio.

The exact matching densities in the record are slightly below the displayed densities. Extending the same outer curve up to the displayed value preserves the exclusions. The low branch covers 38 intervals. The six core covers contain a further 335. In this test the larger enthalpy bound gives z ≥ 3/26 for the high-compactness branch. Its cover starts at 0.11. No high-density anchor or tidal limit is needed for these implications. The [independent replay](pre-hackathon-research/second-round/records/speed-review-final.json) used 36 decimal places. It reached the same first strict contradiction in all 373 intervals and checked the rounded density limits.

[Reed and Horowitz](https://arxiv.org/abs/1910.05463) previously used mass and tidal information to bound the peak sound speed for a set of equations of state. Here the exclusion uses the mass condition and a prescribed envelope. It allows any continuation satisfying the stated monotonicity test. These are one-sided results. A cap above a listed value can also fail. The six tests do not identify the exact minimum speed. They give a stepwise lower bound by nesting. Do not interpolate a straight line through the six numbers. Neither these limits nor the density bracket can be applied to another outer relation without a new proof.

### What a heavy star requires at a single density

**At 1.65 times nuclear saturation density, the pressure must exceed 11.5 MeV/fm³ in the following model.** This implication needs no pressure band above the crust. It applies to a regular, static, spherical star in general relativity with isotropic pressure and a mass of at least 2.0799995 solar masses. Keep the soft crust. Limit the squared sound speed to 1/3 above a pressure of 11.5 MeV/fm³. The limit can instead start at the actual pressure at that density.

Here and below use positive baryon density n, nonnegative energy density ε, a finite centre and a finite surface at zero pressure. No sphere inside the star may contain a horizon. Use n_sat = 0.16 fm⁻³. The soft crust gives n₀ = 0.176 fm⁻³, P₀ = 2.163 and ε₀ = 167.8. Pressure and energy density use MeV/fm³. Above n₀ require continuous nondecreasing P(n). Use the cold first law

    ε(n)/n = ε₀/n₀ + ∫[n₀,n] P(s) ds/s²,     μ = (ε+P)/n.

Here μ is the chemical potential. A constant-pressure interval describes a phase transition. Keep the full interval when checking pressure limits. The inverse ε(P) can jump upwards. Require ε−P/q to be nondecreasing above the stated pressure. This is the precise condition for a proposed squared speed cap q. It includes density jumps. No derivative is required at a jump.

The [two individual pressure tests](pre-hackathon-research/seventh-round/records/notes/pressure-proof.md) give separate implications. In each row, set q = 1/3 above the test pressure. Assume the same mass and crust as above.

| n/n_sat | Density in fm⁻³ | Required pressure in MeV/fm³ | Upper edge of the comparison band in MeV/fm³ |
|---:|---:|---:|---:|
| 1.61 | 0.2576 | > 10.1 | 10.064988114368244 |
| 1.65 | 0.2640 | > 11.5 | 10.809116329497709 |

**Why one value helps.** Suppose P(n_t) ≤ P_b for the density and test pressure in a row. On the inner side of P_b, the density must be at least n_t. The first law then gives ε ≥ (ε₀+P₀)n_t/n₀ − P₀. For the second row this is 252.7815. The core condition adds at least 3 units of energy density per unit of pressure above P_b. The full proof also bounds the mass in the material outside this core. If the speed cap starts at P(n_t), it covers P_b whenever the assumed ceiling holds. This explains why the implication survives that change.

A star under these assumptions that obeys the 1.65 pressure ceiling must violate the stated speed condition somewhere above the ceiling. This includes every ceiling up to 11.5, about 6.39% above the comparison value. A cap that starts at a different, higher density needs a separate proof.

### How far can pressure stay inside a band?

Now let the pressure vary between two curves. Use the first two columns of the [lower](experiments/attack_qcd_phase_boundary/inputs/eft_low.dat) and [upper](experiments/attack_qcd_phase_boundary/inputs/eft_high.dat) tables. Interpolate pressure linearly in n. Denote these functions by D_L and U. Compute ε from the first law. The other table columns do not fix it. See [Koehn et al.](https://arxiv.org/abs/2402.04172), the [archived data release](https://github.com/nuclear-multimessenger-astronomy/jester/tree/0159aa68fd77e025131c5ba44557768cb35969e2/jesterTOV/inference/data/chiEFT/2402.04172) and the [input revisions](experiments/attack_qcd_phase_boundary/inputs/sources.json). Treat the pressure limits as exact assumptions for this test.

**Define the match.** Choose n_t in [1.1, 2] n_sat. Require D_L(n) ≤ P(n) ≤ U(n) for every n from n₀ through n_t. Require q = 1/3 above P(n_t). One equation of state must satisfy all three further conditions.

1. The supremum of stable, nonrotating masses is at least 2.08 solar masses.
2. A stable star of 1.4 solar masses has tidal deformability Λ ≤ 580. Use barotropic radial perturbations and rapid phase conversion.
3. The extension reaches the endpoint at μ = 2600 MeV, X = 2, n = 6.47 fm⁻³ and P = 3823 MeV/fm³.

Use a separate symbol for the supremum of feasible n_t in each row. The brackets use the nominal constants in the [stellar proof](pre-hackathon-research/seventh-round/records/notes/proof.md).

| Outer law | Quantity | Lower bound | Upper bound |
|---|---|---:|---:|
| Fixed soft crust through n₀ | n⋆_band / n_sat | 1.583394217440 | 1.595 |
| [Variable outer layers](pre-hackathon-research/seventh-round/records/notes/outer-proof.md) | n⋆_outer / n_sat | 1.583394217440 | 1.7 |

For the second row require P ≤ 0.0058 ε^(4/3) and P ≤ 0.01 + (ε/80)² wherever ε ≤ 165. At n₀ require ε ≥ 165 and P ≤ 3.6. Apply the same cold first law from the chosen anchor. Also enforce band membership at n₀. Both tabulated crusts pass the two low-pressure inequalities on all 84 retained segments each. The stiff table has P₀ = 3.542, above U(n₀) ≈ 3.3502. Passing the low-pressure checks alone does not qualify that table for this bracket.

**Read the lower limit carefully.** In the [one example](pre-hackathon-research/seventh-round/records/notes/lower-scope.md), the squared speed reaches 1/3 at **1.464** n_sat. The same material stays inside the pressure band until about **1.583394** n_sat. The bracket concerns the end of required band membership. The earlier bracket around 1.465 concerns a prescribed analytic pressure curve. The two tests ask different questions.

The example follows the specified soft polytrope up to n₁ = 1.464 n_sat. Write its last pressure and energy density as P₁ and ε₁. Continue without a jump, with

    P = P₁ + (ε₁+P₁)[(n/n₁)^(4/3)−1]/4,     ε = ε₁ + 3(P−P₁).

A [rational check](pre-hackathon-research/seventh-round/records/lower-scope.json) covers 388 complete pressure cells and part of the next. It places the upper-edge crossing in [1.583394217440, 1.583394217441] n_sat. The pressure clears the lower edge by only about 0.00003 MeV/fm³ near n₁. The later transition is above both central pressures.

The [archived stellar calculation](experiments/attack_qcd_phase_boundary/poly_band208.certificate.json) uses 256 fractional bits. It bounds the heavy mass between 2.080259076597 and 2.080259076598. For the lighter star it gives 579.921485516584 ≤ Λ ≤ 579.950113126493. This leaves about 0.05 at the upper end. The pressure check used the saved intervals, including the radial stability results. The final audit also repeated the stellar integration with the archived software. It reproduced the stored results. This replay uses the same method. The example supplies one admissible outer law. It gives no lower limit for every possible crust.

#### Why a change of matching density matters

If the speed cap applies everywhere, decreasing n_t only removes pressure constraints. If the cap starts at P(n_t), decreasing n_t also extends the speed constraint. A single failed match no longer excludes every later match. The following covers treat **every real matching density** in each closed interval. The two brackets above also hold with the global cap. The example satisfies it.

| Outer law | Matching density in units of n_sat | Excluded masses in solar masses |
|---|---|---:|
| Fixed soft crust | [1.595, 2] | ≥ 2.0799995 |
| Fixed soft crust | [1.85, 2] | ≥ 1.9999995 |
| Variable outer layers | [1.70, 2] | ≥ 2.075 |
| Variable outer layers | [1.95, 2] | ≥ 1.995 |

The upper proofs use no stability test, tidal data or high-density endpoint. The small gaps below 2.08 and 2.0 cover a supremum of stable masses. Only the fixed-crust interval that starts at 1.595 needs the lower pressure curve, and only up to 1.595. The upper curve suffices for the variable outer layers under their other assumptions.

**How the exclusion works.**

1. Bound ε from below with the first law. At a pressure limit P_j, a lower limit μ_j on the chemical potential gives the supporting line μ_j n − P_j. On each interval, the slope of U is small enough to retain a lower bound on ε−3P as the match moves.
2. Cover the allowed total compactness M/R. Hydrostatic balance and the density bounds either require excess mass or give a lower bound on the compactness at the edge of the core. For variable outer layers use the enclosed mass fraction as the independent variable. This avoids fixing a crust curve.
3. Bound the envelope with the enthalpy increment dP/(ε+P) = d ln μ. It vanishes on a constant-pressure interval. The [comparison proof](pre-hackathon-research/seventh-round/records/notes/proof.md) combines the mass and radius equations to cancel the unknown local energy density.
4. Apply the positive core integral to each remaining interval, including every allowed boundary energy and upward density jump. The minimum required mass exceeds the upper limit there. The checker verifies that consecutive intervals touch. A sample of possible stars would not suffice.

#### How high must the speed be with only upper limits on pressure?

For each row impose **32 upper pressure limits** at equally spaced densities from just above n₀ through the last density. Use the fixed soft crust. Require P ≤ U at those points. Apply the proposed cap only above the last U value. Each number in the table is a squared speed cap that fails. A blank means that no such test is in this record.

| Last density in units of n_sat | Mass ≥ 2.0799995 | Mass ≥ 1.9999995 |
|---:|---:|---:|
| 1.65 | 0.337 | |
| 1.70 | 0.343 | |
| 1.80 | 0.356 | |
| 1.85 | | 1/3 |
| 1.90 | 0.368 | 0.34 |
| 2.00 | 0.380 | 0.35 |

For example, if the 32 limits hold through twice nuclear saturation density, the more massive star requires a violation of q = 0.38. In piecewise smooth matter with upward density jumps, sound must travel faster than √0.38 c somewhere in the remaining core. The [eight checks](pre-hackathon-research/seventh-round/records/speed.json) give no exact minimum and no interpolation between rows.

#### How the mass scale enters the result

Use G₀ = 6.67430 × 10⁻¹¹ in SI units. Hold c, the energy conversion, all matter inputs and the [nominal solar gravitational parameter](https://arxiv.org/abs/1510.07674) fixed. Write ℳ = GM/(GM_sun)ᴺ for mass in nominal solar units. Here M is the mass in kilograms. See the [reference constants](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45).

A star of mass ℳ at G maps to a mass ℳ√(G/G₀) at G₀. Its geometric radii scale by the same factor. The dimensionless comparison contains G ℳ². For all **19 fixed-crust upper mass tests**, the original thresholds survive G/G₀ ≥ (9999/10000)² = 0.99980001. The [17 scaled checks](pre-hackathon-research/seventh-round/records/scaled-confirmation.json) and [two separate pressure checks](pre-hackathon-research/seventh-round/records/scaled-pressure-confirmation.json) cover every mass from 0.9999 of its original threshold upwards.

For the variable outer layers, the 2.08 target survives G/G₀ ≥ (2.075/2.08)². The 2.0 target survives G/G₀ ≥ (1.995/2.0)². These margins apply to the targets. They do not extend the two-sided brackets to other constants. Those also require the lower example, its stability and its tidal response.

The 22 nominal comparisons cover 3,973 intervals. The 19 scaled comparisons cover another 3,527. The 24-place and 34-place implementations use the same physical argument. A shared assumption can affect both. The tests give conditional mathematical limits. They give no probability for the pressure law of a real pulsar.

### When does a diffuse star change the mass limit?

A star can satisfy the pressure law without reaching nuclear density. In that case the low-density material sets its mass. A limit for a dense core alone leaves this possibility open. The next test covers both ranges of compactness. It uses the nominal constants above.

**Assumptions.** Consider regular, static, spherical stars in general relativity. Require isotropic pressure, no horizon and nonincreasing energy density outwards. Use the cold first law with nonnegative pressure that does not decrease with baryon density n. Allow inward density jumps at fixed pressure. Express P and ε in MeV/fm³. Use n_sat = 0.16 fm⁻³ and n₀ = 0.176 fm⁻³.

1. At ε ≤ 1.25 impose P ≤ κ ε^(4/3). At ε ≤ 165 also impose P ≤ 0.01 + (ε/80)².
2. At n₀ require P ≤ 3.6 and ε ≥ 165. From n₀ to the actual matching density n_t require P(n) ≤ max(3.6,U(n)). Interpolate U linearly in n.
3. From the actual match inwards, ε−3P must be nondecreasing in pressure. The upper comparison imposes no sound-speed limit below that match.

Here M is the gravitational mass expressed as a length in kilometres. R is the radius at the first zero of pressure. Set Z = M/R and X = 4π K M². The [stellar equations](pre-hackathon-research/fourteenth-round/records/dilute/dilute.md) specify the unit conversion K. Use m for the numerical mass in nominal solar units.

#### Diffuse stars with 0 < Z ≤ 0.05

For κ = 0.008 the **mass supremum is between 1.9182494947688784 and 1.9182494947688785 solar masses**. No star reaches it. The equations of state can differ between stars. This limit applies to diffuse stars in this class.

The [exact comparison](pre-hackathon-research/fourteenth-round/records/dilute/exact-dilute.md) uses the index-three Lane–Emden equation. Let ξ₁ be the first positive zero of θ. Define μ₃ and ρ_* by

    (ξ²θ′)′ = −ξ²θ³,    θ(0) = 1,    θ′(0) = 0,
    μ₃ = −ξ₁²θ′(ξ₁),    ρ_* = 64 μ₃² ≈ 260.68968664.

These two constants are dimensionless. For κ ≥ 0.008, the quadratic ceiling extends the power bound through ε = 165. On [1.25,165] the ratio of the quadratic to ε^(4/3) has only an interior minimum. The two endpoints suffice. For smaller κ use 0.008 as a conservative coefficient throughout this comparison.

Use t for the fraction of mass enclosed and y = (r/R)³ for the fraction of volume. The reference volume is Y(t) = (ξ/ξ₁)³ at t = −ξ²θ′/μ₃. Let λ be the maximum of y/Y, using its limit at the centre. If X/κ³ ≥ ρ_*, the relativistic pressure gradient and the ceiling give y′/λ < Y′ almost everywhere. Here Z³ ≤ 1.5 × 165 κ³ controls the part above ε = 165. Integration gives y/Y < λ at every positive t. The central derivative gives the same strict inequality at zero. This contradicts the definition of λ.

The [compactness correction](pre-hackathon-research/fourteenth-round/records/dilute/lane-proof.md) gives X/κ³ < ρ_* (1−2JZ)³ with J > 0.26164642. It requires R³ > M ξ₁³/(4π K E μ₃) for a power ceiling through ε = E. The radius condition can be omitted if the power ceiling holds throughout the star. The correction need not be sharp at fixed Z.

#### Denser stars with 0.05 ≤ Z < 0.5

| Maximum κ | Actual n_t/n_sat | Excluded m | Core rectangles checked |
|---:|---:|---:|---:|
| 0.00845 | 1.70 to 2 | ≥ 2.0795 | 153 |
| 0.00845 | 1.85 to 2 | ≥ 1.9995 | 1,249 |
| 0.008 | 2 | ≥ 1.9497 | 3,404 |

The [first two comparisons](pre-hackathon-research/fourteenth-round/records/critical/proof.md) use 60 compactness intervals and 178 pressure crossing intervals, followed by the bound at high compactness. The [last comparison](pre-hackathon-research/fourteenth-round/records/compact/variable.md) uses the stricter surface condition. At κ ≤ 0.008 and n_t = 2 n_sat the diffuse limit is lower still. Thus **every static star in that class has m < 1.9497**. If the power ceiling is removed, the [separate radius test](pre-hackathon-research/fourteenth-round/records/compact/README.md) still excludes m ≥ 2 at that match for R ≤ 35.13 km. It retains the quadratic ceiling.

#### A threshold for existence

Choose one of the **first two** rows above. Let L be its excluded mass threshold. Put X₁ = 4π K M_sun² with M_sun in kilometres. For a target m ≥ L with 0.008 < κ_c(m) < 0.00845, set

    κ_c(m) = (X₁ m² / ρ_*)^(1/3).

For each match in that row, a regular static star of mass at least m exists **if and only if κ > κ_c(m)**. At equality the supremum equals m and remains unattained. For κ below or at the threshold, both compactness ranges exclude the target. Above it, choose a coefficient strictly between κ_c(m) and min(κ,0.00845). The diffuse construction then permits that mass. The [threshold intervals](pre-hackathon-research/fourteenth-round/records/critical/thresholds.json) give the following examples.

| Target m | Match range in n_sat | Lower endpoint of κ_c | Upper endpoint of κ_c |
|---:|---:|---:|---:|
| 2.00 | 1.85 to 2 | 0.008225707377171678 | 0.008225707377171679 |
| 2.08 | 1.70 to 2 | 0.008443622632334468 | 0.008443622632334469 |

**Radial stability.** The [existence proof](pre-hackathon-research/fourteenth-round/records/stability/radial-stability.md) first chooses a profile of index just below three. It then takes Z sufficiently small. The quadratic form gives a positive lower bound on each squared radial mode frequency. The bound can tend to zero along the sequence. The proof excludes the solutions with infinite weighted norm at both endpoints. The pressure extension stays below its curved ceiling along the entire first segment.

The [rest energy check](pre-hackathon-research/fourteenth-round/records/rest/rest-energy.md) permits ε/n → 930.4 MeV as n → 0. It fixes the soft anchor at n₀ with ε = 167.8 and P = 2.163. The pressure curve between these limits remains free. These stars can be extremely large. They can avoid the nuclear layers entirely. The result gives no maximum mass for a single fixed equation of state. It supplies no rotation, tidal, nonradial stability or high-density endpoint test. Do not present it as a model of the observed pulsar.

### What does the pulsar mass measurement say?

**The choice of 2.08 solar masses matters.** [Fonseca et al.](https://arxiv.org/pdf/2104.00880#page=13) report a median mass of 2.08 solar masses for PSR J0740+6620. A median has substantial probability on either side. This pulsar rotates about 346.532 times per second. The stellar proofs above describe static stars. A comparison with the radio data needs both qualifications.

Use the four final mass grids from the [public timing release](https://doi.org/10.5281/zenodo.4773599). A posterior distribution gives weights to possible masses under the timing model and its prior assumptions. [The timing analysis](https://arxiv.org/pdf/2104.00880#page=11) uses uniform priors for companion mass, cosine of inclination and distance. The three timing models group dispersion measurements in different time intervals. Dispersion comes from delays in radio waves as they pass through free electrons. The released model average gives equal weight to the three analyses. After normalization, the combined grid and their arithmetic mean agree to within 10⁻¹⁵ in total variation. Here total variation is half the sum of absolute differences in grid weights.

The [new calculation](pre-hackathon-research/twelfth-round/records/mass-tails.json) sums the normalized weights at or above each test mass. The third column shows the range across the three timing models. The last column treats consecutive weights as the heights of a linear density and normalizes its integral. Each column uses the same 500 masses. Values are percentages, rounded to two decimal places.

| Test mass in solar masses | Combined grid | Three timing models | Combined linear density |
|---:|---:|---:|---:|
| 1.950 | 97.54 | 96.87–98.43 | 97.47 |
| 1.995 | 89.39 | 86.62–92.66 | 89.60 |
| 2.000 | 87.99 | 84.90–91.62 | 88.17 |
| 2.025 | 79.18 | 74.27–84.75 | 79.02 |
| 2.050 | 66.78 | 59.95–74.35 | 66.94 |
| 2.075 | 53.39 | 45.33–62.21 | 53.02 |
| 2.080 | 49.74 | 41.50–58.72 | 50.17 |
| 2.105 | 36.43 | 28.19–45.37 | 36.33 |
| 2.130 | 24.09 | 16.90–31.91 | 24.29 |

**A useful control.** Assume each node weight comes from its own cell only. Allow it to move within the cell bounded by the midpoints to its neighbours. Keep the endpoints at the first and last grid masses. At 2.08, the combined fraction lies between 49.73% and 50.66% with outward rounding. Allow arbitrary mixtures of the three timing models as well. The resulting range is 41.50% to 59.61%. To check this, count only cells entirely above the threshold for the lower bound. Count every cell that reaches the threshold for the upper bound. Then take the extreme values over the three models.

**Change the test mass.** A player can move a threshold from 2.080 to 2.105 or 2.130. The combined grid fraction falls from 49.74% to 36.43% or 24.09%. [Uniform rotation can support a larger mass](https://arxiv.org/abs/1601.06083). If rotation raises the maximum, a larger measured mass is necessary to require the same static mass limit. These positive offsets test that direction. The calculation supplies no correction for this pulsar. Even the exact static cut 2.0799995 and the rounded cut 2.08 select the same grid nodes.

These fractions concern the pulsar mass. They give **no probability that the sound speed exceeds its proposed limit**. That question requires a model for rotating stars, a likelihood, a prior over matter models and a treatment of the other observations. The table uses the specified 2021 release only.

#### Do the released tables agree?

Use the one-dimensional pulsar mass distribution `pdf_M1` for the table above. The [independent comparison](pre-hackathon-research/twelfth-round/records/mass-joint.json) tests three other routes. Read the two variable names in each field in row, column order. Treat the normalized grid values as point weights. The public release does not specify a rule for assigning all two-dimensional weights to cells. The conclusions below are conditional on these conventions.

| Route to the pulsar mass | Weight at or above 2.08 solar masses |
|---|---:|
| Released one-dimensional mass distribution | 49.74% |
| Sum `pdf2D_M1COSI` over inclination cosine | 49.74% |
| Convert `pdf2D_M2COSI` using the mass function in each timing model, then average | 50.13% |
| Sum `pdf2D_M2M1` over companion mass | 54.57% |

The first two normalized distributions agree to within 10⁻¹⁵ in total variation. The third route uses the [binary mass equation](https://arxiv.org/pdf/2104.00880#page=11). Write y for companion mass, c for the cosine of inclination and f for the binary mass function. In this paragraph c denotes an angle coordinate. The pulsar mass is at least t exactly when

    y⁶(1−c²)³ ≥ f²(y+t)⁴.

All quantities before squaring are nonnegative. The left side divided by (y+t)⁴ increases with y and decreases with c here. Thus opposite cell corners suffice. Use the actual mass function from each of the three model files. Average their three normalized answers with equal weights. For the combined result the allowed range from movement within closed midpoint cells is **49.84% to 50.60%**, rounded outwards.

**Compare the same cells at 2.08.** Node 237 is at 2.079959919840 solar masses. Its cell crosses 2.08 and contains about 0.916% of the one-dimensional mass weight. For each distribution on the mass axis, sum indices 238–499 for the lower endpoint. Include index 237 for the upper endpoint. Divide each sum by the total. These ranges use closed midpoint cells and round outwards.

| Route | Possible percentage at or above 2.08 |
|---|---:|
| Released `pdf_M1` | 49.7369% to 50.6531% |
| Transform `pdf2D_M2COSI` | 49.8475% to 50.5918% |
| Sum `pdf2D_M2M1` over companion mass | 54.5719% to 55.7059% |

The first interval contains the second. The two node sums on opposite sides of 50% do not establish a disagreement. The third interval is separate. Use the released one-dimensional distribution for pulsar mass statements. Do not substitute the companion-mass table for it.

**A discrepancy survives movement within cells.** The fourth route differs from the first by 0.0701674 in total variation on the nodes. Let each weight split freely within its closed midpoint cell. Even under this convention at least **4.1623859519%** of the probability cannot be matched. One short proof uses zero-based mass indices 233 through 457 of the fourth distribution. Their probability is at least 0.593863457888. Only indices 232 through 458 of the first distribution can overlap these cells. They have probability at most 0.552239598369. The difference is a lower bound.

The record also verifies a matching with that deficit to within 10⁻¹². Each mass interval can supply any overlapping destination cell. Serve the intervals in increasing order of last possible cell. Allocate their weight to available cells from left to right. Start with the groups that have unmatched weight. Mark all their possible cells, then all groups that supplied those cells. Repeat until no new group is marked. The excess of marked supply over marked capacity equals the unmatched amount in exact integer arithmetic. This proves optimality without assuming the allocation procedure is optimal. For the third route the corresponding minimum unmatched fraction is between 0.000000231338 and 0.000000231339.

The discrepancy also appears on the companion mass axis. Summing `pdf2D_M2M1` over pulsar mass gives a total variation distance of 0.09233618 from `pdf_M2` for the combined model. An independent calculation of the minimum unmatched weight used a different algorithm and confirmed the bound for all four tables. The reviewers proposed different explanations, including lost row endpoints and coarse sampling of a narrow ridge. Neither proposal reproduces the production procedure.

These checks compare representations of the same data. They cannot determine how the discrepancy arose. The table order, integration method and treatment of cell boundaries matter. Do not combine the four routes as separate observations. A [later analysis of the same timing data](https://arxiv.org/pdf/2608.18047#page=16) reports 2.06 ± 0.06 solar masses for its model B. That analysis supplies a separate comparison. It did not enter these calculations.

### The invisible satellite

Can an apparent dark satellite still contain stars? Open the [Jackpot study](experiments/attack_jackpot_chromatic/REPORT.md). Show a 0.34 arcsec aperture. Fit the foreground, lensed arcs and possible satellite together. Let the player compare two permitted scenes. One has zero satellite light. The other has 0.65 microjanskys (µJy) in the Hubble F814W filter.

The native-resolution upper limits at the mass marker are 2.644 µJy in F814W and 4.289 µJy in F160W under the stated profile grid. The forward model supplies the tighter limits. The tested colour constraints do not tighten the red endpoints. A positive residual exceeds the eight controls. Even the best one-sided rank with eight controls is 1/9. The proper outcome is **Unresolved**.

The [local prediction record](certificates/jackpot_chromatic/jwst_12088_preregistration.json) covers the [JWST program 12088 plan](https://www.stsci.edu/jwst/phase2-public/12088.pdf). It has a local digest and no independent timestamp. Under its stellar templates at 0.65 µJy in F814W, F200W is predicted at 1.113–1.709 µJy. F070W, F115W, F200W, F277W, F356W and F444W form the scheduled set in the record. F150W is an extra forecast.

Use the exact frozen rule for any future test. It calls for both pipelines to meet a global one-sided probability threshold of 0.01. It also requires positive signals of at least three standard errors in two scheduled filters, including a long-channel filter. Retain the null scenes, simultaneous region and faint-source recovery requirements. A missed detection alone cannot rule out all stars.

### Neutrino ordering

**How many apparent decisions survive simulation noise?** A neutrino mass ordering specifies which masses are heavier. The [archived study](experiments/attack_neutrino_calibrated/REPORT.md) compares inverted and normal ordering. In its test, CLs is the upper-tail probability under inverted ordering divided by the corresponding positive probability under normal ordering. The decision threshold is 0.05. The optical depth τ measures scattering since reionization.

The [new tail calculation](pre-hackathon-research/2026-12-11/ordering-tail-audit.json) uses the first 5,000 ordinary draws per ordering in each of 672 fixed cases. It drops adaptive points and tilted draws. Under the specified generating means, independent binomial draws for the two orderings and the fixed test statistic, **516 cases** have simultaneous one-sided 95% simulation lower bounds above 0.05.

- All 32 free-τ cases clear the cutoff. The smallest lower bound is 0.23608.
- At τ = 0.075, 28 of 32 clear it. At all nine sampled depths from 0.080 through 0.120, all 32 clear it. The smallest lower bound at 0.080 is 0.05645.
- The other cells remain unresolved by this one-sided test. No interpolation between the tested depths follows. The limits concern simulation uncertainty. They give no physical confidence level for the mass ordering.

**Small checker challenge.** Let X and Y be the counts in the inverted and normal tails. If the probability ratio is at most r ≤ 1, the odds ratio is also at most r. Conditional on T = X+Y, use weights proportional to C(5000,j) C(5000,T−j) rʲ. Here C counts combinations. The upper tail for j ≥ X is largest at the largest permitted odds ratio. A tail smaller than 1/13440 excludes this r. This spends at most 0.05 across the 672 cells. The tests in r are nested. Recalculate a limiting cell with exact integer sums. Let the player change the number of simulations in a labelled simulation, never in the archived counts.

### Early dark energy

Move the calibration control through 0.075 magnitude. Compare the two fixed scalar-field cases at H₀ = 73 with the 82 archived Chevallier–Polarski–Linder (CPL) predictions. CPL allows the dark energy equation of state to evolve. Each prediction receives the same allowance |δ| ≤ A. Its best score is B + max(0, d−A)²/σ². B is the score with a free offset, d the absolute best offset and σ ≈ 0.02974662458 magnitude.

The [new offset test](pre-hackathon-research/2026-12-11/early-energy-offset.json) finds the first CPL tie at A ≈ 0.074897 for `main-194` and 0.075028 for `main-323`. Both first meet `main-253`. At 0.075 the two choices give different rankings. The score difference of about 0.016 between the scalar cases at A = 0 is much smaller than the roughly 0.53 change in one case with denser numerical integration. The [archived physical fits](experiments/attack_hubble_tension/REPORT.md) remain numerical examples. Refit all families with identical integration accuracy, data choices and nuisance treatment before interpreting a ranking. This test and the distance-only calibration thresholds answer different questions.

## 8. Build and release

### Tools

The checked Mac has an Apple M1, 16 GB of unified memory, Chrome, Safari, Xcode, Node 22.23.2, pnpm 11.28.0, Python 3.12.13 in the astronomy environment, NumPy, SciPy, Astropy, ImageMagick, WebP tools and FFmpeg. No additional app is required for the shared game scene.

- Use [Three.js with WebGL 2](https://threejs.org/docs/pages/WebGLRenderer.html), TypeScript and [Vite](https://vite.dev/guide/) after kickoff. Record resolved versions and commit the lockfile. Use browser audio after a gesture. Use a worker for exact checks. Serve static files over HTTPS. Keep all runtime assets local. No sign-in, database or live AI call is needed.
- Optional installation before the event, [Blender 5.2 LTS for Apple Silicon](https://www.blender.org/releases/5-2/). Use it after kickoff for one original, carefully lit instrument model. Export a compact binary glTF file (GLB). A procedural model can replace it. Avoid a second engine, remote render pipeline and dependence on a large asset catalog.
- Use a separate Python environment for event calculations. Recreate only the dependencies needed for the chosen tasks. Use SciPy with HiGHS to propose a solution and a separate arithmetic check to accept it. Record what generated each file. Limit concurrent numerical jobs on the M1.
- Use a static host chosen at kickoff. A working preview URL is sufficient if custom DNS is slow. Keep an offline build and a local video copy. Test capture at 1080p early with the macOS recorder. Confirm microphone permission and check intelligibility.

- The second check found Final Cut Pro Creator Studio, Pixelmator Pro, HandBrake and about 219 GiB free. No additional editor, game engine or graphics driver is needed for the planned trials. Blender and OBS Studio were absent from the usual application locations at that check.
- Optional [OBS Studio](https://obsproject.com/download) for recording the actual game. On this Mac it can [capture just the browser’s audio](https://obsproject.com/kb/macos-desktop-audio-capture-guide). For editing, put the full mix on track 1, narration alone on track 2 and browser audio alone on track 3. Check [the recording tracks](https://obsproject.com/kb/multiple-audio-track-recording-guide) with a short test. Avoid recording the same browser audio twice. Use headphones and disable notifications. Connect power for the final capture.
- Test the final export once on a second device. A 1080p, 30 frames/s recording is a suitable fallback if screen capture slows the game. Use an original sound mix. Check for intelligible narration at low volume.

### Before the clock starts

Confirm eligibility and registration. Check access to the kickoff email or Discord, repository account, static host and video upload account. Check free disk space, charging and recording permissions. Decide whether to install Blender. Keep the earlier research in this folder. Keep the event repository, application code, art, checker and video work for kickoff. No external service needs a copy of the sealed observations.

After kickoff, before event agents start, prepare a clean input folder outside the research tree. Copy only the two results in the [declared-inputs ledger](pre-hackathon-research/DECLARED_INPUTS.md) for the initial trials. Match each file to its recorded digest and check its redistribution terms. For an extract, retain both digests and the extraction method. Exclude links to other folders, previous programs and raw observation directories. Give the event agents access to this input folder and the new project only. Keep the original research folder separate from recursive searches and builds.

### Parallel work after kickoff

Assign one human decision owner. If working solo, delegate bounded tasks to AI agents. Keep one owner for each file. One person can cover several work areas.

| Owner | Delivers | Interface agreed in the first 30 minutes |
|---|---|---|
| Research | New experiment on declared inputs, masks, model and witness | Original byte files, physical meaning, units and calculation trace |
| Verification | Fresh exact checker, independent replay and negative tests | One immutable record in, decision plus failed check or slack out |
| World | Optical scene, controls, animation, audio, reduced-motion and touch modes | Selected record and proposed player edits in, view events out |
| Integration | Phrase, lesson, challenge state, inspector, export, deployment, credits and film | Owns state, versions, error handling and the release decision |

### Clock

Elapsed hours start at the official kickoff. The objective is a complete first version by hour 14 with room for sleep, recovery and submission. The table is a proposed schedule, not an event requirement.

| Hours | Build and test | Decision at the end |
|---|---|---|
| 0–0.75 | Read the brief. Create the new repository and ledger. Record the phrase and its role. Agree on scene, units and evidence. | A single public question and a safe set of inputs. |
| 0.75–2 | Deploy a shared 3D scene, input, restart, a working check and an error case. | The URL opens on another device. |
| 2–4 | Build the three pairs of short trials. Run the scientific checks separately where possible. | Test one consequential action per game. List missing mechanics. |
| 4–6 | Complete the six trials. Fix switches, restarts, controls and feedback. | Each game can finish and restart. Check touch input. |
| 6–7 | Have the owner play all six. Compare voluntary replays and the owner's responses. | Record the owner's decision or leave the selection open. |
| 7–10 | Complete the chosen round if selected. Connect the experiment and export. Otherwise improve shared components. | Check the download in a fresh session and record a complete demonstration. |
| 10–12 | Test Safari, Chrome, a phone, reduced motion and a clean installation. Improve lighting, motion, sound and legibility. | Remove incomplete release features. Leave the blind test sealed unless section 6 passes in full. |
| 12–14 | Freeze the main build. Check the public link, attribution and records. Film a full rehearsal. | A complete submission is available. Keep its revision and video safe. |
| 14–20 | Rest and retain contingency time. | Resume from the last verified revision. |
| 20–22 | Independent replay. Check the organizer’s final form. Edit and caption the film. | Stop adding features. |
| 22–23 | Submit repository and video links. Include the live link where allowed. Check access from a signed-out session. | Save the receipt. Target 17:00 GMT on 13 December. |
| 23–24 | Resolve submission problems only. | Deadline 18:00 GMT. |

### Release tests

- First load in a private window, offline replay after download, refresh mid-mission, back, reset, direct link, rapid assumption changes, missing asset, worker failure and WebGL context loss. None can leave a stale verified label.
- Check one excluded example, one fitting source, one inconclusive case and one malformed record. Test a changed digit, sign, model digest, grid width, swapped axes, zero denominator, duplicated field, floating index, singular covariance, incompatible units and unsupported proof kind. Test an exact zero margin and the valid case one integer unit above it.
- Test both endpoints and interior points for every claimed box. These probes test implementation. The interval proof alone covers the continuum. Check that changing one assumption does not silently change the mask, exposure, scale, foreground, sky or PSF.
- Check the smallest phone width at 360 CSS pixels, keyboard only, zoom at 200%, colour-independent state identity and motion disabled. Keep a plain evidence view accessible without WebGL.
- Scan the proposed public files automatically for absolute home paths, local file URLs and linked private resources. Include source maps, exported records, credits, report excerpts and generated pages. Older research reports contain machine-specific paths. Use portable links in the public copies. Keep the original records intact. Repeat the scan on the built site before upload.
- Inspect the shipped file list. Exclude held-out data, private paths, old source, caches and hidden development artifacts. Run the browser checker on the exact deployed files. Report separate download, parse, digest and arithmetic times. Record hardware and browser. Never publish a timing target as a measurement.
- Let one person unfamiliar with the project try the opening without narration. Ask them which assumption changed, why the result changed and what still remains unknown. Record the time and errors. If they cannot answer, simplify the explanation before adding another mission.

## 9. Show the result

### A 150-second film that follows the selected game

Record the winning trial after the owner has played all versions. Use the actual public build. Keep the decisive action in one continuous shot. Captions must remain legible on a phone. Name the closest existing work and give the exact scope of the new contribution.

| Film time | What to show |
|---|---|
| 0–15 s | Start with the player’s first consequential move. Ask the question in one sentence. |
| 15–30 s | Explain who needs an answer. Show one example from prior work and credit it. Refer to the relevant research problem. |
| 30–75 s | Play one complete short round. Show a mistake, a second attempt and the consequence. Keep the player’s input visible. |
| 75–105 s | Let a viewer predict the outcome before the final action. Open the evidence on the same view. Show the limiting measurement or the failed inequality. |
| 105–125 s | Show the real kickoff phrase, the decision it changed and a result first calculated at the event. Quantify the new work. |
| 125–140 s | Download a record. Verify it in a fresh session. Change a digit and show that the check fails. Explain the scope of the check. |
| 140–150 s | State the most important remaining uncertainty. Show the release revision, origins, AI tools and credits. |

### Choose the demonstration after play

| Trial | Moment to film | State the limit aloud |
|---|---|---|
| A | One border changes a proof of impossibility into a working scene. Block the three nodes together. | The original mask limits the conclusion. Check a wider field before calling the reconstruction persuasive. |
| B | Predict the possible extra image. Spend an exposure and compare it with the public observation. Then let another reconstruction try. | A failed scene rules out that scene. An exclusion of a whole model needs a separate inequality. |
| C | Launch once. Watch the two arrivals. Change the source and synchronize both gates on the next attempt. | The timing is simulated. Open the real lens image and its measurements separately. |
| D | Give the observer one sharp measurement. Reveal the two different skies that gave the same coarse measurement. | The training pair is simulated. Show which real reconstructions pass intervals and explain that their pixels can differ. |
| E | Select a shell. Show how the minimum required mass crosses the budget. Zoom out to the full interval cover. | The proof depends on the specified model for matter and excludes a mathematical class of stars. |
| F | Squeeze the two images together and steer them through the last pair of shutters. | The local fold rule is a simulation. Its coordinate scale does not measure an actual galaxy. |

For a lens trial, credit [PyAutoLens](https://pyautolens.readthedocs.io/en/latest/), [Caustica](https://cianmroche.github.io/assets/caustica/) and the relevant lens studies. For a stellar trial, credit [Bedaque and Steiner](https://arxiv.org/abs/1408.5116) and the input table. Credit prior work on delayed images if the timing game is selected. Keep visual analogies separate from measured results.

### What earns a public release

A judge can finish the selected game from a cold start, explain the decisive action, find a scientific witness, download it and reproduce the decision. The judge can also break the witness and see the checker detect the error. One measured event result and one documented remaining uncertainty appear beside the credits. The submission links work without the developer’s accounts.

Measure the time to the first correct explanation. Measure how many test users can identify the changed assumption and distinguish a possible source from the true source. Report the sample size. A small usability check can guide the interface. It cannot establish scientific adoption.

### Recovery order

1. **Weak graphics.** Use two fixed views, a moving frame and the real source and detector maps. Preserve all decision logic.
2. **Slow reconstruction.** Load a verified projection and fit record. Keep arithmetic live. State when the raw reconstruction runs separately.
3. **No new solver result.** Publish an honest unresolved state. Use a new event test of the checker, such as a predeclared set of damaged and intact records. Measure correct decisions, failure reasons and time on two devices.
4. **No permission to distribute the image.** Use original coordinate diagrams and permitted derived numerical records with data links. Mark any simulated image. If the records also lack redistribution permission, use a fresh synthetic scene for the public demonstration and give the scientific result separately with references.
5. **No lens proof available.** Use the two-distance mission. Have the player reverse a distance ordering, check the score by hand and release the bound when the turn moves. Export the values and conditions. Do not display unsupported conclusions from the full calculation.
6. **Blind test incomplete.** Keep it sealed. All game trials work without access.

### From a hackathon result to a research paper

The most serious claims require different follow-up tests. Keep separate research questions and use the game to explain what the mathematics establishes.

| Claim worth testing | What could change the conclusion | Next independent test |
|---|---|---|
| The stellar core must become sufficiently stiff for a prescribed envelope. | Different nuclear inputs, choice of interpolation, rotation or unequal radial and tangential pressure. | Ask a stellar-structure specialist to reproduce the inequalities and numerical covers. Repeat over a family of thermodynamically consistent outer layers. Preserve every counterexample. |
| A small set of additional image measurements can rule out all the smaller-frame reconstructions. | Grid origin, spatial sampling, foreground subtraction, instrument response, error correlation or selection after viewing residuals. | Choose one more unsealed system. Define the score, data mask, model families, calibration and holdout before testing. Repeat across realistic lens parameters. Retain unresolved systems. |
| A bound on a cosmic ruler depends on the measurement response. | Real survey response, variation inside redshift bins, covariance and galaxy selection. | Propagate example expansion histories through simulated surveys. Compare the measured likelihood with each approximate response using the same input catalogue. |

For a research release, preserve a machine-readable separation between exploratory and prospective tests. Archive the software, dependency versions, inputs with redistribution permission, random seeds, calculation records and a permanent identifier. Publish the failed sampling checks beside the repaired fit. Invite an external group to reproduce one result before making a claim of discovery.

A useful opening figure for a lensing paper would show the same measured image three times at a fixed intensity scale. Show the small-field fit, its incorrect prediction outside that field, and the independently checked replacement. Highlight the eleven measurements at their true coordinates. For a stellar paper, show the interval covers and the six stepwise lower bounds. Identify the outer relation in the figure. Use separate figures and papers if the scientific questions differ.

## 10. Research records

The specification is the single build reference. The linked JSON files are earlier research outputs. They contain measurements, mathematical descriptions, numerical witnesses and check results. None supplies a game engine or an executable event checker. For the first six trials, copy only the two files in the [input ledger](pre-hackathon-research/DECLARED_INPUTS.md). Declare any other record separately before use. The research agents used existing Starcream software and new scratch calculations before the event. The first round retains the results and excludes temporary programs. Later rounds include separate research programs for checking the new results. Reproduction of some results requires a new implementation of the recorded method or the disclosed earlier research software.

### First research round

| File | Scope | SHA-256 |
|---|---|---|
| [curvature_ladder_evidence.json](pre-hackathon-research/2026-12-11/curvature_ladder_evidence.json) | Expansion and curvature profiles, sensitivity tests and proof recipe | `bf1950fac23312de2da3e40bf97ecd141f00a54825816a0642f7d76f6d562a9e` |
| [early-energy-offset.json](pre-hackathon-research/2026-12-11/early-energy-offset.json) | Magnitude offset sensitivity of fixed models | `b5cd4196607eefd69d41c18c016da8c08d4715428edb07216dfb5e680b1275fb` |
| [independent-1555-replay.json](pre-hackathon-research/2026-12-11/independent-1555-replay.json) | Separate implementation of all 123 intervals for the sharper bound | `c014753546ca9645e3d74a064fd0a2396851c24a8d862f59440e03d7a6bf31c7` |
| [independent-ladder-review.json](pre-hackathon-research/2026-12-11/independent-ladder-review.json) | Independent numerical cosmology checks | `0a45ba700ce622cabd963f2f9e67a035f8f98efb23b62545fcd0a9a5ab0ead76` |
| [independent-stellar-review.json](pre-hackathon-research/2026-12-11/independent-stellar-review.json) | Two arithmetic grids for the 1.58 bound and a numerical lower check | `2b5088e2fa6baa64086f1aca1cbdc087af67de16add121e32e52581c95b66630` |
| [lensing-cap-stress.json](pre-hackathon-research/2026-12-11/lensing-cap-stress.json) | Wider amplitude range and three unrestricted examples | `d258f8b93a15be80874761c778f57af37f2d71ee743623fd4453befc1d2ae0a2` |
| [lensing-edge-sky.json](pre-hackathon-research/2026-12-11/lensing-edge-sky.json) | Required edge light with a sky floor and no amplitude cap | `f96c51f31dce98ab2fb4750b865c689f71d7f9b252a457d1dd0ad7f3dcf0ed13` |
| [lensing-localization.json](pre-hackathon-research/2026-12-11/lensing-localization.json) | Raw replay, outer border and three-node inequalities | `add96b8ac925c09f6a6c18942c5eb91502618fb31ee6808411ee6fb8bc01e111` |
| [lensing-research.json](pre-hackathon-research/2026-12-11/lensing-research.json) | Core lens observations, projections and solutions | `e90fbb7d50dc5769e8074258db54202ce30d89949b1c4e63ea242961e7d31f3d` |
| [lensing-sky-floor.json](pre-hackathon-research/2026-12-11/lensing-sky-floor.json) | Exclusions with a lower sky limit alone | `7883d5fafc31a7664d1291e62bf651bf459d25ff0d903df45ee1ff1cd07a2664` |
| [ordering-tail-audit.json](pre-hackathon-research/2026-12-11/ordering-tail-audit.json) | Simultaneous simulation checks for 672 cases | `29aa6479c61e003a90ba669026679cd5c9db46169ba6c11591803333f5fdf904` |
| [soft-lower.json](pre-hackathon-research/2026-12-11/soft-lower.json) | Stable stellar example and tidal intervals | `f84604a9c3614e90bd63881dbc7701d6b6f85f8c5cf74dbc37bd1c63788a959a` |
| [soft-upper-1.555.json](pre-hackathon-research/2026-12-11/soft-upper-1.555.json) | Sharper stellar cover and new radial bounds | `05d522a8593d4fc442007b3488c8ba53af1873e16e31ab002be4f05d1f14c394` |
| [soft-upper-1.58.json](pre-hackathon-research/2026-12-11/soft-upper-1.58.json) | First independently reproduced stellar cover | `2be30881be0fe324dece270551430f3ff9197a1f37185876b4b3a29cae3e04d8` |
| [soft-upper-1.61.json](pre-hackathon-research/2026-12-11/soft-upper-1.61.json) | Earlier outer bound | `c3c489bf206f141a0c531f06655166cfba49226ab16592a902094ed69b3ec4ae` |

The first register identifies the exact files from the first round. It supplies no independent timestamp. A check file can refer to an earlier version of a calculation. Match the input digest before applying its conclusions. A scope note in a calculation describes its status when produced. Subsequent reviews have their own records. Independent in this document means a separate derivation or implementation by another AI agent. The calculations share some data, model assumptions and software environments. They have not received external scientific review.

### Independent review and its limits

Gemini 4 Neon through Antigravity and Claude Opus 5.5 checked selected proofs and records. Claude Fable 5.2 provided interim feedback. These were internal AI reviews. The reviewers used different subsets of the data and did not independently regenerate every input. The [audit](pre-hackathon-research/audit/REPORT.md) distinguishes file checks, exact replays and mathematical checks.

- **Optics.** Both reviewers checked the circular, rectangular and inclined profile calculations. The result uses a uniform detector-area mean, a fixed foreground centre and unit-peak coefficients. The alternative sampling and centre checks above are numerical diagnostics. The record preserves the conservative cost for tilted profiles.
- **Missing pixels.** Both reviewers checked the unique minimum sets of three and five for zero source light everywhere. The proofs use fixed direct limits. The nominal three-pixel fit has at least 0.000241147815 of slack. The five-pixel fit under both limits has at least 0.001404162045. A change in the limits can change the count.
- **Compactness.** Both reviewers checked the diffuse mass comparison and the radial argument. The corrected proof controls the entire pressure extension and both radial endpoints. Separate numerical checks cover the denser stars. A numerical replay cannot prove the analytic steps.
- **Timing.** Both reviewers checked the table discrepancy by separate integer calculations. The difference between point weights near 50% can follow from the grid spacing. The discrepancy with `pdf2D_M2M1` persists when the weights can move within their cells. The production cause is unknown.
- **Ruler.** The response tests concern differences of separately optimized scores and a distinct common-response calculation. No survey response was measured. The common-response interval uses a later proof than the initial centred comparison.

In its first review on 12 December, Gemini 4 Neon through Antigravity checked the 38 original file digests and solved all six paper trials. It ran both stellar mass checks, both speed checks and the second cosmology calculation. It reviewed the archived lens calculations and checked arithmetic against the open records. It did not read the raw telescope images. It did not repeat the full 256-bit stellar example or the original observation and simulation pipelines. The review was an internal AI check.

The first review identified an ambiguous foreground coordinate convention, an omitted free-sky test and a distinction between pixel and difference kernels. The specification now gives the foreground equations, two numerical tests and the missing sampling row. It states the signs required for the archived bounds and separates the absolute cosmology scores. The schedule now gives the owner six simple playable trials before detailed production. The original 38 files retain their recorded digests.

In a second review, Gemini checked the [seven-level lens result](#one-fixed-reconstruction-across-several-sampling-grids). It inspected the third-round programs and recomputed all 28 exclusion gaps from the records. It also checked the signed kernel norm, the perturbation costs and the common mixture argument. It checked 37 of the 48 registered file digests. The 11 second-round programs were outside its scope. Gemini used the open kernel file and the archived records. It did not rerun the optical programs or read the science image. It identified [shared calculations](#which-parts-have-a-second-calculation) and a stored input that the fit program accepts without recomputing it.

After that review, Codex ran both seven-level programs locally on the open F277W data. Both output files matched the archived records byte for byte, including the endpoint digests. This confirms that the programs gave the same results again on this machine. A subsequent [independent calculation](#which-parts-have-a-second-calculation) reproduced the seven-level result with separate arithmetic.

In a design review Gemini identified four cases to check in the area calculation. They concern single grid lines, curvature away from these lines, the lens centre in pixel (−1,1) and the distinction between two foreground rules. The area calculation includes separate tests or bounds for each. The softened deflection has unequal off-diagonal derivatives. The proof keeps both.

Gemini also reviewed the independent seven-level reproduction. It did not read the observation files in this review. It identified the upward rounding of statistical radii and the possible inclusion of masked neighbours. The [subsequent audit](#change-several-assumptions-together) used the raw open files to measure both effects. Gemini separately tested the new detector weights and the old scene with the improved interpolation. It checked record arithmetic, rational examples and compiled arithmetic for undefined behaviour. It correctly limited the old scene to the demonstrated smaller rectangle. The [full-range scene](pre-hackathon-research/fourth-round/records/wide/trial1.json) is a later calculation.

For the [dark-centre result](#can-a-dark-centre-produce-any-image), Gemini checked the raw kernel, real lens geometry, finite row order, smooth-source argument and polynomial criterion. It verified six coupled output rows by exact arithmetic and the order of all 101 rows. It did not construct all 10,201 output values. Its theorem check used secondary references. The original theorem statement is linked in section 5. The text now gives the raw normalization, the sample displacement limit and the sign convention for the multiplier.

Gemini reviewed the continuous area calculation, the wider fit and the simultaneous changes. It checked the stored arithmetic and identified assumptions about the fixed core, library functions, compiler checks, the focused patch and the variance estimates. The [real midpoint calculation](#result-for-real-lens-equations) tests the full core range separately. The [record comparison](pre-hackathon-research/fifth-round/records/model-links.json) links the inputs and detector weights. Codex reproduced all ten fifth-round records byte for byte on the research machine. This tests repeatability. The interval integrator is shared.

### Second research round and software declaration

Everything in this register predates the event. These materials are separate from the future game. The research agents used original Starcream methods, the public inputs named in each record and additional pre-event research software. The primary and review implementations are retained to make the newer calculations repeatable. They are **previously written code**. Leave the entire `research-only` directory out of the event repository. Disclose it as the source of the results. If any of it is used at the event, identify the exact files, their roles and the prior work in the public ledger. Declare all extracted scientific inputs too.

The JSON files in `records` hold results, assumptions and review records. Do not describe the replays as independent human review. “Independent” identifies a separate calculation or implementation by another AI agent. Regressions that reuse the same generator are labelled as replays. The pre-event checkers are research scripts for the named records. They do not implement an event web application or a general file import service.

| Scientific record | SHA-256 |
|---|---|
| [independent-extended-review.json](pre-hackathon-research/second-round/records/independent-extended-review.json) | `34c9d584388def6881d4bcab78c5414c6162836fb67adde6c92b4084492318c6` |
| [independent-window-review.json](pre-hackathon-research/second-round/records/independent-window-review.json) | `bb2a6b792ac264767af144741933cdaf4d0ca5e37ae0b3bdaf88a90714d49136` |
| [lensing-common-rays-exact-16.json](pre-hackathon-research/second-round/records/lensing-common-rays-exact-16.json) | `f3abf0b4744f8bb55ef965ebf3d5aa5728f7fbaa50e15cc4fa6882f5c783b463` |
| [lensing-common-rays-four-16.json](pre-hackathon-research/second-round/records/lensing-common-rays-four-16.json) | `144469a9366d2efafbd20ed09a4e663275c7a75720df5d60a94935593cffc917` |
| [lensing-extended-aperture.json](pre-hackathon-research/second-round/records/lensing-extended-aperture.json) | `6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463` |
| [lensing-joint-refit.json](pre-hackathon-research/second-round/records/lensing-joint-refit.json) | `cb0b01be87bd4f258c9fc86c80423b7b2734c5c6d0d777099a409926fd5ba2cf` |
| [lensing-ray-sampling.json](pre-hackathon-research/second-round/records/lensing-ray-sampling.json) | `21c28490ae2e644109fe90d54650452678f0a0d992d8ba113c0dab36177deb57` |
| [speed-review-final.json](pre-hackathon-research/second-round/records/speed-review-final.json) | `0e1f80f6ddf0316201d25a8de752895d7b2b112d59728aa7653b8392d189409d` |
| [stellar-core-1.467.json](pre-hackathon-research/second-round/records/stellar-core-1.467.json) | `09b0beb30d8d1e4a2dd22469742ba39fac5bd3020dea86d2ae58b3435ffb295d` |
| [stellar-independent-review.json](pre-hackathon-research/second-round/records/stellar-independent-review.json) | `f0c74a2fbe910eb3226fde3a8d55ed9e081a793b49b919f7b43be215054254a0` |
| [stellar-speed.json](pre-hackathon-research/second-round/records/stellar-speed.json) | `ea069122b5fbbe8ecd2c817ea1fb9fbd7a3e48d02b5ba6d21581ad6e648ecba0` |
| [transverse-response.json](pre-hackathon-research/second-round/records/transverse-response.json) | `4c866dc8f7600ef0d3f61af35950df60d4297fa5fd0add9f6bdbd43303ef9e09` |

| Pre-event research source | SHA-256 |
|---|---|
| [check_ray_sampling.py](pre-hackathon-research/second-round/research-only/check_ray_sampling.py) | `9404bb3e5c7eb639252316f229ce9cf5069217c4fa0dc3e0f318d2d47c491afd` |
| [referee.py](pre-hackathon-research/second-round/research-only/referee.py) | `107868394be078a26ca2c7f965b3e65f2a5b337ecde95e1c83908b559d9d0bb4` |
| [referee_windows.py](pre-hackathon-research/second-round/research-only/referee_windows.py) | `5fd2fcd0afdef81607c031d4aba37c2b337c4f51c14f42b87a5e79db10a93cd8` |
| [refit_rays.py](pre-hackathon-research/second-round/research-only/refit_rays.py) | `91ba2fa8af3bb9611f7ea97a2f8a771f1c10ca4c1e7b119efd4699d8a9292a63` |
| [replay_common_rays.py](pre-hackathon-research/second-round/research-only/replay_common_rays.py) | `b5b8a4435d9067a64033b2e32413f976401b439718e33127865a604fa5a9d9c0` |
| [replay_extended.py](pre-hackathon-research/second-round/research-only/replay_extended.py) | `484ced3ba9c0c92a017e82f2d78bdb5ba23ef3d09326bec14dc6f5e09c27a5e3` |
| [replay_windows.py](pre-hackathon-research/second-round/research-only/replay_windows.py) | `1afe8ec26d5c00a88a58ce96d0367a52271ed2f22760d25b93b47d365aef3ac2` |
| [review_extended.py](pre-hackathon-research/second-round/research-only/review_extended.py) | `5fb53c6b85eeb3bed29e22bb5955663ed45e9b8b7da13e58bdbbf4a9d1ecc876` |
| [speed_referee.py](pre-hackathon-research/second-round/research-only/speed_referee.py) | `586b399820f085fa46d90d4c45b5b3970f9c834338f85f2489787a0f735aef04` |
| [speed_replay.py](pre-hackathon-research/second-round/research-only/speed_replay.py) | `c22bbd0225e51c9cecc9c9d426370c98d0f3b15e4a1d9f447c2c41b493acca60` |
| [stellar_replay.py](pre-hackathon-research/second-round/research-only/stellar_replay.py) | `b6c809404de401357d1b3fc0e14195e9b004f5199c481c2908ff82cac4f52eeb` |

#### How to repeat the second round

Use the project root as the working directory. The local astronomy environment used Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1 and Astropy 8.0.2. Record the environment when repeating a check. The stellar checks use the Python standard library. Keep assertions enabled. The checkers compare against the original inputs in this research project. They are not event dependencies.

The table gives arguments in order after the script name. Resolve each script relative to `pre-hackathon-research/second-round/research-only` and each result relative to `pre-hackathon-research/second-round/records`. Pass the full paths. Use `python3 -B`. This avoids bytecode writes and lets neighbouring modules load. The full optical checks can take several minutes. They read only the named unsealed F277W inputs and earlier open records. Do not point the tools at a directory containing unlisted targets.

| Script | Arguments in order | What to check |
|---|---|---|
| `stellar_replay.py`, then `referee.py` | `stellar-core-1.467.json`, `starcream/qcd/hebeler.csv` | 38 low and 122 core intervals. The second program uses different integer arithmetic. |
| `speed_replay.py`, then `speed_referee.py` | `stellar-speed.json`, `starcream/qcd/hebeler.csv` | One shared low cover and six core covers. |
| `replay_windows.py` | Project root, `transverse-response.json` | 19 score intervals. Requires the earlier cosmology modules in `experiments/attack_hubble_tension`. |
| `referee_windows.py` | `transverse-response.json`, `datasets/cosmology` | Rebuild the source matrices. Check the 38 pairs of lower and upper examples at high precision. |
| `replay_extended.py` | Project root, `lensing-extended-aperture.json` | Rebuild the measurements, the centre and quarter inequalities, and three sets of prediction intervals. |
| `review_extended.py` | Project root | Independent replay of the five projections and all three sets of fit bounds. |
| `check_ray_sampling.py`, then `refit_rays.py` | Project root, `lensing-extended-aperture.json` | Reproduce the sampling diagnostics and the numerical joint fit. Compare the returned JSON with the two archived results. |
| `replay_common_rays.py` | Project root, then either `lensing-common-rays-exact-16.json` or `lensing-common-rays-four-16.json`. Run once per record. | Verify each of four projections with the same detector weights. Check the four separate changes to the limits. |

The primary window replay uses the older project’s `admit`, `primal`, `likelihood` and `order_fit` modules. The independent window check reads the four tables directly. The second-round sampling programs use the earlier optical replay in the same directory. The [comparison of implementations](#which-parts-have-a-second-calculation) specifies what the third round checks separately. Keep the original records intact for digest validation.

### Third research round and optical checks

The original 38 items remain unchanged. The following records and programs come from the further pre-event investigation of the shared optics. Keep all research programs out of the new project by default. Record the data and prior software used. A digest identifies a file. It does not give the time of creation.

| Scientific record | SHA-256 |
|---|---|
| [expanded-optical-bounds.json](pre-hackathon-research/third-round/records/expanded-optical-bounds.json) | `9ca9cc95db4ab32148629029d5a0c57b76584e307b1a07a638c2a8a2d3cc2b17` |
| [fine-optical-128.json](pre-hackathon-research/third-round/records/fine-optical-128.json) | `48aea29f4ae3f706dc9095331a9e8ef0621e981a1afe54531e28bf3375de5374` |
| [finite-light-128.json](pre-hackathon-research/third-round/records/finite-light-128.json) | `9dc6749526042573f2665f130a6265a71ab72a019efae2f683751e57c480519f` |
| [finite-light-32.json](pre-hackathon-research/third-round/records/finite-light-32.json) | `8688e6cc97d6d88ea8018c7d597c6a4307c8ca699c682ea4d8008e245bfe5c09` |
| [independent-optical-bounds.json](pre-hackathon-research/third-round/records/independent-optical-bounds.json) | `d9be3585ceb69e7cdda9c356e955fbdd7232f1ee62eac0aa27c52141745d9ccc` |

| Pre-event research source | SHA-256 |
|---|---|
| [expanded_optical_bounds.py](pre-hackathon-research/third-round/research-only/expanded_optical_bounds.py) | `9761b075f0863440f156323e16c9ab97683d9da558193d6d4b5e21730f6b494b` |
| [fine_optical_128.py](pre-hackathon-research/third-round/research-only/fine_optical_128.py) | `e6c7779a8aa403f4f1e39cd3a2f5018a71ef1d0f5dfdd26213a77fbfce4502aa` |
| [finite_light.cpp](pre-hackathon-research/third-round/research-only/finite_light.cpp) | `373b1d084ccdfa9f02bf19032cc7ddd108c4c5cb1305bea0d6ea61196c565ca5` |
| [finite_light.py](pre-hackathon-research/third-round/research-only/finite_light.py) | `c9d7b0a356baddc06b76d550ccaf0abcf7cc4263442d9ab07d11d558edea609c` |
| [independent_optical_bounds.py](pre-hackathon-research/third-round/research-only/independent_optical_bounds.py) | `d693a3c6625b7d56f9a7bc0c7aa80c876acdef8182a1891056b1fdbaa26954fa` |

Run the programs from the project root with the same Python astronomy environment and assertions enabled. The files are under `pre-hackathon-research/third-round`. Use the `research-only` directory for source and `records` for archived outputs. Keep the Python and C++ files together. Write any new outputs to a separate temporary directory. Pass the full project root as the first argument.

The programs read the named open image and kernel. They take the detector order and statistical radii from the [larger field record](pre-hackathon-research/second-round/records/lensing-extended-aperture.json). They do not recompute the blank-sky statistics. The fit program also takes `measurements.systematic_floor` from that record. It computes a floating-point estimate for diagnostics only.

**Check the stored systematic limits.** Read each open F277W pixel as an exact binary fraction. Let G be the greatest absolute difference from its four axial neighbours. Compute floor[10⁹ × (2/25 + G/10)] in the stored detector order. A separate local check after the second review matched all 6,680 entries. The greatest fraction used by a fixed shift was 795786793/807729390, about 0.9852146063.

| Program | Further arguments and output |
|---|---|
| `independent_optical_bounds.py` | Supply a new output path. Compare both sets of 797 upper bounds for each of five grids to the independent record. |
| `expanded_optical_bounds.py` | Supply a new output path. Check the pilot and both expanded ranges at five levels. |
| `fine_optical_128.py` | Supply an unused output path. The archived header incorrectly calls it optional. The program requires this argument and compiles C11 in a temporary folder. Check all four ranges at seven levels. |
| `finite_light.py` with `finite_light.cpp` | Supply the maximum grid side. Use 32 for five grids or 128 for seven. Capture standard output as JSON. The driver compiles a temporary C++17 library with Clang. |

Use a compiler with signed 128-bit integers. Keep fused operations disabled to preserve the declared samples. Compare the input and source hashes, boxes, exact bounds, signs of all gaps and the integer endpoint digests. Check the separate floating-point diagnostics with their stated tolerances. A different math library may change the sampled values. Investigate any discrepancy before using a result. No compiler is required by the future browser game.

### Fourth research round and independent reconstruction

The fourth round uses the four named open images, the earlier records and two separate optical programs. The first pair rebuilt the original exclusion and fitting example. The next pair kept the lens parameters common to the rays. The final calculation finds new weights and a new galaxy. Preserve the failed attempts as well as the verified ones. No game or browser program is in this register.

**How to repeat the calculations.** Start in the project root. Use the Python astronomy environment with `-IB`, NumPy, Astropy, SciPy and Clang. The local replay used Python 3.12.13, NumPy 2.5.4, Astropy 8.0.2 and Apple Clang 21.0.0 on Apple Silicon. The driver files specify the flags. Keep assertions enabled in Python and C. Use a C++17 compiler with signed 128-bit integers. Do not enable fast math or fused contraction. Keep each source group in its own directory. The two files named `replay.py` have different purposes.

Run each listed driver with the project root as its first argument, except for the two tests that take no arguments. Use new temporary paths for all outputs. Some fitting programs can overwrite a path. Use the original record names for inputs. When one calculation uses a prior result, compare the file digest first. Numerical optimizers may return other candidates on different machines. The stored candidates can go straight to the checkers.

| Program under `fourth-round/research-only` | Arguments after the project root, in order |
|---|---|
| `exclusion/check.py` | New path for `frozen.json`. |
| `exclusion/compare.py` | Path to `frozen.json`. Save standard output as `comparison.json`. |
| `exclusion/test_fractions.py` and `exclusion/test_shared.py` | Supply no arguments. Save standard output under the matching JSON names. They check 120,736 and 1,372,000 rational cases respectively. |
| `exclusion/shared.py` | New path for `shared_pilot.json`, then `pilot`. Repeat with `shared.json` and `full`. |
| `exclusion/search.py` | New path for `candidates.json`. |
| `exclusion/new_weights.py` | Path to `candidates.json`, then a new path for `new_weights.json`. Repeat with `wide/area_candidates.json` and `wide/area_discrete.json`. |
| `fit/replay.py` | New path for `first.json`, then `--widths 40 45 50 55 60 70 80 100`. Repeat with `audit.json` and `--widths 40 52 53 --sanitize`. |
| `correlated/replay.py` | Use `survey.json` and `--widths 40 80 100 120 140`. Then use `audit.json` and `--widths 40 140 141 --sanitize`. Then use `boundary.json` and `--last 2 --widths 142 150 160 180 200`. |
| `wide/fit.py` | New path for `trial1.json`. The fit uses SciPy with HiGHS. SciPy can issue a warning when it passes the thread options to HiGHS. |
| `wide/wide.py` | Path to `trial1.json`, then a new path for `proof1.json`. A second run with `--sanitize` checks for undefined behaviour. |
| `wide/area_search.py` | Absolute path to the `exclusion` source directory, then a new path for `area_candidates.json`. |
| `wide/foreground_change.py` | Fifth-round `area-wide-refit.json`, fourth-round `wide/proof1.json` and `exclusion/new_weights.json`. Save standard output as `foreground_change.json`. |

The fit search uses a numerical estimate of the area response. The fifth-round check replaces this estimate with intervals. The two programs that compute the wider bounds adapt the same four-corner argument. Their agreement is a consistency check. The raw calibration and the new scene are separate inputs.

| Scientific record | SHA-256 |
|---|---|
| [correlated/audit.json](pre-hackathon-research/fourth-round/records/correlated/audit.json) | `581438b6f680261eb4860174640ccb626f16ab73f851133eba5e9ab83d2416a4` |
| [correlated/boundary.json](pre-hackathon-research/fourth-round/records/correlated/boundary.json) | `ffef1bad92c507b99341eee69a519ff0c770b56d83e382dcdd785664ca1428a2` |
| [correlated/survey.json](pre-hackathon-research/fourth-round/records/correlated/survey.json) | `2d358fa9a4c2e07647392fa4057e8266ba373e9286d1b5614cb51da394c36940` |
| [exclusion/candidates.json](pre-hackathon-research/fourth-round/records/exclusion/candidates.json) | `b3ff01cbb039855046bac8cf6146d710e9bd3039e291264d9c84f86fa93543c5` |
| [exclusion/comparison.json](pre-hackathon-research/fourth-round/records/exclusion/comparison.json) | `ee0682677d9fafcc1b3de9697c6387f71a489759424a8704304e248063938971` |
| [exclusion/frozen.json](pre-hackathon-research/fourth-round/records/exclusion/frozen.json) | `fa91ba458fad9ca2044d32c1bd84c470a964f63c6fa27c2cca30e566e738b003` |
| [exclusion/new_weights.json](pre-hackathon-research/fourth-round/records/exclusion/new_weights.json) | `3f94caf0ac6df8941d5860b9c2b8abfa5684b18b8e00ea80d4e77341440f6e67` |
| [exclusion/shared.json](pre-hackathon-research/fourth-round/records/exclusion/shared.json) | `41d2f4e44d4697defcb108d473dd834d4732b09e37c7b1bbef4dc2a1f73c6808` |
| [exclusion/shared_pilot.json](pre-hackathon-research/fourth-round/records/exclusion/shared_pilot.json) | `03fa63a5c4c41fcb0c4ecd18e489200f3f12d2c30e1c96922b14b32309189aa0` |
| [exclusion/test_fractions.json](pre-hackathon-research/fourth-round/records/exclusion/test_fractions.json) | `089f034f084acb7d77eeea708ad023b02c3048fc4de46eb85ae7e237854833f2` |
| [exclusion/test_shared.json](pre-hackathon-research/fourth-round/records/exclusion/test_shared.json) | `7894e864b003b2e70406b62978818ade8ca5252144587f3fd113a991949e73ff` |
| [fit/audit.json](pre-hackathon-research/fourth-round/records/fit/audit.json) | `0add39294f326c4d0c1cfb158fee5e3b83295803809627bec349c65095d7bd72` |
| [fit/first.json](pre-hackathon-research/fourth-round/records/fit/first.json) | `7dc48c636de6b9411b7a9d436c9e136a327d38e799211397fbb6b0ab44d43318` |
| [wide/area_candidates.json](pre-hackathon-research/fourth-round/records/wide/area_candidates.json) | `428c356542e8a9c3ac8d2629579f2de1a58bce216585ac885e7ac730a4af5f50` |
| [wide/area_discrete.json](pre-hackathon-research/fourth-round/records/wide/area_discrete.json) | `40526aac69c8d197970e84bd48b0cec0784ab5b03fc607f2961ad8d1a4596e3e` |
| [wide/foreground_change.json](pre-hackathon-research/fourth-round/records/wide/foreground_change.json) | `a47b82e842c0dc9616d5533990f83e5962abfe8d850f4f71c1fb1eec713b10d8` |
| [wide/proof1.json](pre-hackathon-research/fourth-round/records/wide/proof1.json) | `360a7759ff18ce74de340ff4fd8bbe636be1fbc14314b003357cfd04f13ad240` |
| [wide/trial1.json](pre-hackathon-research/fourth-round/records/wide/trial1.json) | `43a54b0ceb5cbb7b78f5bc6d1a0a7b4f6daa252b061114240d76d833c35ef33d` |

| Pre-event research source | SHA-256 |
|---|---|
| [correlated/optic.cc](pre-hackathon-research/fourth-round/research-only/correlated/optic.cc) | `c51aabe857ed9a5e35b8714c90d57872dbe449f0696578a426fe57a5f03db1d7` |
| [correlated/replay.py](pre-hackathon-research/fourth-round/research-only/correlated/replay.py) | `471f343607b8d75fc45fcab92937966cd3026afad0623f328f615ab72979b92c` |
| [exclusion/check.py](pre-hackathon-research/fourth-round/research-only/exclusion/check.py) | `f752d07d4719f2bdf3fb366cd09fa3775bfc3e90c245c2765714e711386e9de7` |
| [exclusion/columns.c](pre-hackathon-research/fourth-round/research-only/exclusion/columns.c) | `27b32883f03d77772c3a38991c51f5f74b5a8413ba139a60b43a017e9b6fd985` |
| [exclusion/compare.py](pre-hackathon-research/fourth-round/research-only/exclusion/compare.py) | `8ca796e011509f0a56d27709b18d4a66683a23d1b3fba62466f3b284c4078527` |
| [exclusion/new_weights.py](pre-hackathon-research/fourth-round/research-only/exclusion/new_weights.py) | `33d0d5f074c6411b6f385e3d7e90bd93e82116290da2838c2f13a9b9e1a57e02` |
| [exclusion/search.py](pre-hackathon-research/fourth-round/research-only/exclusion/search.py) | `acaf9a2426636dda1dedb836770e4758ac8529a6d035653f3278871d693acc57` |
| [exclusion/shared.c](pre-hackathon-research/fourth-round/research-only/exclusion/shared.c) | `0ebdd71cffae8d59e1b4b2fc73a4db36638d81d48eb509072e4d2d951a809651` |
| [exclusion/shared.py](pre-hackathon-research/fourth-round/research-only/exclusion/shared.py) | `b09978ed9ae86389b81d52f3d423261f043ee529222316748b6b0f632e0e4200` |
| [exclusion/test_fractions.py](pre-hackathon-research/fourth-round/research-only/exclusion/test_fractions.py) | `b2bb3c18cf3b6d76f127baea671a91c69a5a3807d5eea5b327441d8a9a98c5f1` |
| [exclusion/test_shared.py](pre-hackathon-research/fourth-round/research-only/exclusion/test_shared.py) | `ae9e4d966f0d33f6faddb3fce6331bef0f73461177cd842e2c484d44178988fe` |
| [fit/optic.cc](pre-hackathon-research/fourth-round/research-only/fit/optic.cc) | `0be4b41605f3a5a674188b1b89ce70a2c84652287ed6f22a76c6a8eeefd1150d` |
| [fit/replay.py](pre-hackathon-research/fourth-round/research-only/fit/replay.py) | `f05f1abcc10d37666d1d08a91a3917ef7d7d1272eabcabc91698da801c94de5f` |
| [wide/area_search.py](pre-hackathon-research/fourth-round/research-only/wide/area_search.py) | `5eac197ab04b5d04cc7becb43194d365002b018ed04e4afb54baa064cecd73db` |
| [wide/fit.py](pre-hackathon-research/fourth-round/research-only/wide/fit.py) | `d3ea778124f9f410a7952c9add925fdea877e9d5e518002f84ce1a1f72d35aa2` |
| [wide/foreground_change.py](pre-hackathon-research/fourth-round/research-only/wide/foreground_change.py) | `23299148bfd42dab0c2e53f0bfab5269be1563630a2cbc96197fd171774913ad` |
| [wide/numerics.cc](pre-hackathon-research/fourth-round/research-only/wide/numerics.cc) | `a54c2394c64d722c4a96257221438b4fbed2f942c40c63fb5fd3f0defc5b7b1d` |
| [wide/wide.cc](pre-hackathon-research/fourth-round/research-only/wide/wide.cc) | `9fd6b93029c76225884d03f3cb710b897c0b0a273e2f27c3cf3101fb1f1962cb` |
| [wide/wide.py](pre-hackathon-research/fourth-round/research-only/wide/wide.py) | `275fd0ef22d3237d1a650bf3403baba6827b780e992afa6acb27980c591b9f87` |

### Fifth research round and pixel integrals

Use the Python astronomy environment with `-IB` and the same compiler settings as the fourth round. Keep the C++ files beside the Python drivers. The drivers compile in a temporary directory. The first argument is the absolute project root. The paths below refer to the new temporary outputs or the verified archived inputs. Each output needs a new path.

| Program | Remaining arguments |
|---|---|
| `continuous_area.py` | Use `near` and the output path for `area-near.json`. Repeat with `archive` and `area-archive.json`. |
| `continuous_area.py` in wide mode | Use `wide`, the output path for `area-wide.json` and fourth-round `exclusion/new_weights.json`. For `area-wide-refit.json` append fourth-round `wide/trial1.json` to the arguments. |
| Fine area check | Apply `area-focus.patch` with `patch -p0` to a temporary copy of `continuous_area.py` beside the same C++ file. Supply `wide`, a new path for `area-focus-fine.json`, fourth-round `wide/area_discrete.json` and `wide/trial1.json`. |
| `check_area_bounds.py` | New output path followed by the five area records in this order. Use near, archive, wide, wide-refit, focus-fine. This checks 722,304 row comparisons and 153,024 column comparisons. |
| `midpoint_area.py` | Supply `area-near.json` then a new path for `midpoint-near.json`. Repeat with `area-wide-refit.json` and `midpoint-wide-refit.json`. These use the real lens functions enclosed by intervals. |
| `midpoint_dual.py` | Supply `area-wide-refit.json`, `area-focus-fine.json` and a new path for `midpoint-dual.json`. |
| `boundary_audit.py` | New path for `boundary-audit.json`. This also uses the archived fourth-round transfer and the raw open observation, noise and mask. |
| `model_links.py` | New path for `model-links.json`. This uses the archived area, midpoint, audit and input files. Verify the other outputs against their archives first. |

Keep assertions active in Python and C++. Do not define `NDEBUG`. Use `-ffp-contract=off -fno-fast-math`. The outward reserve at zero must stay positive. Reject nonfinite bounds, invalid denominators, incomplete subdivision counts or a failed assertion. The inverse-function and exponential bounds for the real equations do not assume the accuracy of the host transcendental library. The additional set of legacy foreground values can differ between hosts. The earlier fixed-core binary64 result also uses a numerical reserve of 2⁻³³ in its fit. It has no general proof for every library.

The comparison checks 55 references to input digests. It reconstructs the patched source in memory. It selects the fine entry by its half-widths. It rebuilds the eight detector budgets, including both old and new weights. No altered systematic limit occurs in the folded support of these weights. The two wide area calculations use different scenes. Their partitions give different central enclosures for 57 source columns per projection. All corresponding pairs overlap. A comparison of summary values requires the optical programs to regenerate the midpoint row bounds. The midpoint files store digests of those rows.

The integer replay checks successful and failed inequalities. A different implementation of the integral itself would be a further test. The smaller nested grid is padded with zero coefficients in the 30-node frame for each fit. This preserves the positions of its nodes.

| Scientific record | SHA-256 |
|---|---|
| [area-archive.json](pre-hackathon-research/fifth-round/records/area-archive.json) | `d243ac4d429635421b8d23fb306dfc77be45f30af984f370c07ee197a2932aa1` |
| [area-focus-fine.json](pre-hackathon-research/fifth-round/records/area-focus-fine.json) | `8b2248fbfd70a6f67001d20778cc97aed3663d57a34181db42b8afcc2501145d` |
| [area-integer-replay.json](pre-hackathon-research/fifth-round/records/area-integer-replay.json) | `2617c28cb462be61487201d18b54032efdf125d887319cf8b3bcbc2cbc3b19ae` |
| [area-near.json](pre-hackathon-research/fifth-round/records/area-near.json) | `6c47fa543d5b7adc539f7c66589ac5f963a15e0288d9d639892a40b3ac33629b` |
| [area-wide-refit.json](pre-hackathon-research/fifth-round/records/area-wide-refit.json) | `24a687e17203598deae0c3dfa1934a3f160babe739733be80cdbe18ed52b08b7` |
| [area-wide.json](pre-hackathon-research/fifth-round/records/area-wide.json) | `727180b23e27dbb2e1fc1483cf6828d223465e75fab05dbd024ea0b83b79c619` |
| [boundary-audit.json](pre-hackathon-research/fifth-round/records/boundary-audit.json) | `bfac4bb3c87a99a1629135cb51cf11cc25eff17b672fd6a6d924cc003f0b8e83` |
| [midpoint-dual.json](pre-hackathon-research/fifth-round/records/midpoint-dual.json) | `ee4c98613754e29578c47685951ea7124a8e449313ee5ca0bc9e56ac9d3d29b0` |
| [midpoint-near.json](pre-hackathon-research/fifth-round/records/midpoint-near.json) | `bd30edd3a5df1d66d61cac40367757aa7afe9d633842a4778fe90e1fbc7e0cf5` |
| [midpoint-wide-refit.json](pre-hackathon-research/fifth-round/records/midpoint-wide-refit.json) | `ec6239e2c91458403d481897e0df8d9b9f067e37e8e1a75827ecbce47d370f98` |
| [model-links.json](pre-hackathon-research/fifth-round/records/model-links.json) | `f9c3e194578a252501ff177714a1531646c4bf24273b88a9bb4975b4cdba1950` |

| Pre-event research source | SHA-256 |
|---|---|
| [area-focus.patch](pre-hackathon-research/fifth-round/research-only/area-focus.patch) | `69a89ab83accc9b60af08dfb40f0e6ed9efd91f35896956ddfa08051859252b3` |
| [boundary_audit.py](pre-hackathon-research/fifth-round/research-only/boundary_audit.py) | `a278a775d229eb9b2211e793ea546f936ce091600479386dda36808a7192fa3b` |
| [check_area_bounds.py](pre-hackathon-research/fifth-round/research-only/check_area_bounds.py) | `c9a0eb17d5480f96b6f9b9b94807981ead521d374c34581590134149c84d904c` |
| [continuous_area.cpp](pre-hackathon-research/fifth-round/research-only/continuous_area.cpp) | `c6a78a1b4f155e92fbd83e13fe6d78642e3a96454a9121a277ad8c18e2e865ba` |
| [continuous_area.py](pre-hackathon-research/fifth-round/research-only/continuous_area.py) | `bd462f721278edf6e4be1ace5268b95088ff73dea15a0ae4a7f900f341fb4081` |
| [midpoint_area.cpp](pre-hackathon-research/fifth-round/research-only/midpoint_area.cpp) | `680a3a06312f1cb133f8e726217e7ada4ea460a0eac2c9c8aaaf26afc7f49c83` |
| [midpoint_area.py](pre-hackathon-research/fifth-round/research-only/midpoint_area.py) | `25a04e64381a18a98889178641a37c1fa416f3df68921cf649212395a3e5f26c` |
| [midpoint_dual.cpp](pre-hackathon-research/fifth-round/research-only/midpoint_dual.cpp) | `388ff1798d157f33d50dafb953aef432a6eb8d8937cc5c27945c152f0af28cb6` |
| [midpoint_dual.py](pre-hackathon-research/fifth-round/research-only/midpoint_dual.py) | `c91cd8ca5d3a05188a6e16917e57e3397090d1210eb95026771826717363dc8b` |
| [model_links.py](pre-hackathon-research/fifth-round/research-only/model_links.py) | `7d07fb4081b0d81adcce010f6eff304585c5191b3ee84cee6a053ed2af1fe200` |

### Sixth research round and the unrestricted source

Run [replay_sources.py](pre-hackathon-research/sixth-round/research-only/replay_sources.py) with the project root and `-IB` in the astronomy Python environment. The program stages the inputs in a temporary folder. It compares all nine results byte for byte. This replay passed. It reads the four open files and the earlier radii. The proposal weights are scientific inputs.

Run [check_leading.py](pre-hackathon-research/sixth-round/research-only/check_leading.py) with the same arguments. Compare standard output with `leading.json`. This second pass starts at every input instead of every output. It checks both directions of the convolution, the exposed layers, the swept sets, the geometry of the small patch and the foreground bound. It uses the same depths and coefficient functions as the original proof.

| Scientific record | SHA-256 |
|---|---|
| [direct.json](pre-hackathon-research/sixth-round/records/direct.json) | `0500b7ad730284c4e87cb75fb1f0bbc7d8410ce18948d76b2da568769cbff8f1` |
| [disjoint-weights.json](pre-hackathon-research/sixth-round/records/disjoint-weights.json) | `ec1d5c51ce102facdff855f91c532ab68a741619fa254069ba4db370cbb682c6` |
| [disjoint.json](pre-hackathon-research/sixth-round/records/disjoint.json) | `985309ba3971a1e4f3faa1190a73f9d1e567b45914ecf812e0a21a960fe6a3f4` |
| [leading.json](pre-hackathon-research/sixth-round/records/leading.json) | `57deff45c2895a6dfed08fa52caa1ad1255a0d36dbce40ad95f1e23b5565b652` |
| [localization.json](pre-hackathon-research/sixth-round/records/localization.json) | `5162585936b07394fb02255c5dfb6d42a2967cc3ac72faba54ea7c9fe989adba` |
| [measurement-weights.json](pre-hackathon-research/sixth-round/records/measurement-weights.json) | `2bc3a4b21501cab30d0d31d83851a211f699c05c53b77ed5d73dab9c1cb9b662` |
| [measurement.json](pre-hackathon-research/sixth-round/records/measurement.json) | `e7a2d339b686639f5a391754527d2c9c3b606ae04ee046859e1531b90f3d1a07` |
| [mixtures.json](pre-hackathon-research/sixth-round/records/mixtures.json) | `2f10e7bb6879f9604a2af8b57f7804ccbc2f245275cd43c449331b42118842a4` |
| [oblique.json](pre-hackathon-research/sixth-round/records/oblique.json) | `fde001943d20c6c341c107addfa3f03eb4dd730fbdbc953cef6753bb8cd8aa4d` |
| [order.json](pre-hackathon-research/sixth-round/records/order.json) | `9248e31904462cc2457826c4fc6e6b9854690036713d4a66653e2bacef4722a6` |
| [projections.json](pre-hackathon-research/sixth-round/records/projections.json) | `8255b6b43da256f875919e1674eb2b5ad8d1fae70fcce7ace65f33629e39abe6` |
| [relocate.json](pre-hackathon-research/sixth-round/records/relocate.json) | `57dc263510764bf86b4a84dd723a7e640169e28f9a4cfc56ab515cc1261e5d96` |
| [signed_rows.json](pre-hackathon-research/sixth-round/records/signed_rows.json) | `2d504cb4274207a60e0f37845d47d57347f02690c34a9f18029583689365b316` |

| Pre-event research source | SHA-256 |
|---|---|
| [check_leading.py](pre-hackathon-research/sixth-round/research-only/check_leading.py) | `e755a741969dc4c990732e183b721f2f728903232b4b4be058c4075dc03bb6eb` |
| [direct.py](pre-hackathon-research/sixth-round/research-only/direct.py) | `8863f3f684caddf5d37d4962d0a36368948a07bc9755dc8a866a42def782f41b` |
| [disjoint.py](pre-hackathon-research/sixth-round/research-only/disjoint.py) | `ae31e94627c80d3e89e3b252715cd9f3a3b7c35a62fc7f588ed083ab6b5e3c0a` |
| [localization.py](pre-hackathon-research/sixth-round/research-only/localization.py) | `97f4205d00c42156eb07bdd68ea6b87ab10524fbe4fe69bf3dd307e4ef00d78f` |
| [measurement.py](pre-hackathon-research/sixth-round/research-only/measurement.py) | `13934141f6d351ce3b76df42c956fc8594416b547a8c3e01f7688ddaaeb09eca` |
| [mixtures.py](pre-hackathon-research/sixth-round/research-only/mixtures.py) | `5de54990827ae9a207bfca2d93aeb037e7615585119fe8081c3e0b2bc82177ca` |
| [oblique.py](pre-hackathon-research/sixth-round/research-only/oblique.py) | `e8d35215177eeccb5794ee8e8fac894a9ff41bb70c8286057d87bcbf1b708438` |
| [order.py](pre-hackathon-research/sixth-round/research-only/order.py) | `1723e49ead4f40a619e79bf7572be96000b129464e7ff3d01b6d6224371aef7e` |
| [relocate.py](pre-hackathon-research/sixth-round/research-only/relocate.py) | `abb06df635b2a4fc62ccfa5b30b84b1c7c4e9b42e777badcc4d84b90ed1255a6` |
| [replay_sources.py](pre-hackathon-research/sixth-round/research-only/replay_sources.py) | `e993b4e2d50cb6c31e9d56fff69d526b3a3c8fa821bec7a6af513ccba06f711e` |
| [signed_rows.py](pre-hackathon-research/sixth-round/research-only/signed_rows.py) | `1dd24bf2772e2be66f4f18d58cba03bdb2d0c28cff72e69f2dce1048bf5c1c21` |

### Seventh research round and stellar pressure limits

The [stellar proof](pre-hackathon-research/seventh-round/records/notes/proof.md), [single pressure calculation](pre-hackathon-research/seventh-round/records/notes/pressure-proof.md), [variable outer calculation](pre-hackathon-research/seventh-round/records/notes/outer-proof.md) and [lower example](pre-hackathon-research/seventh-round/records/notes/lower-scope.md) give the mathematical details. The tables below preserve the original names and digests. In `band-manifest.json` find each file by its name in the record, notes or research source folder. Names such as `test_1.65_2.07_.337` are truncated search labels. Use the exact mass in the parameters.

Use Python with `-IB` and keep assertions enabled. Pass the absolute project root as the first argument to each checker. Use absolute paths to the records. The following table gives the remaining arguments. A comma between records in the first four rows denotes separate runs.

| Program | Further arguments | Expected evidence |
|---|---|---|
| `check.py` | `primary.json`, `speed.json` | Three pressure tests and eight sound-speed tests |
| `tail_check.py` | `tail.json`, `tail2.json` | Six intervals for the matching density |
| `pressure_check.py` | `pressure.json` | Two individual pressure limits |
| `outer_check.py` | `outer.json` | Three ranges with variable outer layers |
| `independent.py` | `primary.json speed.json tail.json tail2.json` together | Standard output matches `independent.json` |
| `independent.py` | `pressure.json` | Standard output matches `pressure-independent.json` |
| `outer_independent.py` | `outer.json` | Standard output matches `outer-independent.json` |
| `lower_scope.py` | None | Standard output matches `lower-scope.json` |
| `scale_check.py` | New directory name that does not yet exist | Four records with the prefix `scaled-` |
| `scale_pressure.py` | New file named `scaled-pressure.json` in an existing folder | Two pressure tests at the reduced mass scale |

Repeat the first two rows and the first `independent.py` run on the four scaled records. Compare the latter output with `scaled-confirmation.json`. Run `pressure_check.py` and `independent.py` separately on `scaled-pressure.json`. Compare the second output with `scaled-pressure-confirmation.json`. The 24-place and 34-place programs use the same argument and partitions. A second implementation can detect arithmetic errors. A common modelling error could survive both.

The `generation` folder holds earlier search scripts for provenance. Some generate files in their current directory. They are unnecessary for proof replay. Keep them separate from the checkers and the event code. The proof reads the archived interval endpoints and verifies their coverage.

| Scientific record | SHA-256 |
|---|---|
| [independent.json](pre-hackathon-research/seventh-round/records/independent.json) | `661215a20724eea61d6706fc36311024ceeb78747e08eae851cbc66ea6595b7a` |
| [lower-scope.json](pre-hackathon-research/seventh-round/records/lower-scope.json) | `c4e74f84054e5d7cfd61fd9f2d5956710c03fc8739438840941974eff17d88fb` |
| [notes/band-manifest.json](pre-hackathon-research/seventh-round/records/notes/band-manifest.json) | `0cd63c645dd402f1f260fa87ec5c06f2ab37e33521d72f6ef3e3d1d881d97bf2` |
| [notes/lower-scope.md](pre-hackathon-research/seventh-round/records/notes/lower-scope.md) | `ee9ea1b56e52f57baf269710ef86b5aca619a829d4f71be2ce49e3cf089066b4` |
| [notes/outer-proof.md](pre-hackathon-research/seventh-round/records/notes/outer-proof.md) | `c41d5425e191d735d2e240e4fa4fe41813a8cb30057b48b557ff0773f3bc530c` |
| [notes/pressure-proof.md](pre-hackathon-research/seventh-round/records/notes/pressure-proof.md) | `57bd2a5d2cbb52e2d8ee96c771a0e318dded39062389854edaf1d032858f356e` |
| [notes/proof.md](pre-hackathon-research/seventh-round/records/notes/proof.md) | `f6e05d52af044bd4b2bd8a4f30c2fc2e72f41942b818a705ff286f9c0ebacf8a` |
| [outer-independent.json](pre-hackathon-research/seventh-round/records/outer-independent.json) | `824a9bfe90d02115f269ff9dea4fca7801950e7c7e4a373344bf02dabcb66a2f` |
| [outer.json](pre-hackathon-research/seventh-round/records/outer.json) | `720d21dbf731a31564739406639367b018c74d663228394bdd49860810fdc8d8` |
| [pressure-independent.json](pre-hackathon-research/seventh-round/records/pressure-independent.json) | `406952b1a7d98bbbbf20e53e3da789c5612257afb24030bd5232326395453cd7` |
| [pressure.json](pre-hackathon-research/seventh-round/records/pressure.json) | `350ad44b7ef1fbfd4874d451e1b88219769088d22991218db2ab95d310a926be` |
| [primary.json](pre-hackathon-research/seventh-round/records/primary.json) | `a0f00afe30bb82f4a29187c3e9ff287134bf001e995b9b67aa0d0857117f4359` |
| [scaled-confirmation.json](pre-hackathon-research/seventh-round/records/scaled-confirmation.json) | `5cf4cd41dc51076f61e4382fc2ac931c4a260a115dbf2d0f87d58c1f2f698b74` |
| [scaled-pressure-confirmation.json](pre-hackathon-research/seventh-round/records/scaled-pressure-confirmation.json) | `9563d48dea121f553e913d998ca6004cf7961bcf591d04863ece359fca897d6e` |
| [scaled-pressure.json](pre-hackathon-research/seventh-round/records/scaled-pressure.json) | `2216279cd24b95a8cc5761a1351e00fb508dfc9d42f164a75d41d5dd044d51ce` |
| [scaled-primary.json](pre-hackathon-research/seventh-round/records/scaled-primary.json) | `0bd9ded94dbcc2bb55cce7fdcce8b3ebd00c5a3bae2b494dd945aefdf5363548` |
| [scaled-speed.json](pre-hackathon-research/seventh-round/records/scaled-speed.json) | `a070cff2f71baf387789288f1d4b1df9c6a6b4814acbc24b191724f44e03567b` |
| [scaled-tail.json](pre-hackathon-research/seventh-round/records/scaled-tail.json) | `ec93e776fbb20ae96d33aa8aaa00650a1052b1b811b899d0dd2b61ad538b6a2f` |
| [scaled-tail2.json](pre-hackathon-research/seventh-round/records/scaled-tail2.json) | `6aa71f97fd520285a48f459acc9eec059310a9a708204e732b853418ab0c2138` |
| [speed.json](pre-hackathon-research/seventh-round/records/speed.json) | `03ac42dc1fe767cfabfb0628bd4cae0e6b9cc73c0e823315c735839cb03dead6` |
| [tail.json](pre-hackathon-research/seventh-round/records/tail.json) | `f16703c91fe8dfee5910676b7f998abfbe447a9c0c428d75e29075b2a7e037c0` |
| [tail2.json](pre-hackathon-research/seventh-round/records/tail2.json) | `b460e9c03b13f2cf0b533b2cd1a3a57ee92458aa5c796f6bd3613788d75cc7a3` |

| Pre-event research source | SHA-256 |
|---|---|
| [check.py](pre-hackathon-research/seventh-round/research-only/check.py) | `eb9764c54e752b7b32814da6e918fd8ba997afda689d840f3f2da4e014a51b75` |
| [generation/band_check.py](pre-hackathon-research/seventh-round/research-only/generation/band_check.py) | `ab26bf6ce3dd2e8d746e99b69390eb1ae398218e4f448ea68a27d08cb163b55d` |
| [generation/finalize.py](pre-hackathon-research/seventh-round/research-only/generation/finalize.py) | `7d5e7409ee9652da8fc976657cc8c6580ae7895d7ee9bd78eca5c60b7f043939` |
| [generation/generate.py](pre-hackathon-research/seventh-round/research-only/generation/generate.py) | `57efc16da88fb77e1bca792cc236eb2ebcef69bc8a1e4901e02a6cc56d79f84d` |
| [generation/mass_general.py](pre-hackathon-research/seventh-round/research-only/generation/mass_general.py) | `e29c5fd80b10d92e538c96f3f4746f2f440b534d4f35c1798e90105933bd344b` |
| [generation/outer_assemble.py](pre-hackathon-research/seventh-round/research-only/generation/outer_assemble.py) | `748cac45ddb20f335ce37bb6c377dff9165d4d65caf75134529c9488220c0cfe` |
| [generation/outer_case.py](pre-hackathon-research/seventh-round/research-only/generation/outer_case.py) | `5ac399bc67d1d9e49ea0a79ce2c7ec43c67c57ad41fe30b42d4d4d411ae560be` |
| [generation/outer_gen.py](pre-hackathon-research/seventh-round/research-only/generation/outer_gen.py) | `5517b184e8c42c71b2c359dd5f5bbccada7ebb3c96e50139f9cb5ac8b6c0270b` |
| [generation/outer_probe.py](pre-hackathon-research/seventh-round/research-only/generation/outer_probe.py) | `4e7000eda8dcf301bccccdf813c8579c53c90154a309187b70d5c2b49ceb4b87` |
| [generation/package_outer.py](pre-hackathon-research/seventh-round/research-only/generation/package_outer.py) | `e6e5e67c8e06f8511e2854d32e4793f6678783b09781888c21366442dad18602` |
| [generation/pbatch.py](pre-hackathon-research/seventh-round/research-only/generation/pbatch.py) | `bfdd34f7c90918e743b366f905ea2b02cf85bdcc9f8b3359794dfc50f3cb0447` |
| [generation/pgen.py](pre-hackathon-research/seventh-round/research-only/generation/pgen.py) | `7f7a55c66b819ab26a6291a295aea6ef10350e8c421c8dad8b258dc93cea0033` |
| [generation/secondary.py](pre-hackathon-research/seventh-round/research-only/generation/secondary.py) | `72afa9bf3b96f39fcdecaa4608072588c1946930d642af216231f1e4d2791cb8` |
| [generation/tail_gen.py](pre-hackathon-research/seventh-round/research-only/generation/tail_gen.py) | `e03e34a582b7d541b5395ecdfd55b683a3046c70c72ac1c8b3d9f13024b6d53d` |
| [generation/testsuite.py](pre-hackathon-research/seventh-round/research-only/generation/testsuite.py) | `7e8ab509205d60cf8c549d7cba0c7cd7886854514e819ae859944a1ddb4d2a26` |
| [independent.py](pre-hackathon-research/seventh-round/research-only/independent.py) | `bde9c39a7568fdc8107173d858a910c506b054bf5695055e26a56676f24ff3c1` |
| [lower_scope.py](pre-hackathon-research/seventh-round/research-only/lower_scope.py) | `7425a8db87ccc9a108ccd3a0bef9295c90ad5c8fdbc3211239de5dbd3951ea2f` |
| [outer_check.py](pre-hackathon-research/seventh-round/research-only/outer_check.py) | `3a4bf4ba15d0096a63705b87068c9ceaa502efac17ee54862e6a6f8ab083e5c6` |
| [outer_independent.py](pre-hackathon-research/seventh-round/research-only/outer_independent.py) | `2942230343dd179c8b2fb513c1bbdce1624dd85bf07280dca5b055fe1c458c93` |
| [pressure_check.py](pre-hackathon-research/seventh-round/research-only/pressure_check.py) | `cdd28a7445dad10d9d55ed11b226566451bfcb5fe58cbd1e231cbde6902af5c5` |
| [scale_check.py](pre-hackathon-research/seventh-round/research-only/scale_check.py) | `4ca3b5809d85f8cdcd2acbff0929113118184901826b88a4f89677743c79d452` |
| [scale_pressure.py](pre-hackathon-research/seventh-round/research-only/scale_pressure.py) | `7b2dcd3609504974c9200de145ecf706a1cd399d03d4de7c88115176a80a11a0` |
| [tail_check.py](pre-hackathon-research/seventh-round/research-only/tail_check.py) | `c614fe37b1270933957c42073cbe526ec6d3132cab8454789bf5dda5e4f80d51` |

### Eighth research round and grid displacement

Use the same Python environment, compiler and flags as the fifth round. Keep the eighth-round source files together. The programs use the fifth-round interval sources by their project paths. Run in one new temporary directory. Pass the absolute project root first. Use the following remaining arguments in order. Keep the filenames unchanged for digest comparisons. SciPy and HiGHS propose the search results. The proofs use the archived integer coefficients and separate optical bounds.

| Program | Remaining arguments |
|---|---|
| `search_half.py` | `half-duals.json` |
| `half_proof.py` | `half-duals.json half-area.json --factor 2` |
| `outer_lattice.py` | `half-area.json outer-area.json` |
| `fit_reduced.py` | `test-0.50-64-2000.json --systematic 0.50 --cap 64 --widths 2000 2000 --dilate 1` |
| `reduced_proof.py` | `test-0.50-64-2000.json positive-50-64.json --widths 500 500 --factor 2` |
| `catalogue_search.py` | `catalogue-base.json --axis 64` |
| `catalogue_search.py` | `catalogue-scan.json --scan --axis 12` |
| `catalogue_search.py` | `catalogue-shift.json --axis 64 --origin -2 0` |
| `catalogue_check.py` | `catalogue-base.json catalogue-base-proof.json --factor 1` |
| `catalogue_check.py` | `catalogue-shift.json catalogue-shift-proof.json --factor 1` |
| `catalogue_verify.py` | `catalogue-replay.json catalogue-base-proof.json catalogue-shift-proof.json` |

The last program repeats the detector arithmetic with fractions and reads the stored optical intervals. For each fit, indices 0 to 899 use a 30 × 30 frame. The 24-node square occupies rows and columns 3 through 26. Indices 900 to 912 refer to the foreground. Index 913 is the sky. The research rerun reproduced the eleven records byte for byte. The optimizer forwarded its thread settings to HiGHS with a warning. Neither exclusion depends on an optimizer status.

| Scientific record | SHA-256 |
|---|---|
| [catalogue-base-proof.json](pre-hackathon-research/eighth-round/records/catalogue-base-proof.json) | `242ab46caceb461ed087f78d61535f259bc2abd6602fd971a1262e74ee558050` |
| [catalogue-base.json](pre-hackathon-research/eighth-round/records/catalogue-base.json) | `5f1686292b59e4f25f0bf96112f3ad4b12aaa9db300d061c87d2852c1d9c7ca4` |
| [catalogue-replay.json](pre-hackathon-research/eighth-round/records/catalogue-replay.json) | `f4a4f30f648fad86728f212068b1baed4fbf893f6ac7ec1a46d3b7c3a4c8f5a8` |
| [catalogue-scan.json](pre-hackathon-research/eighth-round/records/catalogue-scan.json) | `b7298807f953ebf49101b3834ba0dd4a21e01e738a83ed8e255201cb4677752d` |
| [catalogue-shift-proof.json](pre-hackathon-research/eighth-round/records/catalogue-shift-proof.json) | `4694fdd667d9dd39829a086343f293ce413126e358f1c6fb5a11e6197f4ad1da` |
| [catalogue-shift.json](pre-hackathon-research/eighth-round/records/catalogue-shift.json) | `6190f19f3e84344041694e3249072d54cd15a29cc5c4bbe32722c0c4099227d0` |
| [half-area.json](pre-hackathon-research/eighth-round/records/half-area.json) | `378f148cb3d427fa9283e4227db3d1c571b4f8380146490ef39893fac467c3f9` |
| [half-duals.json](pre-hackathon-research/eighth-round/records/half-duals.json) | `414d88e57596d22fd84744ee7beb711430b8d28f6551fe04162015d6de2548f5` |
| [outer-area.json](pre-hackathon-research/eighth-round/records/outer-area.json) | `da77a08796b0e2db5babbee54b88063de58cf8a70660c63f508c9445a91a4f1b` |
| [positive-50-64.json](pre-hackathon-research/eighth-round/records/positive-50-64.json) | `b92b5177fc2471256438036cbfee358cbf94b850806e38d7f8b111870c5e1d97` |
| [test-0.50-64-2000.json](pre-hackathon-research/eighth-round/records/test-0.50-64-2000.json) | `7bf6a32a70cb1d56e826bc4fa6accf116b5516f034f8f2e42762ee51d67cd231` |

| Pre-event research source | SHA-256 |
|---|---|
| [catalogue_check.py](pre-hackathon-research/eighth-round/research-only/catalogue_check.py) | `e137617ae5856cb108be670289878b9d42fe90e44ec59a7ffa9da1e5bd4a9586` |
| [catalogue_ray.cc](pre-hackathon-research/eighth-round/research-only/catalogue_ray.cc) | `3670e97ed6d002c3fdafc294cf8ff6aa3266bd4135cd188bbdf796e0c7687309` |
| [catalogue_search.py](pre-hackathon-research/eighth-round/research-only/catalogue_search.py) | `9d3fc44faae9eedf2d3e54e50834e77a9130c021df39951320eb5077a0065979` |
| [catalogue_verify.py](pre-hackathon-research/eighth-round/research-only/catalogue_verify.py) | `0b1c06adfb41f9cf71c2f400728fa1e07095d9fec436813e4619653446802a4a` |
| [fit_reduced.py](pre-hackathon-research/eighth-round/research-only/fit_reduced.py) | `e9d3a2394b2658ec8c3a6d514952ceeee25b7ccd12588e7a885f6dc4078e4560` |
| [half_proof.py](pre-hackathon-research/eighth-round/research-only/half_proof.py) | `3ed4703163d392e11d59090ee4a1dad21657356691908c28c871b5141672ecb9` |
| [numerics.cc](pre-hackathon-research/eighth-round/research-only/numerics.cc) | `a54c2394c64d722c4a96257221438b4fbed2f942c40c63fb5fd3f0defc5b7b1d` |
| [outer_lattice.cpp](pre-hackathon-research/eighth-round/research-only/outer_lattice.cpp) | `9e8fd103f9d519942bcec80bc3baeb7bcf3ecfdc69a474efc4d8d117016dcc83` |
| [outer_lattice.py](pre-hackathon-research/eighth-round/research-only/outer_lattice.py) | `377503139143b1cff66bcae6f2c815be4aaca8718037d855ea0f73d6a0809f2f` |
| [reduced_proof.py](pre-hackathon-research/eighth-round/research-only/reduced_proof.py) | `270de2bd83f6f4243bc298dcd6deff293375dee01e59659e15b70ed16645fb26` |
| [search_half.py](pre-hackathon-research/eighth-round/research-only/search_half.py) | `23a7008b814a4af8dc9460f38993d7ccd84814c0a1920bed549cef155b13154e` |

### Ninth research round and unreliable detector pixels

Run `corruption.py` and `bounded.py` in the archive with Python `-IB`. Each takes the project root and a fresh output path. The programs locate the shared weights in `records` and the geometry in the sixth round. NumPy, Astropy and a C++17 compiler with 128-bit integers and the undefined behaviour sanitizer are required. Compare each result with its namesake record. Run `joint_limits.py` with only the root and compare standard output with `joint-limits.json`.

Both full replays passed after the path correction. Every numerical entry matched the earlier results. The digests of the programs and their dependent record changed. The two notes now give the archive commands. The joint check verifies the input links and adds a third case with simultaneous changes to all three limits.

| Scientific record | SHA-256 |
|---|---|
| [bounded.json](pre-hackathon-research/ninth-round/records/bounded.json) | `9ba0a576eb0c35898c7a82b37cab78187558f564f24f690d5bad100e2cbca3a3` |
| [corruption.json](pre-hackathon-research/ninth-round/records/corruption.json) | `91ac76c9203229fe09612228bb92eeea45f93046bd5c57af929b9e886016926f` |
| [joint-limits.json](pre-hackathon-research/ninth-round/records/joint-limits.json) | `0fc97e233013747429b4681b9342ce0a2534b8caf532b9e97ffeec7b404d19cd` |
| [notes/BOUNDED.md](pre-hackathon-research/ninth-round/records/notes/BOUNDED.md) | `8e33cf72de42c56cef028fe1c79cbd998f055ae8646d2f32b457d8e91784dbff` |
| [notes/PROOF.md](pre-hackathon-research/ninth-round/records/notes/PROOF.md) | `42943a14e8bba1ad445d0a380b9a6fcbbba33e1fb968ebe0afeb9f8eac9e2b40` |
| [witnesses.json](pre-hackathon-research/ninth-round/records/witnesses.json) | `138006a7bf61d5e391d9dcce3f432ec111a29366823b762ba54943b0c270d061` |

| Pre-event research source | SHA-256 |
|---|---|
| [bounded.py](pre-hackathon-research/ninth-round/research-only/bounded.py) | `65c1cbf9f506d2c2e781e43f5ae6bb418dda3c504e83dba60d5ff24b0594b4bb` |
| [corruption.py](pre-hackathon-research/ninth-round/research-only/corruption.py) | `4a04c18f5509cc4d244a4ed151ab9637b36373b94dad8a9b52aba3b111b57747` |
| [field.cc](pre-hackathon-research/ninth-round/research-only/field.cc) | `e0184f30e69c83955a498aea564700979f79d1d933464951415a75283dabf65a` |
| [fields.py](pre-hackathon-research/ninth-round/research-only/fields.py) | `2fb536d23100a57659ee3d0f97e2be243836139d18cf776462a35c12d642a4a9` |
| [joint_limits.py](pre-hackathon-research/ninth-round/research-only/joint_limits.py) | `0444040bdd7c13bfb1ccd5907da350df5ad3c48a89703590e95839f6d4de41ec` |

### Tenth research round and sources without a common grid

Use Python `-IB` in the astronomy environment and the fifth-round compiler settings. Keep the sources in their archived folders. Pass the absolute project root, the input weight file and a fresh output path. For the first two runs use `rectangle.py` and `rectangle-weights.json`. The default rate gives `rectangle-proof.json`. Append `--rate 256` for `rectangle-fine.json`. Use `translated.py` with `translated-weights.json` for `translated-proof.json`. The replays matched all three records byte for byte.

Run `rectangle_scan_test.py` and `translated_test.py` without arguments. The first matched 160 exhaustive small searches. The second passed 3,480 one-axis rational cases. These checks do not by themselves establish the inequalities for real centres. The two proof notes supply that argument. Run `shape_limits.py` with the project root. Compare standard output with `shape-limits.json`. This checks the shape, cap, extra-light and response calculations against both optical records. The reference to `AREA_PROOF.md` in the original notes means the [area calculation in section 5](#average-the-light-over-each-square).

| Scientific record | SHA-256 |
|---|---|
| [notes/RECTANGLE_PROOF.md](pre-hackathon-research/tenth-round/records/notes/RECTANGLE_PROOF.md) | `82e6bab2aa7bc016da4d5a3873d14bfced76b22637dbfb31529be336be3c01c6` |
| [notes/TRANSLATED_PROOF.md](pre-hackathon-research/tenth-round/records/notes/TRANSLATED_PROOF.md) | `e866051b2d3cef6c3cc78542e4835a826a0008cdf9891a3251403388f85d54a2` |
| [rectangle-fine.json](pre-hackathon-research/tenth-round/records/rectangle-fine.json) | `ab8582b3a2c066b66e7584a61ea402465d4ec5c33bea7b2f54c5d36c588411a4` |
| [rectangle-proof.json](pre-hackathon-research/tenth-round/records/rectangle-proof.json) | `792dcd5495fac815965b46f427ee6913353bc376ccfba0463552b974f6403b8c` |
| [rectangle-weights.json](pre-hackathon-research/tenth-round/records/rectangle-weights.json) | `5845ff1c3178008abf4c47c6e42d0970d527236862bca77da14ad7e6e2e2c95b` |
| [shape-limits.json](pre-hackathon-research/tenth-round/records/shape-limits.json) | `d9202418b895630cb6977033450c7a618438b36310a8a4f15b255e1c9f52334f` |
| [translated-proof.json](pre-hackathon-research/tenth-round/records/translated-proof.json) | `f256ae77695ec9f0c9903ca0409be78c0bfef48d657cfb02a070e8ada94ea24a` |
| [translated-weights.json](pre-hackathon-research/tenth-round/records/translated-weights.json) | `70ddfe02a60128dc27e1691fd17b624d814a4aa88f90e349f30fcddc488fba49` |

| Pre-event research source | SHA-256 |
|---|---|
| [peak.hpp](pre-hackathon-research/tenth-round/research-only/peak.hpp) | `1f5c31ad5151df8dbfeed6815c2849258e6811624fa235b789a9eab7123baf90` |
| [rectangle.cpp](pre-hackathon-research/tenth-round/research-only/rectangle.cpp) | `985ff14c61499d7ed8f1d0bfccd21f5e5730a5dfbde56bf82aa39db781fefa6e` |
| [rectangle.py](pre-hackathon-research/tenth-round/research-only/rectangle.py) | `6446537c10a29d106db7d00fbae540d9df7e11cd08963a04d4ec2c9115717489` |
| [rectangle_scan_test.py](pre-hackathon-research/tenth-round/research-only/rectangle_scan_test.py) | `dd20a7906cc10b2963e00fc64284da9ebafc45722b867d92a6991073b755c0e3` |
| [shape_limits.py](pre-hackathon-research/tenth-round/research-only/shape_limits.py) | `b80f033e7d370b3353673aaf712fed41c7a7a28595621e178f297d35fcd412cb` |
| [translated.cpp](pre-hackathon-research/tenth-round/research-only/translated.cpp) | `21badebb48d2b743f5911858abec20bdfd16f95e73441f1ef5c0df8c216a6ff1` |
| [translated.py](pre-hackathon-research/tenth-round/research-only/translated.py) | `27d92ef0c4fc5c2569d149278ca3f84f8a653e013e2dd1aee8a47d1703da34b8` |
| [translated_test.py](pre-hackathon-research/tenth-round/research-only/translated_test.py) | `4ff8fa5a02335decf2e0a76b1d451b830cfde6f9059e750463be44a8a0f536f9` |

### Eleventh research round and preliminary searches

These files preserve interrupted searches for a redshift response, a change in the kernel support and a coarser source grid. Their estimated values are **not evidence for a verdict**. The kernel programs used working copies of the sixth-round programs. The compiled scratch files and intermediate Python objects are unnecessary for verification. Use only a separate checked result for a scientific claim. The program versions for `coarse-nodes.json` were recovered from the earlier catalogue sources using the 16-node settings. Both recovered files in `pilot/coarse16` match the SHA-256 digests inside that historical record. The files in `pilot/coarse` match the 18-node record. The final audit checked these identities without restarting either search.

| Scientific record | SHA-256 |
|---|---|
| [pilot/branch.out](pre-hackathon-research/eleventh-round/records/pilot/branch.out) | `590dc4319064739883270812bf9a9413626a83c73f8415ee83a38afe6d604954` |
| [pilot/coarse-nodes.json](pre-hackathon-research/eleventh-round/records/pilot/coarse-nodes.json) | `f7ca62b15a0525b703add463c55b9663e0c1e99ea4c9125e6e5a86ca45eeeb6c` |
| [pilot/coarse18.json](pre-hackathon-research/eleventh-round/records/pilot/coarse18.json) | `a8a1b42d89db763c2ab09d5c50d8367a6a89c92578b490f3ea335bf1254885f3` |
| [pilot/pilot.out](pre-hackathon-research/eleventh-round/records/pilot/pilot.out) | `ac3c2bbe4b4ea60eec960319fe0e23c9480cea02b4fada59481aa052ac89245a` |
| [pilot/survey.out](pre-hackathon-research/eleventh-round/records/pilot/survey.out) | `7c8f386adb4fbec7874a2ab660e11553233a19683581935a3249c3507c3242ba` |

| Pre-event research source | SHA-256 |
|---|---|
| [pilot/branch.py](pre-hackathon-research/eleventh-round/research-only/pilot/branch.py) | `4efcc33c4a72a30d9e78946fbd987026752b8f5ef44c835622ca82f0e9ec6b84` |
| [pilot/coarse/coarse_ray.cc](pre-hackathon-research/eleventh-round/research-only/pilot/coarse/coarse_ray.cc) | `46ecaf833b2b57ccb88efb06476c8ab9c40245084caca09bbf897b7fccdf8b13` |
| [pilot/coarse/coarse_search.py](pre-hackathon-research/eleventh-round/research-only/pilot/coarse/coarse_search.py) | `8a35ee097fdcff59201b050e20c1c7ec0360a35bb827a4c43c4882689d54bc00` |
| [pilot/coarse/quick.py](pre-hackathon-research/eleventh-round/research-only/pilot/coarse/quick.py) | `f8927837c20ca1923307272fc2990af3cca6b989881178fc90131cad8cb35c7c` |
| [pilot/coarse16/coarse_ray.cc](pre-hackathon-research/eleventh-round/research-only/pilot/coarse16/coarse_ray.cc) | `a287d9f73a51ca31112e5f545c79f440da9127ddc984dde98e4b8e527aab9460` |
| [pilot/coarse16/coarse_search.py](pre-hackathon-research/eleventh-round/research-only/pilot/coarse16/coarse_search.py) | `5afd1077431571d404d8365ed17ddb008771bb34a616a0c02801e8d89d62aa8d` |
| [pilot/kernel/explore.py](pre-hackathon-research/eleventh-round/research-only/pilot/kernel/explore.py) | `9c6f9073566d74b183dbf6cb2f9e92d293e0e8ba2b45cace6784c959b469f929` |
| [pilot/kernel/ext.py](pre-hackathon-research/eleventh-round/research-only/pilot/kernel/ext.py) | `c0a217cb64812e54f5cd435210aba91cd6ed076acc8c865c5d1e4467d9112ae1` |
| [pilot/kernel/shape.py](pre-hackathon-research/eleventh-round/research-only/pilot/kernel/shape.py) | `0b7889d7edfc9671b40b597e9de2d4ceb63d7b2cc705e33724502113429f9b8d` |
| [pilot/kernel/survey.cc](pre-hackathon-research/eleventh-round/research-only/pilot/kernel/survey.cc) | `ecf1d777a6e69b8860dffbeb5dbaf706f6e47a8d348654dc1cf43b7cd4da43e8` |
| [pilot/kernel/survey.py](pre-hackathon-research/eleventh-round/research-only/pilot/kernel/survey.py) | `7772dcaab38e587a1e467ceb7ad7da9620b90428a25752373c5b37cce04b8f91` |
| [pilot/pilot.py](pre-hackathon-research/eleventh-round/research-only/pilot/pilot.py) | `f43fef1c3369ccd37829602c61a25f767d6ed6ff099eab0a696e24b3495b6208` |

### Twelfth research round and pulsar timing

E. Fonseca and collaborators released [the timing grids for PSR J0740+6620](https://zenodo.org/records/4773599), version 1, under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). The exact title, attribution, changes, original file names, archive sizes and digests are in the [mass record](pre-hackathon-research/twelfth-round/records/mass-grid.json). Retain that information with any reuse. The four official archives stay outside the project.

1. To repeat the extraction, put the four final `gridPDFs.J0740+6620.*.npz` files in a separate folder. Use `ModelAveraged`, `DMX3.0`, `DMX6.5` and `DMXhybrid`. Omit the preliminary files with `noGLS` in their names.
2. Run `python3 -IB mass_grids.py FOLDER` and compare standard output with `mass-grid.json`. The program checks file digests before reading literal arrays. It does not execute the saved object instructions. It extracts only the masses, their relative weights and the five released mass markers.
3. Run `python3 -IB mass_tails.py PATH_TO_MASS_GRID_JSON` and compare standard output with `mass-tails.json`. This step needs only the archived mass record. It converts each stored binary64 number to an exact rational. The outward endpoints have denominator 10¹². Normalize each model separately. The combined table has a different raw weight sum.
4. For each cell in the linear-density test, replace its lower endpoint by the test mass if the mass is inside the cell. Interpolate the new lower height. Integrate the retained trapezoid and divide the sum by the full area. For an uncertain test mass in a closed interval, use its larger value for the lower tail bound and its smaller value for the upper bound.
5. Run `python3 -IB mass_joint.py PATH_TO_MASS_GRID_JSON FOLDER` and compare standard output with `mass-joint.json`. The program reads literal fields in the same four archives. It checks their hashes. It records the intervals, the cut that proves each unmatched fraction, and the interpretation of the axes. Keep the source attribution with the results.

| Scientific record | SHA-256 |
|---|---|
| [mass-grid.json](pre-hackathon-research/twelfth-round/records/mass-grid.json) | `3275a992915c4f3580022ac0202af47fbecdb4b0e48fbc59376044ea503f27b2` |
| [mass-joint.json](pre-hackathon-research/twelfth-round/records/mass-joint.json) | `2c0b1ff7c526065c009cbc9e8520e86a6719d5f5c2e87265b90cff69847cd7e9` |
| [mass-tails.json](pre-hackathon-research/twelfth-round/records/mass-tails.json) | `1cd3333337fb42cbd27bf6f5297295d0ecf3d242ccda5e3c5c6e3d003a998d06` |

| Pre-event research source | SHA-256 |
|---|---|
| [mass_grids.py](pre-hackathon-research/twelfth-round/research-only/mass_grids.py) | `5fddeced76ccab262bf7a7b9d29307a652c0f12f387dc9cd5cb169f4d64be138` |
| [mass_joint.py](pre-hackathon-research/twelfth-round/research-only/mass_joint.py) | `f60aeb1ab7cfa057e1e9871ecaca567dad292b82fd46db2b6850846f8f5d80cf` |
| [mass_tails.py](pre-hackathon-research/twelfth-round/research-only/mass_tails.py) | `9d552a52865e9a89a40ce100cd17fcbf249b06c2ccddb4489f252264b424427b` |

### Thirteenth research round and inclined profiles

The [joint proof](pre-hackathon-research/thirteenth-round/records/shapes/JOINT_PROOF.md) specifies the two optical replays and the integer tests. Stage the files from `records/shapes` and `research-only/shapes` together in a temporary directory. The rectangle driver uses the original tenth-round weights. The disk driver uses the joint weights with `--upper 7811325`. For the separate disk bound, use `disk-weights.json` and omit that flag. Compare the three outputs with `warp4.json`, `joint-disk.json` and `disk.json` respectively. Keep assertions enabled.

In a separate temporary directory run `python3 -IB tilted.py tilted.json` and `python3 -IB inclined.py inclined.json` with the two files from `research-only/tilted`. Compare the outputs with the saved files in `records/tilted`. The final column of each table uses the finer joint inequality. The older fields preserve the comparison with earlier bounds.

| Scientific record | SHA-256 |
|---|---|
| [shapes/DISK_PROOF.md](pre-hackathon-research/thirteenth-round/records/shapes/DISK_PROOF.md) | `21594b5ed59c3081151d8f9a0bd337b1df4d8d7e5c6232eb5b7257fa7d26e780` |
| [shapes/JOINT_PROOF.md](pre-hackathon-research/thirteenth-round/records/shapes/JOINT_PROOF.md) | `0f7eb1b8db2ac00fe8d38cd02e1ced7de69ce79ee526e07292ac1c97d0e04e58` |
| [shapes/WARPED_PROOF.md](pre-hackathon-research/thirteenth-round/records/shapes/WARPED_PROOF.md) | `fbbf2b4dac46c8ff6c9f57aac4f1919c3b1cecd4b12c7735d61bb7faf379ed6b` |
| [shapes/disk-weights.json](pre-hackathon-research/thirteenth-round/records/shapes/disk-weights.json) | `bc7f9a5cd243126519093e993841a07a7bb4c5988d0ffd1201dcf155d4048f55` |
| [shapes/disk.json](pre-hackathon-research/thirteenth-round/records/shapes/disk.json) | `25aa0d165054ba9ea9851087c04a47f70905f74f0e484e783f1a957eb7e1dea7` |
| [shapes/joint-disk.json](pre-hackathon-research/thirteenth-round/records/shapes/joint-disk.json) | `e488aa5edfc0f86e73b848ca288e1a35a303cb3b36bd2e1134f37861be745736` |
| [shapes/joint-weights.json](pre-hackathon-research/thirteenth-round/records/shapes/joint-weights.json) | `97c018d192456c3de60bb0a56d06cf23d62940978dd6b15fdfe5ca3a2bade1fb` |
| [shapes/warp4.json](pre-hackathon-research/thirteenth-round/records/shapes/warp4.json) | `94155b4b0c5052901ef17355a19e728600fed4eed80cd1248540005955eda675` |
| [tilted/INCLINED_PROOF.md](pre-hackathon-research/thirteenth-round/records/tilted/INCLINED_PROOF.md) | `b3ad507c3e12b0a23feb532d24048587bae69d91cdc5698ce9f1ffff3a432552` |
| [tilted/TILTED_PROOF.md](pre-hackathon-research/thirteenth-round/records/tilted/TILTED_PROOF.md) | `48d8357e77e6cfdb7f6e66e2b3ce3dc436e09eea32437d6db592c18d89c9c56d` |
| [tilted/inclined.json](pre-hackathon-research/thirteenth-round/records/tilted/inclined.json) | `4d8fb3e388d7c0282ef40e87b11329ccfc82687d56084d358a2fef3c3a54b777` |
| [tilted/tilted.json](pre-hackathon-research/thirteenth-round/records/tilted/tilted.json) | `1ff8aef0b09a9cd3b7e705e1e68c9c62f43077377da5ee452ee4be17841cd076` |

| Pre-event research source | SHA-256 |
|---|---|
| [shapes/check_joint.py](pre-hackathon-research/thirteenth-round/research-only/shapes/check_joint.py) | `072ad717e6cc7be5ee6dfe48f004d36e35e45c65bb89352d8f06c433ba5b2eff` |
| [shapes/disk.cpp](pre-hackathon-research/thirteenth-round/research-only/shapes/disk.cpp) | `dec6f43652805199a41d72dfe4762116b06c6cbfedff6899bd218dbc2d8693bd` |
| [shapes/disk.py](pre-hackathon-research/thirteenth-round/research-only/shapes/disk.py) | `92059e19b2c2efda6f2e3ea64c1a73a781fdc2de004a7714401e15e02431fbb6` |
| [shapes/disk_bounds_test.cpp](pre-hackathon-research/thirteenth-round/research-only/shapes/disk_bounds_test.cpp) | `d25d661eb9459c485f01bf8e9b9ca801ffa9eeda138916079f9a8bdd5d8d5150` |
| [shapes/outer.inc](pre-hackathon-research/thirteenth-round/research-only/shapes/outer.inc) | `ef3016747db7ca5db0946d0bcf8a21c908a70a64a5c849ff66fe25507019427b` |
| [shapes/warp_test.cpp](pre-hackathon-research/thirteenth-round/research-only/shapes/warp_test.cpp) | `b809a1e633050ad04252811797e448f427fa1dee8827f0c41a37abeb70b6fd5f` |
| [shapes/warped.cpp](pre-hackathon-research/thirteenth-round/research-only/shapes/warped.cpp) | `8b1e303db97f3b734b0ddcbdc45c2f61bfe5670797e4f1c2ed076a9e648d58a2` |
| [shapes/warped.py](pre-hackathon-research/thirteenth-round/research-only/shapes/warped.py) | `e6f39f8c96f15e8495e6e4720e6b68b43fc685bd20055cd73453a6efc9f124ee` |
| [tilted/inclined.py](pre-hackathon-research/thirteenth-round/research-only/tilted/inclined.py) | `8b01e799e34403061d7bfa90750ce844ce2dc4914fff9a07776e17862ed462b1` |
| [tilted/tilted.py](pre-hackathon-research/thirteenth-round/research-only/tilted/tilted.py) | `9e3de0ac91c44396f8988acfb534f44dc4ed96c6c8651ec59a5a06f2b72e874a` |

### Fourteenth research round and stellar compactness

Use a separate temporary directory for each group. Copy the corresponding contents of `records` and `research-only` there. Set ROOT to the project root. Keep assertions enabled. Leave the saved results in the project unchanged.

- **Diffuse stars.** Start with the [mass comparison](pre-hackathon-research/fourteenth-round/records/dilute/dilute.md) and the [Lane–Emden bounds](pre-hackathon-research/fourteenth-round/records/dilute/lane-proof.md). Compare each program's standard output with its JSON record. The two finite volume checks use the same grid at different rounding scales. The analytic comparison gives the sharp limit.
- **Denser stars.** Follow the [0.008 instructions](pre-hackathon-research/fourteenth-round/records/compact/README.md) and the [0.00845 instructions](pre-hackathon-research/fourteenth-round/records/critical/README.md). Set LANE to the saved `dilute/lane_emden.json`. Both sets have a primary and a separate interval checker. The checks use existing partitions and require no numerical search.
- **Existence.** Read the [radial argument](pre-hackathon-research/fourteenth-round/records/stability/radial-stability.md) and the [fixed-anchor extension](pre-hackathon-research/fourteenth-round/records/rest/rest-energy.md). Compare the output of `python3 -IB rest_energy.py "$ROOT"` with the rest energy record. This calculation verifies scalar inequalities. The existence and stability arguments also require the analytic proofs.

| Scientific record | SHA-256 |
|---|---|
| [compact/README.md](pre-hackathon-research/fourteenth-round/records/compact/README.md) | `e371ee462311e2781e3adc2094647914a54a9544e5addaecfeaca3cc043c0d30` |
| [compact/bridge.json](pre-hackathon-research/fourteenth-round/records/compact/bridge.json) | `d675247addd7506912899c51274e17cb373c8b8b49c266eaf1d1618c4c5109c0` |
| [compact/observed.json](pre-hackathon-research/fourteenth-round/records/compact/observed.json) | `ce647144b7a78c9eddb28d911bc478df7f5582fe282bd3df7f76a7d13a9ce39d` |
| [compact/radius.json](pre-hackathon-research/fourteenth-round/records/compact/radius.json) | `1f62da43feb03f570a4e0e802b5b0a732ed896d808205518dece118afa733b84` |
| [compact/tail.json](pre-hackathon-research/fourteenth-round/records/compact/tail.json) | `3447928c4206d7bb7922a6a8fe6c6357c4f70cd170c0a961dfb5edb02d8fb253` |
| [compact/variable.md](pre-hackathon-research/fourteenth-round/records/compact/variable.md) | `0cad418caea9b2d61b449cf417bbe7c146ca61f7422dc65102eb694e7511504f` |
| [critical/README.md](pre-hackathon-research/fourteenth-round/records/critical/README.md) | `ee220442fe9dd40ddaeb20063ca50ab3ae628f74f514751ddae68d1a7d6a92c1` |
| [critical/bridge.json](pre-hackathon-research/fourteenth-round/records/critical/bridge.json) | `0311debb2618f28031b038728271a8d7e187e34dfe972da4c1fb6d71136a7e73` |
| [critical/heavy.json](pre-hackathon-research/fourteenth-round/records/critical/heavy.json) | `6129c1728f4b73d46f02161451623044bf91e85f9208f6029473685374cfbd18` |
| [critical/observed.json](pre-hackathon-research/fourteenth-round/records/critical/observed.json) | `0a7a9219f25a62b73afbaadbbdfc16bcc45913af50493dd43caf5edcdf2f9e3d` |
| [critical/proof.md](pre-hackathon-research/fourteenth-round/records/critical/proof.md) | `3dbfaae47e61470aae73a6249503f8dbb7b9b3245529f1735b775ab623e40801` |
| [critical/replay.json](pre-hackathon-research/fourteenth-round/records/critical/replay.json) | `ff00ed71d234deb830fe33bb25defc0fe20c84e0634f4362908f0525ee95a8c9` |
| [critical/thresholds.json](pre-hackathon-research/fourteenth-round/records/critical/thresholds.json) | `f68354c6ed5197ac31f2252b6617297ce79d7ab41d0aa6842c3684ae71d4795e` |
| [dilute/crusts.json](pre-hackathon-research/fourteenth-round/records/dilute/crusts.json) | `7146151f94d44ef5d0e78f86a3217eaf681fec58cb793c598aee0c706f7bbab8` |
| [dilute/dilute.json](pre-hackathon-research/fourteenth-round/records/dilute/dilute.json) | `fa31443807ff0b06d982de634d24ee8d22656fe6b3570ceafda1f2e6ad10d195` |
| [dilute/dilute.md](pre-hackathon-research/fourteenth-round/records/dilute/dilute.md) | `ca66be3f11920642d896aa5fb08459cf491c9f3a2ae6641fb22f06714def3ffb` |
| [dilute/dilute_independent.json](pre-hackathon-research/fourteenth-round/records/dilute/dilute_independent.json) | `93b008d2f36820fd7732d5edfd1750785102afc26504cfdcd12ac82facf9d1ab` |
| [dilute/exact-dilute.md](pre-hackathon-research/fourteenth-round/records/dilute/exact-dilute.md) | `99a3227d62198746227ed6d5a451a14099d62ab9d8d4bf9c4386a6f765b30456` |
| [dilute/lane-proof.md](pre-hackathon-research/fourteenth-round/records/dilute/lane-proof.md) | `23f82c40cd0dc1d665d39e822f39f3204bc8a9dec2870457fc7c2be21597d030` |
| [dilute/lane_emden.json](pre-hackathon-research/fourteenth-round/records/dilute/lane_emden.json) | `ad948195b14d986fa7ebc419a6e97a18abf6f99426d25640fcbdf76a4742c661` |
| [dilute/trial_density.json](pre-hackathon-research/fourteenth-round/records/dilute/trial_density.json) | `3922d42b0f00b7cfd5efd2d44892e801f713041d742fcef6f275a4bb2a30c46e` |
| [rest/rest-energy.md](pre-hackathon-research/fourteenth-round/records/rest/rest-energy.md) | `b6dab5ba266f720920d13b50bc648f53d89183edd45bae976920d6a534384c60` |
| [rest/rest_energy.json](pre-hackathon-research/fourteenth-round/records/rest/rest_energy.json) | `1aee30827ff0687bf53f58234ff438db248c610deb1f56a1d00bd0520e0b7ffd` |
| [stability/radial-stability.md](pre-hackathon-research/fourteenth-round/records/stability/radial-stability.md) | `b3d7476dc60cc7da5f22eae1f65664e688b3679a2954ac709a50f4572553231e` |

| Pre-event research source | SHA-256 |
|---|---|
| [compact/bridge.py](pre-hackathon-research/fourteenth-round/research-only/compact/bridge.py) | `9751138cf2eac23a9e23c9433e097481eec4cb6c40cfaf2c7754310d3276e96c` |
| [compact/build_bridge.py](pre-hackathon-research/fourteenth-round/research-only/compact/build_bridge.py) | `f1ff187a0bdc4ffd555075c53a02bf6a9e372c3cc1f9d81cb79ff8857bfa3766` |
| [compact/build_limits.py](pre-hackathon-research/fourteenth-round/research-only/compact/build_limits.py) | `94365375e6ddbe03d2b9fea91592441c3323d9aae1387b65d0cabe0c33b0199f` |
| [compact/limits.py](pre-hackathon-research/fourteenth-round/research-only/compact/limits.py) | `e3109a896775ca169eef266d6ff9eda39e81088e615c7843f4dfa7388581dfa5` |
| [compact/limits_independent.py](pre-hackathon-research/fourteenth-round/research-only/compact/limits_independent.py) | `edbb4929e2c08d03cf55110516ef367fc15bd92fabae49b690513a703fb426c2` |
| [compact/radius.py](pre-hackathon-research/fourteenth-round/research-only/compact/radius.py) | `b714af6adaa67be60ceb94791749a26f4a9c7bc7c7566d535712acc3c1b1bf5e` |
| [critical/bridge.py](pre-hackathon-research/fourteenth-round/research-only/critical/bridge.py) | `38fd42d3a9a114d8dcaee81d5fa1b025ac36c386cea999197110061037506078` |
| [critical/build_limits.py](pre-hackathon-research/fourteenth-round/research-only/critical/build_limits.py) | `94365375e6ddbe03d2b9fea91592441c3323d9aae1387b65d0cabe0c33b0199f` |
| [critical/generate.py](pre-hackathon-research/fourteenth-round/research-only/critical/generate.py) | `d5352226a7383763a87de8347452adb039bf29c1b7e8b3c16a8138abaaa233f8` |
| [critical/limits.py](pre-hackathon-research/fourteenth-round/research-only/critical/limits.py) | `e3109a896775ca169eef266d6ff9eda39e81088e615c7843f4dfa7388581dfa5` |
| [critical/limits_independent.py](pre-hackathon-research/fourteenth-round/research-only/critical/limits_independent.py) | `023b5938bdcd0fef2833f3dd90a6aaf6d0432bc01bc10243808eed02d770ef24` |
| [critical/thresholds.py](pre-hackathon-research/fourteenth-round/research-only/critical/thresholds.py) | `a219dbbeb0b64a30334ac2e6d19f9969d1fcf15450e2f05fefd63cf145a8f3f2` |
| [dilute/crusts.py](pre-hackathon-research/fourteenth-round/research-only/dilute/crusts.py) | `088cf7173654dc5997709de662a4e5257e95e641e9ea7a3dfca117c99395b5e7` |
| [dilute/dilute.py](pre-hackathon-research/fourteenth-round/research-only/dilute/dilute.py) | `425c3e3278fba5c027f4b994100480a926b636a93f6bbd7d226a958ea2229a42` |
| [dilute/dilute_independent.py](pre-hackathon-research/fourteenth-round/research-only/dilute/dilute_independent.py) | `ff63d13aa367ed9b152c9d624b69af5284381a02f6b39dd1f032f60c868c7a06` |
| [dilute/lane_emden.py](pre-hackathon-research/fourteenth-round/research-only/dilute/lane_emden.py) | `ff4c902bcb98fa131abdc91951cc83ecdf305dea3fab7b2946b55a3b3cc280b1` |
| [dilute/trial_density.py](pre-hackathon-research/fourteenth-round/research-only/dilute/trial_density.py) | `9672817b55701680cff49d93f0b06b114b1dab86a02e3f0465c08cdcd8772908` |
| [rest/rest_energy.py](pre-hackathon-research/fourteenth-round/research-only/rest/rest_energy.py) | `888f3bafea268aeb81c6421bb4acf6255bb7d0ce0d2c59322a10558ed121f16c` |

### Fifteenth research round and redshift averages

The [proof for an allowed response class](pre-hackathon-research/fifteenth-round/records/PROOF.md) and the [bounds for one shared response](pre-hackathon-research/fifteenth-round/records/RANGE.md) use the same four public input files. The archive includes nine optimized response classes, six shared examples and the uniform bounds over all shared centred laws. These calculations assume a flat geometry.

Run `sh pre-hackathon-research/fifteenth-round/research-only/replay.sh "$PWD"` from the project root. Set PYTHON to a Python 3.12 executable with NumPy if the local default differs. Keep all assertions enabled. The script checks the research file digests before it compares the 16 compressed certificates with the saved integer bounds. The verifiers also check the four data digests. They use integer products to certify the covariance lower bound. A new search requires SciPy. Follow the proof notes in an empty folder to repeat that search. Numerical optimization supplies candidates only.

| Scientific record | SHA-256 |
|---|---|
| [PROOF.md](pre-hackathon-research/fifteenth-round/records/PROOF.md) | `2fa6c735795e9fbe09fda2ff30f909f6a0739b0c43b79140701025dcd1dd4caf` |
| [RANGE.md](pre-hackathon-research/fifteenth-round/records/RANGE.md) | `d092a5aa9e25a6693bf550963e11b5cc33207d1ce01313e7cb86aa3dcc383c26` |
| [SHA256SUMS.txt](pre-hackathon-research/fifteenth-round/records/SHA256SUMS.txt) | `1c75a34ed53f4cc83bd61ca85d99294f8b29a282ae1c7ed18f27bcc77e7caae4` |
| [common-A-10.checked.json](pre-hackathon-research/fifteenth-round/records/common-A-10.checked.json) | `0616b9120c3a4caf9b731d1c0a879a8563cfb26a5a1a599b7968e6fc6c84e6db` |
| [common-A-10.json.gz](pre-hackathon-research/fifteenth-round/records/common-A-10.json.gz) | `2572d2d6be13f0b69f52644bc8d728991754a231985d1ce54a52a3e84417edfb` |
| [common-A-1_100000000.checked.json](pre-hackathon-research/fifteenth-round/records/common-A-1_100000000.checked.json) | `eaf2602b7ecc144496ff161e8e137d27531dcd2c907eda7160f9a3bb908fea9a` |
| [common-A-1_100000000.json.gz](pre-hackathon-research/fifteenth-round/records/common-A-1_100000000.json.gz) | `8eaebf730f934157f06500d1b80a270f15c21540d3786419f953ffff1561aec2` |
| [common-A-50.checked.json](pre-hackathon-research/fifteenth-round/records/common-A-50.checked.json) | `69ef178c51a53a4eec040d8c649022981128092fcd9026f450c2c956ca6171af` |
| [common-A-50.json.gz](pre-hackathon-research/fifteenth-round/records/common-A-50.json.gz) | `61a1ad9749dede877c6690bc6ccd2b5183b00202cf4da87b164599943c05cbfa` |
| [common-B-10.checked.json](pre-hackathon-research/fifteenth-round/records/common-B-10.checked.json) | `c46fa4ebf44c8b53a24e9b5f0f210de24d505a9f0fc9988a325e7f4582f629ba` |
| [common-B-10.json.gz](pre-hackathon-research/fifteenth-round/records/common-B-10.json.gz) | `856306f221fb227c8385f5f851f594ee530d49a8688400022d26e0eff48b911b` |
| [common-B-1_100000000.checked.json](pre-hackathon-research/fifteenth-round/records/common-B-1_100000000.checked.json) | `f60932a7a10aa3fb08bf9746cebc72a186d86c22ed0fde4d59f8ca1783897046` |
| [common-B-1_100000000.json.gz](pre-hackathon-research/fifteenth-round/records/common-B-1_100000000.json.gz) | `77450553d3d7ea8be668b543f8628536c5b8b6d3708c6326f1723d7d6b54fea2` |
| [common-B-50.checked.json](pre-hackathon-research/fifteenth-round/records/common-B-50.checked.json) | `adb8ed122ee0c99848bf2982c0f592b2335f2cb4cb2792e8d34f1c209d3cf263` |
| [common-B-50.json.gz](pre-hackathon-research/fifteenth-round/records/common-B-50.json.gz) | `7b20f3705d4f5ecdfe2e3c8dcb84656da960168e1c526479dfd9df4f5c33e45a` |
| [mean-20000-0.checked.json](pre-hackathon-research/fifteenth-round/records/mean-20000-0.checked.json) | `0b215ba70a8879f0c0e4e00d888c68cc64bc7cf15fe7a44a35bb1c7557b9803b` |
| [mean-20000-0.json.gz](pre-hackathon-research/fifteenth-round/records/mean-20000-0.json.gz) | `b97929fd201a36a837a8b08dc189281cfcaad319acc56e05fef72e79a7d7066d` |
| [mean-40000-0.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-0.checked.json) | `f1dd74b31455a144ad15f0a18bed937287173bfd0b1925cc3bb4a8ea5b41c9a6` |
| [mean-40000-0.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-0.json.gz) | `34b1f37a09985926c1121bd87b588807d398864350d1e83b27ffb302f44e310e` |
| [mean-40000-1000.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-1000.checked.json) | `801b0247c65d891a7931997ccd8ef5ac90d344933fd23f10d56befa6a9bbe853` |
| [mean-40000-1000.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-1000.json.gz) | `155251ad06dc365e75bea384baa64f625689c54af81c26f4a39c34ddf8d1a578` |
| [mean-40000-10000.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-10000.checked.json) | `335f7ba80aa03459b65b730d62ec9c9f77eeff1a33c03e939232efafcb7b529b` |
| [mean-40000-10000.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-10000.json.gz) | `5c588a1541214be3b5c047dad9ba59456dc81717d4ec4b4701c28ce231abb29f` |
| [mean-40000-20000.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-20000.checked.json) | `4fde59a9539016badfbccd2ecb24560a701f6545379b7655de7d8e433c45626e` |
| [mean-40000-20000.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-20000.json.gz) | `1a7fb9de7627fb2be44f618815db8d0508db1aaea0eba591602a115886edb1a9` |
| [mean-40000-40000.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-40000.checked.json) | `f4126e55da4049ed9efed07deab706fd6a8cf8075341062f783965fd849718f1` |
| [mean-40000-40000.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-40000.json.gz) | `4efb90b6a335719e80437da910f4b953004bffb5f595cd52d3965e6d68c5302c` |
| [mean-40000-5000.checked.json](pre-hackathon-research/fifteenth-round/records/mean-40000-5000.checked.json) | `69824511d6c951ee0e1c025f27b3b9a96fa153f22b5a288ccbae99c41cea5d3d` |
| [mean-40000-5000.json.gz](pre-hackathon-research/fifteenth-round/records/mean-40000-5000.json.gz) | `258f5faed7a2368b1658c4f734c222b049433fd0eec05056d332163a68b32d11` |
| [mean-60000-0.checked.json](pre-hackathon-research/fifteenth-round/records/mean-60000-0.checked.json) | `c3b8355149ace605a86b708f8c65594c3e1a12f7d02c8213e1777709a4d81368` |
| [mean-60000-0.json.gz](pre-hackathon-research/fifteenth-round/records/mean-60000-0.json.gz) | `9cd45775c2cad3ee53c58209a5ca6c672ae5ceda744be6fd6d209a3bbb892821` |
| [range.checked.json](pre-hackathon-research/fifteenth-round/records/range.checked.json) | `d695a138e76d10c192dd814e79acde4c6eadf8f5a64c6cd7373d3c32835d5b10` |
| [range.json.gz](pre-hackathon-research/fifteenth-round/records/range.json.gz) | `d32e7639e4a0b10fa9ea8af1a7c833c1b538510381840f2be2d30eb05d399292` |
| [symmetric-40000-0.checked.json](pre-hackathon-research/fifteenth-round/records/symmetric-40000-0.checked.json) | `02e05e27f4ccaf5143e133795d4993158f6cf0ae82ad98a41d3d40b04c47e2d3` |
| [symmetric-40000-0.json.gz](pre-hackathon-research/fifteenth-round/records/symmetric-40000-0.json.gz) | `ec8ed6561cdc6cf940d04f5847670b6b6bbb8278d3781be7c674e31af8fbe20e` |

| Pre-event research source | SHA-256 |
|---|---|
| [common.py](pre-hackathon-research/fifteenth-round/research-only/common.py) | `9b110c1732fd03fe92e64e8b51f2a4a8f85f1fe058f49e9a690a6de8125b92ca` |
| [edges.py](pre-hackathon-research/fifteenth-round/research-only/edges.py) | `5035e3446d947de4fb37786f9355d7b7b9798af3f5f00d9c436bfb5c2eadb84f` |
| [exact.py](pre-hackathon-research/fifteenth-round/research-only/exact.py) | `9881a1fb5f12b36c3cdcbd647eea872df205a21d0a8e9e6e785e0b0bc48308c3` |
| [replay.sh](pre-hackathon-research/fifteenth-round/research-only/replay.sh) | `200bfa3e04584e6b94d2a92334458d7fa4fe7f73c41cd49dbb2ec1405bda5e4b` |
| [robust.py](pre-hackathon-research/fifteenth-round/research-only/robust.py) | `f18b4f3bd08379571114b3ed6767b1165b2306abac85639fa7c64a9211737481` |
| [shared_pilot.py](pre-hackathon-research/fifteenth-round/research-only/shared_pilot.py) | `856dd8832bc0df7eb2dc18fb4e2a1646ebcf73f34ffe357dd72d295cba17d82c` |
| [solver.py](pre-hackathon-research/fifteenth-round/research-only/solver.py) | `005e20d4e8f2155dcd127a43c9612ba00c613b7036d101be94dd8a56671d6245` |
| [uniform_range.py](pre-hackathon-research/fifteenth-round/research-only/uniform_range.py) | `08ee0ac4bcaf64bb3bef402f01ae2983e31eba487158a0425cd7e05b10a5048f` |
| [verify.py](pre-hackathon-research/fifteenth-round/research-only/verify.py) | `6f8d324cab9fa9030a7378f5fa0e70848590cd5630bf65034ade50bf7cd14dc1` |

### Sixteenth research round and missing pixels

The [three-pixel proof](pre-hackathon-research/sixteenth-round/records/core/PROOF.md), the [five-pixel proof](pre-hackathon-research/sixteenth-round/records/minimum/PROOF.md) and the [finite-patch proof](pre-hackathon-research/sixteenth-round/records/patches/PROOF.md) use the same direct observations. For each group, copy the contents of the matching records and research-only subdirectories into a separate temporary directory. From that directory check SHA256SUMS and run `sh replay.sh "$ROOT"`. Set ROOT to the project root. The additional midpoint reconstruction in the first proof checks the full integer arrays. The [joint check](pre-hackathon-research/sixteenth-round/records/differences/PROOF.md) and the [optical sensitivity check](pre-hackathon-research/sixteenth-round/records/sensitivity/PROOF.md) use the same replay procedure. It does not require an optimizer.

| Scientific record | SHA-256 |
|---|---|
| [core/PROOF.md](pre-hackathon-research/sixteenth-round/records/core/PROOF.md) | `93455f1935bc9caa5b4bf0d908334d3ff599c9142be77ac329ed35ed3b895676` |
| [core/SHA256SUMS](pre-hackathon-research/sixteenth-round/records/core/SHA256SUMS) | `62a8a7d39d053fba13c392f4371fc043748e5701dddd9478ae653938a7292669` |
| [core/mid.json.gz](pre-hackathon-research/sixteenth-round/records/core/mid.json.gz) | `5ca883a77ab3121440f8435244fc000676bdb59ebd8ac958a1fbb43d7408a112` |
| [core/nominal.json](pre-hackathon-research/sixteenth-round/records/core/nominal.json) | `c2dc56f7b87e383cba9b91c830d2330941a7224917598d96f473be2eb38f539a` |
| [core/positive.json](pre-hackathon-research/sixteenth-round/records/core/positive.json) | `f1aad0639a2b9be472fa22bd33347c6ebf8a9e0a300bd0b7e6e23c874200e46b` |
| [core/quad.json](pre-hackathon-research/sixteenth-round/records/core/quad.json) | `b0a345f25b644e2cb6182b05b12f318406fcb603267b0497ddf950f812d1d72f` |
| [differences/PROOF.md](pre-hackathon-research/sixteenth-round/records/differences/PROOF.md) | `14529bc5ae858d20d3916f8f8eb1f4a2d676286931a9e91f9699d44f506a1f89` |
| [differences/SHA256SUMS](pre-hackathon-research/sixteenth-round/records/differences/SHA256SUMS) | `836464685500d11c9609ebb71594f067b587496cd0e381b6d938e358988d083a` |
| [differences/all_rows.json](pre-hackathon-research/sixteenth-round/records/differences/all_rows.json) | `7caf89c2d1117fd6545efaf9635ac1848c6e574fc3eb16bb740958be16370909` |
| [differences/mid.json.gz](pre-hackathon-research/sixteenth-round/records/differences/mid.json.gz) | `5ca883a77ab3121440f8435244fc000676bdb59ebd8ac958a1fbb43d7408a112` |
| [differences/minimum.json](pre-hackathon-research/sixteenth-round/records/differences/minimum.json) | `2eb8f576f121f51e0a10ae7a72288344ee05b1691902dc86512c531e29cb5267` |
| [differences/shifts.json.gz](pre-hackathon-research/sixteenth-round/records/differences/shifts.json.gz) | `482e71f7f4a2fce3c77873f32aab467ebbc6295c242c5711e75eb59a748f5281` |
| [minimum/PROOF.md](pre-hackathon-research/sixteenth-round/records/minimum/PROOF.md) | `3c68588e6baf71e45c774b1ec4253eace0e893076b690da520f8e0498c20ce23` |
| [minimum/SHA256SUMS](pre-hackathon-research/sixteenth-round/records/minimum/SHA256SUMS) | `1eee8aa492faaf9ff6601ff268a2934fb42cd7e08e1f014b5923206e39f451f2` |
| [minimum/minimum-checked.json](pre-hackathon-research/sixteenth-round/records/minimum/minimum-checked.json) | `d38dc102bf0d9dddece4d5e81a8d8ec4aac3aa000a0eba4d3d2e64585c950ff3` |
| [minimum/minimum.json](pre-hackathon-research/sixteenth-round/records/minimum/minimum.json) | `2eb8f576f121f51e0a10ae7a72288344ee05b1691902dc86512c531e29cb5267` |
| [patches/PROOF.md](pre-hackathon-research/sixteenth-round/records/patches/PROOF.md) | `1679ae59b38132c34100ad223ba8233650ad6ec593a95d06190d5dd94edacd30` |
| [patches/SHA256SUMS](pre-hackathon-research/sixteenth-round/records/patches/SHA256SUMS) | `f85b3c84bd0b2dda03a1710bda8d17d61d5eb85f97e93e78ef4ff7eb971d7a3e` |
| [patches/compact.checked.json](pre-hackathon-research/sixteenth-round/records/patches/compact.checked.json) | `3ae651ec85353157a0f1f394c74e514105ae183af66709670bfb3a481358e461` |
| [patches/compact.json.gz](pre-hackathon-research/sixteenth-round/records/patches/compact.json.gz) | `7a1fae2326977ab961b56af341182908aae1be85739b59632a8cade97e0ca0ae` |
| [patches/larger.checked.json](pre-hackathon-research/sixteenth-round/records/patches/larger.checked.json) | `5a70321f7391e1c93f38629a0b6ddbfd4d9ddae35ab91c1d16f7168f8f53c692` |
| [patches/larger.json.gz](pre-hackathon-research/sixteenth-round/records/patches/larger.json.gz) | `6ef28590292917baa126f4f4f449b930a520c4b9c2e9fcc7097a4e38944623ad` |
| [sensitivity/PROOF.md](pre-hackathon-research/sixteenth-round/records/sensitivity/PROOF.md) | `764a15f1c9a4f4cb423d4272c0fbbe1b83d0d57bfddc256e2a9f29bf2678bd1c` |
| [sensitivity/SHA256SUMS](pre-hackathon-research/sixteenth-round/records/sensitivity/SHA256SUMS) | `0d05adf56185cfef265f99cc10d19d20f7a258b5b75bc81d7f8db0be85996c46` |
| [sensitivity/bounds.json](pre-hackathon-research/sixteenth-round/records/sensitivity/bounds.json) | `74ef3edaafe2e6bb0f55fe2b7307ab353f72f6728bd50b144f4ea27f20536dd2` |
| [sensitivity/records/all_rows.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/all_rows.json) | `7caf89c2d1117fd6545efaf9635ac1848c6e574fc3eb16bb740958be16370909` |
| [sensitivity/records/compact.checked.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/compact.checked.json) | `3ae651ec85353157a0f1f394c74e514105ae183af66709670bfb3a481358e461` |
| [sensitivity/records/compact.json.gz](pre-hackathon-research/sixteenth-round/records/sensitivity/records/compact.json.gz) | `7a1fae2326977ab961b56af341182908aae1be85739b59632a8cade97e0ca0ae` |
| [sensitivity/records/larger.checked.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/larger.checked.json) | `5a70321f7391e1c93f38629a0b6ddbfd4d9ddae35ab91c1d16f7168f8f53c692` |
| [sensitivity/records/larger.json.gz](pre-hackathon-research/sixteenth-round/records/sensitivity/records/larger.json.gz) | `6ef28590292917baa126f4f4f449b930a520c4b9c2e9fcc7097a4e38944623ad` |
| [sensitivity/records/means.bin.zlib](pre-hackathon-research/sixteenth-round/records/sensitivity/records/means.bin.zlib) | `a86d1b29fb8b7d81245cec53e042052665138daf4f9b826276896ce63e71c1d0` |
| [sensitivity/records/minimum-checked.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/minimum-checked.json) | `d38dc102bf0d9dddece4d5e81a8d8ec4aac3aa000a0eba4d3d2e64585c950ff3` |
| [sensitivity/records/minimum.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/minimum.json) | `2eb8f576f121f51e0a10ae7a72288344ee05b1691902dc86512c531e29cb5267` |
| [sensitivity/records/nominal.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/nominal.json) | `c2dc56f7b87e383cba9b91c830d2330941a7224917598d96f473be2eb38f539a` |
| [sensitivity/records/positive.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/positive.json) | `f1aad0639a2b9be472fa22bd33347c6ebf8a9e0a300bd0b7e6e23c874200e46b` |
| [sensitivity/records/quad.json](pre-hackathon-research/sixteenth-round/records/sensitivity/records/quad.json) | `b0a345f25b644e2cb6182b05b12f318406fcb603267b0497ddf950f812d1d72f` |

| Pre-event research source | SHA-256 |
|---|---|
| [core/extract_mid.py](pre-hackathon-research/sixteenth-round/research-only/core/extract_mid.py) | `7e9a21d65a945ca9d0abdf43ab8d43721f0b9fec08398fb888f0f09ee13df413` |
| [core/inputs.py](pre-hackathon-research/sixteenth-round/research-only/core/inputs.py) | `9662e6e71ca8b06953ce6f3f3443fb4f94320d1b400b4f762a40e1fb83b9c5fe` |
| [core/nominal.py](pre-hackathon-research/sixteenth-round/research-only/core/nominal.py) | `17cc1e36799fc99b03bdcad5350b783f50a2ac4cc1d66314dd99da361c767a46` |
| [core/positive.py](pre-hackathon-research/sixteenth-round/research-only/core/positive.py) | `2d4fc731687ed6bb158b12e97bf000eadfe7a6b435fc77c565dc61aabf786dc7` |
| [core/replay.sh](pre-hackathon-research/sixteenth-round/research-only/core/replay.sh) | `112eb246d3224cdc99c477f7c614eccaf557dc3f3a68b7d6943a3c3085ef15bb` |
| [differences/all_rows.py](pre-hackathon-research/sixteenth-round/research-only/differences/all_rows.py) | `9c0db3c393caba00c579f237ebaaf4a78a4303f55b2df397c1c6331b5bd4577e` |
| [differences/envelope.py](pre-hackathon-research/sixteenth-round/research-only/differences/envelope.py) | `bc4b4b49ed3e00ec8f711f1028473551d3dcd6bc362f8941e75553e902bee101` |
| [differences/extract_mid.py](pre-hackathon-research/sixteenth-round/research-only/differences/extract_mid.py) | `7e9a21d65a945ca9d0abdf43ab8d43721f0b9fec08398fb888f0f09ee13df413` |
| [differences/inputs.py](pre-hackathon-research/sixteenth-round/research-only/differences/inputs.py) | `9662e6e71ca8b06953ce6f3f3443fb4f94320d1b400b4f762a40e1fb83b9c5fe` |
| [differences/nominal.py](pre-hackathon-research/sixteenth-round/research-only/differences/nominal.py) | `a334af0fc2ccfd31cd6860781256ce46057190033aaed609ecc9cac634f5162a` |
| [differences/replay.sh](pre-hackathon-research/sixteenth-round/research-only/differences/replay.sh) | `623698c87baccf47b60633bfcddbefbf945ac6af9cef731c4099fe5bc981ff64` |
| [minimum/inputs.py](pre-hackathon-research/sixteenth-round/research-only/minimum/inputs.py) | `9662e6e71ca8b06953ce6f3f3443fb4f94320d1b400b4f762a40e1fb83b9c5fe` |
| [minimum/min_verify.py](pre-hackathon-research/sixteenth-round/research-only/minimum/min_verify.py) | `a7b75d263c816d3d77e15ed17710f6070b150219d2377bd5b9dc91ef211ed06a` |
| [minimum/nominal.py](pre-hackathon-research/sixteenth-round/research-only/minimum/nominal.py) | `17cc1e36799fc99b03bdcad5350b783f50a2ac4cc1d66314dd99da361c767a46` |
| [minimum/replay.sh](pre-hackathon-research/sixteenth-round/research-only/minimum/replay.sh) | `7771b37f3c1e6c47a9df6468367fdb98ebbf8d2f5976b50a635ad1da53d89bba` |
| [patches/inputs.py](pre-hackathon-research/sixteenth-round/research-only/patches/inputs.py) | `9662e6e71ca8b06953ce6f3f3443fb4f94320d1b400b4f762a40e1fb83b9c5fe` |
| [patches/nominal.py](pre-hackathon-research/sixteenth-round/research-only/patches/nominal.py) | `17cc1e36799fc99b03bdcad5350b783f50a2ac4cc1d66314dd99da361c767a46` |
| [patches/patch_verify.py](pre-hackathon-research/sixteenth-round/research-only/patches/patch_verify.py) | `2467bcfa0ae26f7fcece7f2d0259d369eeea1323bac2ff95e457cffb573753d3` |
| [patches/replay.sh](pre-hackathon-research/sixteenth-round/research-only/patches/replay.sh) | `6252a686b15c09811780ed1b62c6573cbbec040d4e14dd41c19060be83ba6e23` |
| [sensitivity/replay.sh](pre-hackathon-research/sixteenth-round/research-only/sensitivity/replay.sh) | `03d36dccd0fd74b2caf2e732d51d3ce278fcf60a2c8c026ef6d1a94cd497cfe9` |
| [sensitivity/stress.py](pre-hackathon-research/sixteenth-round/research-only/sensitivity/stress.py) | `03ce8bf8da270f8c43e689d17625e97f7faa606132e158b7780b5420f5a5927b` |

### What to carry across the event boundary

| Item | Treatment |
|---|---|
| This document and results | List as pre-event planning and research. Identify the actual subset used. Attribute all research assistance. |
| Lens experiment | Start with the 28-node fit, its three-node inequality, the 26-node exclusion, geometry, provenance and measurements. Keep the full reference digests with any extracted subset. Include the sky and amplitude tests if used. |
| Later research results | Keep each new result with its model assumptions, numerical limits, origin and review status. Keep the archived programs separate. |
| Raw observations | Confirm redistribution terms and instrument credits. Prefer public source references plus permitted derivatives. Publish the transformations and units. Never put blind inputs in the release. |
| Older source, tests, notebooks and demos | Keep outside the event repository by default. If used, identify the version, author, purpose, date and exact extent of reuse. Disclose earlier software used to compute new results. |
| New work | Keep the phrase-specific question, code, art, evidence, measured performance and failed tests in the new history. List tools and generated assets. Give the exact release revision in the film description. |

### Review before submission

Verify every file digest again. Check each link from the signed-out release. Confirm that an extracted witness retains its row order, units, assumption limits, point or interval scope and parent data identity. Require the scientific owner and release owner to agree on the displayed claim. If one person fills both roles, repeat the check in a clean session.

The result worth keeping after the hackathon is a reproducible answer to a small scientific question. **Which conclusion survives when a researcher changes a single modelling assumption?**
