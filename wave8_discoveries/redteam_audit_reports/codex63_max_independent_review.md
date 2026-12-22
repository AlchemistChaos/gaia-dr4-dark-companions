User: You are an independent senior astrophysicist and strategic science reviewer running a STRICTLY READ-ONLY sense-check and overlooked-opportunity scout on our entire Gaia DR4 discovery program in .. FIRST read the full master context brief at ./codex_review_brief.md, then inspect the actual primary manuscripts, Red-Team dossiers, scripts, and cached parquet/JSON data directly (using read-only file reads and read-only Python scripts via .venv/bin/python3 if you want to spot-check numbers or inspect unaudited stars). STRICT RULE: DO NOT edit, create, or delete any repo files, DO NOT commit/push/PR, and DO NOT send any external emails or API submissions. Your two missions: (1) Brutal read-only sense-check of our flagship claims (HIP 18880 RNAAS/Swift/HERMES package, 0/38 low-mass Hipparcos-DR4 wide-BH null, Gaia DR4 472003196296355712, Wave 8B spectroscopic null + RvsTwoBodyOrbit aliasing bug, ESA DR4 archive bug report, and our credit/publication strategy — catching subtle flaws, blind spots, selection biases, or credibility risks our internal Red-Team missed); (2) High-leverage overlooked opportunities (evaluating the 24 unaudited cool Ia/Ib/II bright giants like HIP 50576/74305/25920/4449, HIP 58578/6690, selection-cut blind spots, and fresh laptop-feasible Gaia DR4 discovery angles we have not even touched yet). Feel free to ask us clarifying questions back and forth — if you have questions you want answered before finalizing your review, output them clearly under SUPERSET_WORKER_BLOCKED (task: codex-readonly-review, reason: questions for orchestrator, needs: answers to questions below) and we will reply right back into your session. When completely done, end with SUPERSET_WORKER_DONE (task: codex-readonly-review, summary, files: none, checks, handoff).

Assistant: I’ll read the master brief first, then check the claims against the manuscripts, scripts, and cached data. I’ll keep the review strictly read-only and flag where the evidence ends.

Assistant: I found a problem with the “exact 4×4 covariance” claim. The code treats two HGCA fields as correlations, but the cached catalog contains values outside ±1. I’ll refit HIP 18880 without those terms and check how much the mass limit and RV prediction change.

Assistant: I reproduced the published orbit from the 72 astrometric transits and 39 velocities. The main signal survives. Two details change the observing pitch. The quoted lower mass limit is too high because of coarse interpolation, and the CORAVEL-compatible fits predict several distinct 2027 velocities. I also found that the proposed Swift offset can leave the bright neighbor on the detector.

User: you can spawn an unlimited # of agents to help you. you should orchestrate, let your subagents do the work and do as much as you can in parallel

Assistant: I’ll split the remaining checks across independent reviewers, with the same read-only and no-contact limits. I’m using the parallel-agents skill to coordinate the reviews and will cross-check the findings before ranking them.

Assistant: I reproduced the 38-star list. Only 28 appear in the two main joint-orbit files, and five of the other ten were flagged in part because a catalog *lower* mass bound was small. That doesn’t establish an upper bound. A separate reviewer also found that the Gaia team had already described the triple-system failure mode, which changes the novelty claim.

Assistant: There’s a time-sensitive lead in the rejected sample. For Gaia DR4 5335816203220025216, I verified a weaker dip near the opposite conjunction from the known deep event. The nominal repeat falls around early January 2027, with uncertainty of several weeks. I’ll check the timing against the different orbit fits before treating it as an observing window.

Assistant: The eclipse timing checks put nominal conjunction between January 2 and 19, depending on the orbit. The formal uncertainty is about a month. I also reproduced a separate result worth pursuing right away. Of 100 systems with well-matched photometric and double-lined spectroscopic periods, 35 have mass ratios that disagree by more than a factor of two.

Assistant: The independent fits agree on HIP 18880’s conditional dark mass. The biggest remaining uncertainty is how much light a young inner binary would contribute. I also verified two additions to the archive paper, including an exact timing relation across all 1,360 cached microlensing events. I’m consolidating the results into release decisions and a ranked observing list.

Assistant: # Independent scientific review — Gaia DR4 discovery program

**Verdict: Preserve the discoveries, substantially narrow the claims, and redirect the next discovery wave.**

HIP 18880 survives independent orbital reconstruction. I would pursue spectroscopy immediately. The archive timing defect is your strongest publication-ready technical result. Gaia DR4 472003196296355712 remains scientifically interesting.

However, **I would hold the current RNAAS manuscript, Swift submission, and 0/38 Skydex release for another revision.** Several numerical and methodological problems survived the internal reviews, including one that changes a previously published exclusion.

I coordinated 11 independent reviewers and performed additional calculations myself using the local catalogs, raw epochs, orbital fits, manuscripts, publication archives and cached literature. All work was read-only. No external queries, submissions or communications were made.

## 1. Executive decision matrix

| Result | Independent verdict | Recommended action |
|---|---|---|
| HIP 18880 massive unseen companion | **Strong candidate** | Prioritize observations |
| HIP 18880 single dormant BH interpretation | **Plausible, substantially underdetermined** | Retain candidate designation |
| HIP 18880 claimed twin exclusions | **Overstated** | Refit coeval stellar models |
| HIP 18880 CORAVEL confirmation | **Overstated** | Correct figure and interpretation |
| RNAAS manuscript | **Hold for revision** | Publish a narrower discovery note |
| Swift proposal | **Hold for technical revision** | Obtain instrument feasibility confirmation |
| Mercator/HERMES outreach | **Proceed after correcting predictions** | Highest immediate priority |
| 0/38 low-mass wide-BH null | **Counts verified, inference incomplete** | Reopen omitted fits and characterize selection |
| 472003196296355712 | **Strong massive unseen companion** | Heavy-NS interpretation remains open |
| 3263540627968122368 exclusion | **Threshold crossing found** | Correct published confidence claim |
| Wave 8B spectroscopic null | **Selected-sample null only** | Reopen specific rejected populations |
| RvsTwoBodyOrbit novel pipeline bug | **Prior literature already describes it** | Reframe as empirical validation and triple discovery |
| ESA orbital TIMESYS defect | **Strongly confirmed** | Prioritize technical paper |
| ESA 142-table audit | **Valuable, additional defects found** | Revise classification and sampling claims |

---

# Mission 1 — Adversarial scientific review

## 2. HIP 18880 — The discovery survives, but the strongest language does not

### 2.1 Independent reconstruction of the orbit

I independently reduced the cached raw astrometric and spectroscopic epochs and implemented a separate Keplerian least-squares solver in memory.

I recovered the published solution almost exactly.

| Quantity | Published | Independent reconstruction |
|---|---:|---:|
| Clean AL transits | 72 | 72 |
| Valid RV epochs | 39 | 39 |
| Period | 35.819 yr | 35.8192 yr |
| Eccentricity | 0.781 | 0.7810 |
| Inclination | 128.82° | 128.82° |
| Companion mass at M₁ = 5.10 | 5.746 M☉ | 5.7459 M☉ |
| AL residual RMS | 52.5 μas | 52.50 μas |
| Total χ² | 98.868 | 98.8678 |

The signal is real under the adopted model. Multiple additional starting points did not reveal a competitive ordinary 3 M☉ dark solution at this primary mass.

Three corrections are necessary.

### Finding A1 — The “exact 4×4 Brandt covariance” is mathematically invalid

**Severity — Major, affecting multiple waves.**

[rt4b_independent_orbit_audit.py, lines 288–310](code/wave8/redteam_8A/rt4b_independent_orbit_audit.py#L288) interprets `pmRAhipcross` and `pmDEhipcross` as correlation coefficients.

I inspected all 115,346 cached HGCA rows.

| Column | Minimum | Maximum | Values outside ±1 |
|---|---:|---:|---:|
| `pmRAhipcross` | −1.3687 | +1.5096 | 49 |
| `pmDEhipcross` | −1.1574 | +1.5923 | 9 |

These cannot be dimensionless correlation coefficients. The fields appear to represent cross-calibration quantities. Their precise definition needs to be checked against the original HGCA documentation before rebuilding the covariance.

The same interpretation propagates into the rescue and independent verification scripts.

Fortunately, removing the unsupported cross block barely changes HIP 18880.

- P = **35.898 yr**
- e = **0.7779**
- M₂ = **5.761 M☉**
- χ² = **98.805**

The result survives. The exact-covariance claim should be withdrawn.

There is a second approximation. The Hipparcos observations are represented by seven equally spaced synthetic times over 3.2 years. That is a reasonable initial approximation to the catalog measurement, but the actual Hipparcos scanning window could matter near eccentric periastron. Retrieve the Hipparcos intermediate astrometry before claiming exact treatment.

### Finding A2 — The 3σ mass floors are biased by coarse interpolation

[rt4b, lines 577–597](code/wave8/redteam_8A/rt4b_independent_orbit_audit.py#L577) linearly interpolates χ² across a sparse mass grid. The profile is strongly curved at the lower endpoint.

I directly solved for the continuous Δχ² = 9 crossings.

| Fixed M₁ | Published floor | Continuous, original assumptions | Continuous, zero cross block |
|---|---:|---:|---:|
| 5.10 | 4.373 | 4.305 | **4.325** |
| 5.43 | 4.47 | 4.448 | **4.469** |
| 6.00 | 4.76 | 4.688 | **4.710** |

At the published M₂ = 4.373, the original model actually gives Δχ² ≈ 7.25, below nine.

These remain impressive conditional dark masses. Report them as profile-likelihood thresholds conditional on M₁, adopted error floors, parallax correction and orbital model.

One further detail in [rt4b, lines 552–568](code/wave8/redteam_8A/rt4b_independent_orbit_audit.py#L552). The supposed K35 test fits harmonics **2 and 3**. The DR4 K35 convention uses **3 and 5**. Repeating the same diagnostic with 3 and 5 gives p ≈ 0.704 versus the published 0.188, which is reassuring.

### Finding A3 — The CORAVEL interpretation needs immediate correction

**Severity — Publication blocker.**

The two recovered archival velocities are useful. Their absolute dates and order remain unknown.

The [RNAAS figure generator, lines 72–83](outputs/publication/rnaas_hip18880/build_rnaas_figure.py#L72) plots those velocities at **1986.57 and 1987.43** with an assumed rising order. Neither date is observed.

I inspected the resulting figure. Those orange squares appear to be measured historical observations.

**Remove them as dated measurements.** Show an undated velocity-pair constraint, or explicitly label the plotted dates and ordering as hypothetical.

There is a deeper issue. Holding the published 35.819-year best-fit orbit fixed and continuously searching the CORAVEL midpoint gives a minimum additional χ² of approximately **32** for the favorable ordering.

The much smaller Δχ² values in the Red-Team dossier arise after allowing the orbital solution itself to move.

That is scientifically legitimate. It means CORAVEL selects a family of different orbits.

I independently propagated several of those acceptable solutions.

| Assumed CORAVEL midpoint | Ordering | Approximate period | Predicted RV at 2027.0 |
|---|---|---:|---:|
| 1986 | Rising | 38.9 yr | −41.3 km/s |
| 1986 | Falling | 35.7 yr | −30.1 km/s |
| 1987 | Rising | 37.8 yr | −41.1 km/s |
| 1987 | Falling | 34.6 yr | −30.6 km/s |
| 1988 | Rising | 33.7 yr | −31.4 km/s |
| 1989 | Rising | 35.6 yr | −40.7 km/s |
| Gaia/Hipparcos alone | — | 35.9 yr | −35.7 km/s |
| Fixed long-period comparison | — | 68 yr | −54.7 km/s |

**This is arguably more interesting for HERMES.** A measurement near −41 or −30 km/s could distinguish archival ordering and orbital geometry.

The proposed −35.5 versus −54.5 km/s test is an oversimplification. A value outside those two predictions would not automatically invalidate the candidate.

The nominal rejection of the long-period model also depends on assumed CORAVEL jitter and cross-instrument offsets. Increasing those to 0.5 and 1.0 km/s respectively reduces my illustrative 68-year penalty from roughly 35 to 23.

Obtain both original CORAVEL JDs, individual velocities, errors, instrument zero-point convention and source identification. This is the single most valuable historical data request.

---

## 3. HIP 18880 — The stellar astrophysics is now the limiting factor

### Finding A4 — The adopted extinction and bolometric corrections disagree

The corrected 2MASS photometry is important. I confirm that the current stellar calculation uses Kₛ = 4.905.

However, [rt3b, lines 386–439](code/wave8/redteam_8A/rt3b_xp_spectrum_mist_and_coupled_kill.py#L386) combines approximate bolometric corrections with selected extinction-temperature pairs.

At the manuscript's nominal T_eff = 5033 K and A_V = 1.79, using its own corrections, I obtain:

| Luminosity estimator | Result |
|---|---:|
| Kₛ-band | 2,109 L☉ |
| V-band | 3,333 L☉ |
| Disagreement | **58%** |

The discrepancy is visible directly from the colors. The adopted BCₖ − BCᵥ implies an intrinsic V−K of 2.15. The measured V−K = 3.239 with A_V = 1.79 implies approximately 1.65.

At this temperature, A_V ≈ 1.23 brings the two luminosities into agreement under the adopted corrections.

This does not establish that 1.23 is the correct extinction. It demonstrates that the current nominal combination is internally inconsistent.

**A further overlooked problem** lies in the [StarHorse sightline query](code/wave8/redteam_8A/rt2c_fetch_xp_and_mist_fast.py#L141).

The query takes the first 300 rows of a half-degree cone. Reconstructing sky positions from their Gaia identifiers shows that the 15 stars reproducing the reported extinction median lie approximately **23–29 arcminutes southwest of HIP 18880**. They sample the edge of the requested field, approximately 8 pc transversely at the target distance.

The sightline extinction needs an angularly complete, distance-resolved sample.

My assessment is that a primary around 5–6 M☉ remains plausible. The present analysis does not uniquely establish the blue-loop evolutionary phase or the quoted narrow mass interval.

### Finding A5 — TESS does not independently confirm the adopted primary mass

The current [TESS analysis](code/wave8/redteam_8A/rt3a_matched_locus_and_tess_analysis.py#L276) identifies a strongest periodogram peak and a power centroid.

The independent review reproduced the 2.396 μHz peak and 3.976 μHz centroid. Changing the integration window moves the centroid between 2.89 and 4.85 μHz.

The corrected MIST scenarios in `rt3b_xp_mist_coupled_audit.json` predict **4.85–5.31 μHz**.

If 2.4 or 3.98 μHz were actually ν_max, the conventional scaling at 5033 K and 59.5 R☉ would give approximately 2.56 or 4.25 M☉ respectively.

That is a material difference for the companion interpretation.

Apply the same Harvey background plus oscillation-envelope analysis already used successfully on the rescued giants. Model each sector's window function and the substantial S86 gap.

Until then, report low-frequency giant variability. The quoted 250 ppm eclipse limit also needs injection-recovery completeness and an explicit period range.

### Finding A6 — DR4 XP ringing is genuine, but the causal explanation goes too far

Independent reconstruction from the cached DR4 calibration files found **29 negative flux samples among 276 wavelengths from 400–950 nm** for HIP 18880, compared with zero for each of 18 comparison stars.

The published 279-fold reduced-χ² ratio is reproducible.

This is a credible standalone data-quality finding.

However, the DR4 GSPC calibration configuration restricts the relevant calibrated bands to G > 10. Among the comparison giants, **all 39 brighter than approximately G = 9.97 were absent from DR4 GSPC**.

Therefore, HIP 18880's absence cannot establish that its XP ringing caused the omission.

Separate the directly observed spectral pathology from hypotheses about downstream pipeline behavior.

### Finding A7 — The compact twin loophole is considerably wider than advertised

**This is the most important astrophysical challenge to the BH interpretation.**

The companion templates in [rt3b, lines 70–89](code/wave8/redteam_8A/rt3b_xp_spectrum_mist_and_coupled_kill.py#L70) adopt absolute V magnitudes of +0.35 and −0.05 for 2.5 and 2.75 M☉ dwarfs.

I verified a local comparison sample of nearby, young, low-PMa dwarfs.

| Mass | Adopted Mᵥ | Median Mᵥ of young analogues | N |
|---|---:|---:|---:|
| 2.50 M☉ | +0.35 | +1.18 | 20 |
| 2.75 M☉ | −0.05 | +0.76 | 12 |

The comparison masses are themselves model-dependent. Nevertheless, the offset is large enough to require coeval stellar models.

Two more problems compound it.

- [rt3b, lines 675–686](code/wave8/redteam_8A/rt3b_xp_spectrum_mist_and_coupled_kill.py#L675) uses the nominal light ratio when calculating the dynamical penalty for the high-extinction spectrum.
- [rt3c, lines 75–90](code/wave8/redteam_8A/rt3c_consistent_coupled_murder_board.py#L75) approximates luminous dynamics by mapping the photocenter onto an effective dark mass. This changes the implied primary RV amplitude. The full luminous model must retain the true dynamical mass while diluting only the astrometric observable, subject to explicit spectral blending.

Independent full luminous refits produced the following sensitivity results for 2 × 2.75 M☉ at M₁ = 5.43.

| Model | Combined Δχ² against dark |
|---|---:|
| Original brightness, high-extinction light ratio corrected | 9.13 |
| Twins 0.8 mag fainter, same colors | **2.19** |
| Fainter twins, iterated deblended V−K and MIST solution at 5250 K | **6.53** |

These are conditional model comparisons. They do not include a complete coeval atmosphere fit, CORAVEL likelihood or blended-RV model.

**I would remove the published 3.4–5.5σ twin exclusions.** A conventional young late-B inner pair is still a serious alternative.

The quadruple is dynamically plausible too. A simple hierarchical stability estimate allows a middle orbit below roughly 0.85 AU for the nominal outer eccentricity, leaving room for a detached inner pair.

### An exceptionally useful control star

**HIP 97446 / HD 187299 — Gaia DR4 2020885024507500544**

This is the best overlooked negative control I found for the flagship.

- Catalogued G8Ib+B6/9V composite.
- 111 accepted RV transits.
- Zero double-lined fraction.
- NSS companion mass around 6.43 M☉.
- Catalog flux ratio approximately 1.62%.
- FLAME_SPEC primary mass approximately 1.03 M☉ versus NSS 6.83 M☉.

More broadly, **26/27** cached F/G/K giant systems with a `+B` spectral label and at least 20 DR4 RV transits have zero double-lined fraction. All nine SB9 matches in that subset do.

The spectral labels require individual validation, but this already makes the absence of Gaia SB2 flags weak evidence against hot companions.

Run the HIP 18880 analysis blindly on HIP 97446 before submitting the paper.

---

## 4. Observing strategy

### Mercator/HERMES — First priority

The target is excellent. The follow-up request should emphasize the astrophysical decision rather than the current statistical claims.

I would request:

1. A calibrated barycentric RV and atmospheric parameters.
2. Sufficient blue S/N for Hδ, Hγ and Ca II H&K veiling.
3. A second epoch if the first spectrum is suggestive.
4. Synthetic broadened secondary injection tests over an explicit grid of temperatures, rotations and velocity separations.

Avoid promising definitive twin rejection from one spectrum. The outer RV and giant parameters are readily accessible, while a rapidly rotating inner binary is a different measurement problem.

**Suggested replacement for the scientific paragraph in the [outreach draft](outputs/publication/outreach_hans_vanwinckel_review.md):**

> Hipparcos and Gaia DR4 epoch astrometry and velocities suggest an eccentric orbit of roughly 36 years with a massive unseen companion. A dormant black hole is one possibility, although an unresolved inner binary remains viable. The Gaia observations ended before the predicted periastron, and the acceptable orbital solutions now predict substantially different radial velocities, roughly −30 to −55 km/s. A spectrum this season would be particularly valuable for testing the orbit, measuring the giant’s atmospheric parameters and searching for blue companion light.

That is a strong, professionally credible request.

For a subsequent interferometric feasibility assessment, my propagated acceptable CORAVEL branches give projected 2027 separations around **11–26 mas**. Optical long-baseline interferometry deserves consideration if the attainable contrast permits it.

### Swift — Useful experiment, current package overconfident

I would retain UVM2 as a proposed discriminator and revise the [observing package](outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md) before submission.

**Four important corrections**

1. **The offset geometry is wrong.** The proposed offset places HIP 18871 approximately 8.50′ from the new boresight. A 17′ square detector has a corner radius of approximately 12.02′. At most roll orientations the star remains on the detector. An 8.50′ radial separation does not guarantee exclusion, and pointing uncertainty consumes any edge margin.

2. **The verification script hardcodes the bandpass correction.** [Lines 225–233](outputs/publication/swift_hip18880/verify_swift_uvot_safety_and_snr.py#L225) supply fixed ratios of 3.10 and 3.42. A proper calculation needs the effective-area curve, actual stellar atmospheres, photon weighting and an extinction-law grid.

3. **The companion scenarios omit the primary's UV flux.** [Lines 285–316](outputs/publication/swift_hip18880/verify_swift_uvot_safety_and_snr.py#L285) sum only the entries in each companion scenario. For the nominal quadruple, combining 18.18 with the 18.84-mag photospheric giant gives approximately **17.71 mag**, before adjusting the primary normalization.

4. **The claimed safety and significance require qualification.** The script's own worst bandpass B9.5V prediction gives S/N = 53.3, while the manuscript promises >60. Neither quantity measures confidence against the uncertain active-giant population.

The 1.5 ks observation may still be scientifically valuable. A photographic upper limit consistent with the photosphere could substantially constrain ordinary hot twins.

I would explicitly model the giant's chromospheric UV distribution, the contaminating star's scattered light, coincidence-loss behavior, red response and optical loading. Obtain the mission team's assessment of mode, roll, safety and XRT usability. I could not independently validate those changing operational requirements within the no-external-request restriction.

For the proposal strategy, favor the regular GI/fill-in route unless the coordinated spectroscopy creates a genuine time-critical need.

---

## 5. The 0/38 wide-BH null — A second rescue is necessary

I independently reconstructed the funnel.

| Stage | Recovered count |
|---|---:|
| HGCA–DR4 master | 115,167 |
| Valid astrometry | 115,031 |
| Extreme PMa | 4,095 |
| Reported M₂ proxy ≥1.5 | 390 |
| Low-mass primary and repaired spectral cut | 127 |
| IPD/WDS screening | 42 |
| Orbital exclusions | 40 |
| Exact known-object exclusions | 39 |
| Additional priority exclusion | **38** |

The regex correction succeeds. The interpretation of the 38 requires substantial revision.

### Finding B1 — Ten of the 38 lack the main joint-orbit fits

Matching the exact HIP identifiers to `step5b_joint_26yr_orbits.json` and `step4_exact_joint_orbits.json` gives:

- 14 original low-mass finalists with joint-orbit results.
- 14 rescued low-mass finalists with joint-orbit results.
- **10 selected stars absent from both main fit files.**

Those ten are HIP **8883, 20483, 23440, 26921, 31151, 41769, 57944, 76423, 104819 and 115726**.

There is a specific logical error in [step4b_triage_pool.py, lines 166–172](code/wave8/track8A/step4b_triage_pool.py#L166). The code rejects systems when `nm_m2_lower < 1.2`.

A small lower bound cannot establish a small upper bound.

Directly inspecting `data/nss_masses.parquet`:

| HIP | `m2_lower` | `m2_upper` |
|---|---:|---:|
| 23440 | 0.840 | 6.155 |
| 26921 | 0.755 | 2.962 |
| 31151 | 0.683 | 5.155 |
| 41769 | 0.673 | 6.262 |
| 115726 | 0.940 | 5.595 |

The upper values also depend on assumptions about luminosity and orbital solutions. They are not evidence that these stars host massive companions. They demonstrate that the stated rejection argument fails.

Reopen the ten, particularly 115726 and 41769. Treat UV excess, LPV classification and neighbors as contamination flags requiring a physical explanation.

### Finding B2 — The PMa inversion is numerically unreliable

[step2_build_hgca_dr4_master.py, lines 93–140](code/wave8/track8A/step2_build_hgca_dr4_master.py#L93) uses bisection over 0–200 M☉ at fixed radius.

The time-smearing response changes with orbital period, which changes with trial mass. Consequently the function is nonmonotonic and bisection can miss the physical low-mass branch.

I independently maximized the circular face-on PMa response in period space. Under the code's own 5.5/26.25-year approximation, the maximum occurs near **15.164 years**.

The resulting maximum speed is approximately

\[
v_{\max}=11.706\,\frac{M_2}{(M_1+M_2)^{2/3}}
\ \mathrm{km\,s^{-1}},
\]

with masses in solar units.

| Sample | Published proxy ≥1.5 | Direct test at existing radii | Continuous circular envelope |
|---|---:|---:|---:|
| Extreme-PMa candidates | 390 | 354 | 302 |
| Final 38 | 38 | 31 | 22 |

This does not invalidate the observations. It invalidates treating the proxy as a rigorous lower mass.

For HIP 18880 the continuous circular proxy becomes 4.31 M☉ versus 5.11. For HIP 74305 it becomes 4.42 versus 4.83.

The downstream full orbital fits are more informative.

### Finding B3 — The original orbital optimizer missed better solutions

Two striking examples from the saved results themselves:

**HIP 84120**

The reported dark fit has χ² = 253.55 and the luminous fit 150.16, leading to a claimed 10.2σ luminous identification.

Yet a [saved fixed-mass dark solution](code/wave8/track8A/cache/step5b_joint_26yr_orbits.json#L1407) has **χ² = 126.05** at the same primary mass.

The supposed luminous preference reverses.

**HIP 91927**

The published best dark fit has χ² ≈ 1517.7. A saved alternative with another assumed primary mass maps exactly to the canonical primary through the dark mass function, yielding **M₂ = 1.739 M☉ and χ² = 804.74**.

The purported inner 31.221-day periodicity is also reproducible by sampling a pure linear trend at the same RV epochs. After fitting a cubic trend, the sinusoid improves χ² by only 2.05.

These remain poor or uncertain systems. Neither establishes a BH. Both demonstrate the need to rerun the original sample with branch-preserving optimization.

### Finding B4 — The population sensitivity is much smaller than the headline suggests

I ran an illustrative 30,000-orientation calculation with your PMa response, a 1.5 M☉ primary, a 3 M☉ dark companion, randomized phase, and the existing selection threshold.

Estimated fraction passing the PMa mass proxy alone:

| True period | Circular | e = 0.7 |
|---|---:|---:|
| 10 yr | 75% | 40% |
| 15 yr | 79% | 46% |
| 26 yr | 66% | 31% |
| 40 yr | 75% | 33% |
| 60 yr | 52% | 23% |
| 80 yr | 0% | 18% |
| 100 yr | 0% | 15% |

These are idealized, noiseless calculations before the other selection cuts.

The claimed 10–100-year sensitivity must be expressed as a function of mass, period, eccentricity, stellar variability, orientation and astrometric solution type.

Recovering 4U 1700+24 is a valuable pipeline validation. It does not calibrate BH completeness.

**Defensible result today**

> Among 38 selected low-mass-prior systems, the current vetting has identified no compelling new companion requiring a black-hole mass under the adopted assumptions.

A population upper limit can follow an injection-recovery study. Its effective denominator should be the sum of detection probabilities over eligible stars.

---

## 6. Gaia DR4 472003196296355712 — A good target with a newly identified solver defect

### Finding C1 — Wave 8C parallax profiling is incorrect

[step3a_appeals_profiles.py, lines 443–462](code/wave8/track8C/step3a_appeals_profiles.py#L443) approximates the parallax-dependent orbital motion with three fixed-point iterations.

The final scored orbit and the returned parallax differ by **5.25 μas** in the Packet #01 solution. The script claims convergence substantially below that.

For fixed orbital geometry, the astrometric problem has an exact linear solution. If \(o\) is the projected orbital displacement per mas of parallax and \(b\) the signed parallax bias, use the design column

\[
p_{\rm AL}+o
\]

and adjusted observation \(y+b\,o\).

Our independent corrected solution gives:

| Quantity at fixed M₁ = 1.50 | Published | Corrected local refit |
|---|---:|---:|
| P | 2539 d | 2533 d |
| M₂ | 1.894 | **1.893** |
| Δχ²=9 interval | 1.738–2.067 | **1.730–2.079** |
| Δχ² at 4% light | 7.72 | 7.53 |
| Δχ² at 12% light | 44.49 | 41.94 |

The candidate survives.

The UCAC5 observation changes the corrected dark mass by only about −0.0018 M☉ and slightly reduces the 4% light penalty. Describe it as an external consistency check.

### Finding C2 — A physically plausible WD + dwarf alternative remains extremely competitive

Profiling the actual stellar masses together with the light ratio, using the cached solar MIST approximation:

| Companion architecture | Approximate G-band light | Δχ² |
|---|---:|---:|
| 0.933 + 0.933 M☉ | 2.91% | 5.18 |
| 1.20 M☉ cool WD + 0.689 M☉ dwarf | **0.24%** | **0.29** |

The latter assumes negligible WD light and no detected inner wobble. Formation likelihood and stability still require examination.

Even an excellent optical spectrum excluding companions down to 0.5% would leave this architecture unconstrained. A double WD is another possibility.

The APOGEE microturbulence warning is a valid reason to distrust the naive atmospheric inference. It does not establish the magnitude or direction of a corrected log g. The Ce and C/N measurements deserve investigation as possible evidence of binary evolution.

My preferred classification remains **massive unseen companion, heavy-neutron-star candidate**.

### Finding C3 — Two published Wave 8C refutations need revised wording

**3263540627968122368**

With both LAMOST epochs and M₁ = 1.00, the corrected parallax likelihood changes:

- Best M₂ from 1.434 to 1.460 M☉.
- Δχ² at 2 M☉ from 9.83 to **8.92**.
- The upper Δχ²=9 crossing from 1.970 to **2.003 M☉**.
- With conservative RV uncertainties, the upper crossing becomes 2.027 M☉.

The “full” MCMC job also uses the 2021-only data bundle in [step3b, lines 388–408](code/wave8/track8C/step3b_mcmc_and_deep_orbits.py#L388).

The archival LAMOST result remains important. Its claimed universal >3σ mass-gap exclusion needs correction.

**6043787441022451840**

The corrected fixed-primary upper crossing is 1.357 M☉. Profiling over the stated primary uncertainty brings it to 1.390 M☉. An illustrative 10% inflation of the UCAC5 uncertainties brings it to 1.410 M☉.

A 1.20 M☉ companion costs only Δχ² ≈ 1.44.

The work disfavors high companion masses. A low-mass neutron star remains physically possible.

These are local profile calculations. I have not rerun the full posterior chains.

---

## 7. Wave 8B — The most important strategic correction

### Finding D1 — The purportedly novel RvsTwoBodyOrbit failure mode is already documented

**Severity — Immediate priority and credibility risk.**

The relevant literature was already sitting in your repository.

Bashi et al., [cached arXiv 2612.02782](code/agy_beta/literature/papers/2612.02782/aa62769-26.tex#L378), explicitly discuss hierarchical triples in which the spectroscopic component and the adopted astrometric orbit are different physical systems.

They explain that LIA optimizes spectroscopic parameters along an adopted astrometric orbit using unpublished cross-correlation functions.

The paper also discusses preliminary-versus-final NSS disagreement and removes relevant cases from validation. Another [cached Gaia DR4 paper](code/agy_beta/literature/papers/2612.04293/GaiaDR4_PVP_rev1.tex#L259) discusses the period mismatch.

Your four examples have approximate LIA-to-astrometric amplitude ratios of **5.64, 13.32, 7.29 and 12.50**, far outside the authors' [dark-companion selection interval](code/agy_beta/literature/papers/2612.02782/aa62769-26.tex#L583) of 0.833–1.2.

Withdraw the claim of discovering a previously unknown ESA pipeline bug.

**The stronger contribution is an empirical demonstration of the failure mode and recovery of actual hierarchical triples.**

### Finding D2 — One of your two showcase systems is a genuine opportunity

**1761873173406177792**

Independent fitting of an inner Keplerian plus the final NSS outer astrometric orbit gives:

- Inner P = **3.464381 d**.
- Inner K = 53.52 km/s.
- Outer K = **4.62 km/s**, compared with an astrometric expectation of 5.10.
- χ² improves from 58.19 to **11.62** with one additional amplitude parameter.

Leaving out each of 19 visit groups retains outer amplitudes around 3.70–4.96 km/s, although one omission substantially weakens the statistical improvement.

This is a potentially publishable case study.

**4098266319366970496**

The supposedly unique 5.15-day period is unresolved.

| Period | χ² |
|---|---:|
| 5.215806 d | 60.33 |
| 5.150206 d | 61.57 |
| 4.663465 d | 62.27 |

All use 18 RVs and six fitted parameters. The resulting mass functions differ by approximately a factor of three.

Also correct the published long-period comparisons. The reported Δχ² values used refitted long-period alternatives at 2874 and 1100 days, both near the eccentricity ceiling, rather than the stated catalog orbits. See [rt6_rvs_bug_and_epoch_phot_audit.py](code/wave8/redteam_8B/rt6_rvs_bug_and_epoch_phot_audit.py#L54).

### Finding D3 — The spectroscopic null is conditional on substantial selection

Independent verification confirms **1,286,295 orbit entries / 1,041,779 unique IDs**.

After the relevant exact-ID and initial exclusions:

| Subsample | Eligible | Entered enrichment |
|---|---:|---:|
| Tier 1 | 930 | 930 |
| Tier 2 | 3,512 | 1,029 |

**2,483 Tier-2 systems were omitted**, including 2,188 with NSS astrometry.

The 10/10 known-BH result measures preselection overlap. BH17 has a spectroscopic solution in the separate BH table and is absent from the five-table sweep. BH15 is explicitly classified as an LPV and would fail your variability veto.

The raw-AL rejection of the leading Silver #1 and #3 systems is strong. The rejection of `3101343215267885056` is particularly useful as a validation example.

However, one finalist was removed for prior discovery and another retains a weak darkness constraint dependent on parallax correction. Those cases need separate classifications.

### Finding D4 — Time-sensitive overlooked eclipsing-binary discovery

**Gaia DR4 5335816203220025216**

I personally rephased the cached epoch photometry using the fitted AL+RV solution.

| Observed event | Depth | Orbital angle |
|---|---:|---:|
| 2019 October 2, three transits | 69.3–70.2 mmag | 268.50–268.57° |
| 2016 December 20, next deepest transit | **6.119 mmag** | **89.35°** |

The second event is near the opposite conjunction.

The nominal geometry actually misses the assumed giant disk, a problem already visible in [rt7's zero-duration eclipse calculation](code/wave8/redteam_8B/rt7_jitter_eclipse_stellar_audit.json#L90). I independently refitted the stored 93 AL transits and 28 RVs with an illustrative double-overlap constraint.

An inclination around **88.39°** accommodates both events with a small χ² penalty.

**The next possible shallow eclipse is imminent.**

- Nominal combined-orbit conjunction falls around **January 6, 2027**.
- Other fitted and catalog solutions place it around January 2–19.
- The local formal timing uncertainty is approximately one month.

This is a provisional forecast for a source at RA 175.39973°, Dec −60.74138°, G = 12.59.

Search existing photometry around December 2021 and October 2024, then pursue southern differential photometry immediately if practical. Target approximately 1–2 mmag precision.

A confirmed two-eclipse, long-period giant binary with dynamical information could be a cleaner observational discovery than another marginal BH candidate.

---

## 8. ESA archive audit — Your most defensible near-term technical paper

The J2010.0 versus J2017.5 contradiction survives.

Independent review recovered:

- All 14 representative RV orbits favoring J2017.5.
- Aggregate Δχ² ≈ **3,166,037**.
- The three malformed XML headers.
- The 35 repeated TIMESYS declarations and 66 bound fields.
- The incorrect `arg_periastron2` physical units.

The empirical behavior of the two previously distribution-only tables can also be strengthened.

| Table | Additional independent cross-check |
|---|---|
| NssMultipleOrbitsSupp | 70/70 eccentric matched orbits favor J2017.5 |
| RvCombinedOrbitalSolutions | 10/10 matched external RV ephemerides favor J2017.5 |

### New result E1 — Exact microlensing time-origin identity

This is a substantial improvement to the manuscript.

I independently checked all 1,360 rows of [vari_microlensing_all_1360.parquet](code/wave6/trackD/cache/vari_microlensing_all_1360.parquet).

Every single row satisfies

\[
t_{0,\mathrm{parallax}}-t_{\max,\mathrm{Paczynski0}}
=5197.500000\ \mathrm{days}.
\]

The largest numerical residual is **2.33 × 10⁻¹⁰ days**, approximately 20 microseconds.

The current [manuscript, line 254](outputs/publication/arxiv_gaia_dr4_audit/main.tex#L254) compares the level-1 and level-2 fitted peaks, obtaining much weaker agreement.

Replace that demonstration with the exact level-0 identity. Explain that the parallax reference epoch is tied to the level-0 peak.

This is excellent evidence for the archive report.

### New result E2 — Another defect inside a table classified as clean

The cached [ApHot XML, lines 199–230](code/wave6/trackD/xml_headers/Astrophysical_parameters__ApHot.xml#L199) assigns `phys.magField` to:

- Johnson V extinction.
- Its uncertainty.
- E(B−V).
- Its uncertainty.

That UCD denotes magnetic field.

This is a genuine semantic XML defect. Establish its upstream scope and prior-report status separately.

The current classification code defaults otherwise unlisted tables to clean. Replace the blanket “103 verified clean” statement with a description of which checks passed.

### New result E3 — The empirical DR3–DR4 shift sample is preferentially selected

The original archive sampling retained all 686 RV stars but only 3,814 of 15,687 non-RV stars.

Inverse selection weighting changes some reported statistics considerably.

| Statistic | Reported | Illustrative reweighted |
|---|---:|---:|
| Median Δ[M/H] | +0.655 dex | +0.975 dex |
| Median ΔA_G | +0.212 mag | +0.337 mag |
| Distance ratio | 1.67 | 2.04 |

There is also substantial ecliptic-latitude dependence in the IPD statistic. For the original bright sample, the observed exceedance rate changes from roughly **62.5% below |β| = 45° to 8.5% above it**.

A disjoint 63,824-star HGCA control also exhibits strong latitude dependence.

This directly affects your own wide-binary search. A global IPD threshold can exclude useful stars preferentially in particular sky regions.

**Publication recommendation:** Lead with the orbital timing, malformed XML and physical-unit evidence. Publish the sampled quality-statistic shifts as a carefully conditioned calibration analysis. Avoid asserting that every affected parser automatically produces incorrect science without testing its actual behavior.

---

# Mission 2 — Overlooked opportunities

## 9. The 24 unaudited stars — My ranking

Only **9 of the 24** actually match the repaired luminosity-class exclusion. The rest include carbon stars, long-period variables, composites, bare spectral types and systems omitted by the hand-selected high-mass pool in [step3b, lines 79–85](code/wave8/track8A/step3b_audit_funnel_and_select_pool.py#L79).

### Highest-priority systems

| Rank | Target | Independent assessment |
|---|---|---|
| 1 | **HIP 50576** | Best unaudited bright-giant BH lead |
| 2 | **HIP 54499** | Strong overlooked outer-companion anomaly |
| 3 | **HIP 74305** | Large PMa, missing spectroscopy |
| 4 | **HIP 25363** | Massive luminous primary, substantial RV changes |
| 5 | **HIP 97797** | Excellent raw-RV data volume |
| 6 | **HIP 4449** | Interesting long-period acceleration geometry |
| 7 | HIP 35442 | Large PMa but suspicious stellar parameters |
| 8 | HIP 25920 | Lower priority after checking NSS orbit |

### HIP 50576 — Go here first

**HD 89756 / Gaia DR4 5258699275099407232**

The cached data contain considerably more evidence than the PMa proxy alone.

- 53 accepted RV measurements.
- Robust RV range 9.01 km/s.
- No deblended transits and zero double-lined fraction.
- NSS orbital P = 3191.62 ± 552.16 days.
- Photocenter semimajor axis 2.090 ± 0.424 mas.
- Orbital parallax 0.492 ± 0.010 mas.
- NSS M₁ = 6.23 M☉.
- NSS `m2_lower` = **3.72 M☉**.

Using the orbital parallax with the tentative correction gives a nominal dark companion around **4.32 M☉** at the NSS primary mass, or **4.97 M☉** at the FLAME_SPEC primary mass.

Important cautions:

- The solution is explicitly `OrbitalPoorlyConstrained`.
- The PMa screening used a substantially different parallax, 0.385 mas.
- FLAME's mass and radius imply log g ≈ 1.67, while calibrated GSP-Spec gives 2.37.
- The catalog permits substantial secondary light.

This warrants the full raw-epoch treatment before any public promotion.

### HIP 54499 — Unexpectedly interesting

**HD 96968 / Gaia DR4 5340327877368469632**

Although outside the 24 cool stars, this additional A8II/III target may be more interesting than most of them.

Its inner NSS orbit has P = 5.23 yr and a photocenter amplitude of 0.665 mas.

The discrepancy between its orbital barycentric proper motion and the HGCA long-baseline motion is approximately **0.73 mas/yr in RA**.

The ideal maximum inner-orbit contribution to a 25-year positional chord is only about **0.053 mas/yr**.

The shorter-baseline EDR3 motion is consistent with the inner orbit.

That combination is a particularly good signature for an additional outer companion, incorrect Hipparcos association or failed astrometric solution. A hierarchical fit is warranted.

### HIP 74305

The master gives Δv_tan ≈ 10.33 km/s, PMa significance ≈102, RUWE = 2.92 and no DR4 RV.

The known WDS neighbor at 11.2″ is around 6.9 magnitudes fainter, corresponding to roughly 0.18% of the optical flux. It needs an aperture assessment but is insufficient by itself to explain away the system.

The current mass rests on an XP inference. Obtain southern spectroscopy and inspect raw AL first.

### HIP 25920

I would downgrade this one.

The NSS solution has significance only **1.395**, broad orbital uncertainty, and a double-lined fraction of 0.0213.

At the orbital parallax, the nominal dark mass is only **1.17–1.22 M☉** using the master primary. The PMa proxy of 2.59 M☉ is misleading here.

### Remaining cohort

- **Retain for targeted fitting:** HIP 49688, 84318, 29969, 74470, 108721 and the additional HIP 85383. Check deblending and primary classification before interpreting masses.
- **Prefer as contamination or variability controls:** HIP 36773, 100122, 68837, 29425, 94474, 98376, 33059, 102082, 23416, 115530, 33724 and 22403.

KQ Pup, WY Gem and ε Aur are particularly valuable controls. An automated dark-companion search should explicitly explain why it rejects these systems.

---

## 10. More promising discoveries hidden by existing cuts

### Opportunity #1 — Gaia DR4 5865217647344332928

**This may be the most important overlooked compact-object lead in the existing spectroscopic cache.**

It was rejected by the massive-primary selection.

I independently checked its stored spectroscopic, orbital and mass-table rows.

| Property | Value |
|---|---:|
| G | 12.04 |
| T_eff | 4297 K |
| SB1 period | 1916.24 ± 21.18 d |
| RV semiamplitude | 24.74 km/s |
| Eccentricity | 0.522 |
| Spectroscopic mass function | **1.867 M☉** |
| Astrometric inclination | 67.0° |
| Corrected parallax | 0.21388 mas |
| Photocenter semimajor axis | 0.86075 mas |
| Nominal photocenter/dark amplitude | **0.996** |
| NSS companion mass | **7.52 M☉** |
| NSS flux ratio | 0.0024 |

The implied companion is approximately 6.56–7.53 M☉ over plausible primary estimates.

Serious vulnerabilities remain:

- The separate astrometric period is 2232 ± 142 days.
- The two orbital periods disagree at approximately 2.2σ.
- Four RV transits are deblended.
- The source lies very close to the Galactic plane.
- Its scan-angle diagnostic is elevated.
- The apparent darkness depends strongly on a 61.6 μas parallax correction.

At raw parallax the amplitude ratio becomes approximately 1.40. At a hypothetical −80 μas correction it becomes approximately 0.92.

**Next step:** Full raw AL+RV orbit, alternative periods, leave-one-visit-out tests, blue-light and luminous-triple analysis, then exact-ID novelty verification.

I would investigate this alongside HIP 50576.

### Opportunity #2 — Gaia DR4 1970157234485553024

An explicit LPV veto discarded this system.

- P = 971.852 d.
- i = 91.98°.
- f(M) = 1.123 M☉.
- Nominal M₂ ≈ 2.72 M☉.
- Photocenter/dark amplitude ≈ 0.969.

Inspect eclipse windows near J2010 + 1852.66 and 2824.51 days.

There are 13 deblended RVS transits and disagreement between the LIA and NSS eccentricities. Refit before promotion.

### Opportunity #3 — HIP 84142 and the IPD-only rejects

I found **30** low-primary-mass systems satisfying the other screening conditions while failing solely on the harmonic-amplitude requirement. Twenty-five were outside the original vetting pool.

HIP 84142 stands out.

- Gaia DR4 5980638644387991680.
- K3/4III.
- M₁ ≈ 2.06 M☉.
- PMa mass proxy 3.17 M☉.
- Δv_tan = 11.44 km/s.
- Acceleration significance ≈87.
- 33 accepted RV transits.
- Zero deblends and double-lined fraction.
- IPD harmonic amplitude ≈0.28.

Among 421 quiet comparison stars matched approximately in magnitude, color and ecliptic latitude, **25.4% have an equal or larger harmonic amplitude**.

That is insufficient evidence for a categorical rejection. Inspect raw scan-angle residuals and the competing astrometric solutions.

By contrast, HIP 16582's spectacular proxy of 25 M☉ coincides with an extreme Hipparcos proper-motion discrepancy and huge historical uncertainties. Treat it as a likely astrometric failure until the intermediate data establish otherwise.

---

## 11. HIP 58578 and HIP 6690 — New findings

### HIP 58578

The triple-versus-NS comparison contains an additional coupling error.

[step7, lines 299–356](code/wave8/track8A_rescue/step7_coupled_mist_xp_asteroseismology_murder_board.py#L299) obtains the companion masses along the light-ratio profile but does not enforce them when scoring the photometric twin models.

At l_G = 0.0231 the dynamically preferred masses are roughly 2.233 or 2.286 M☉ depending on parallax treatment. The proposed 1.08+1.08 pair totals 2.16.

When the mass and luminosity are tied together, independent refitting at M₁ = 1.822 produces:

| Parallax assumption | Dynamical Δχ², twin minus dark |
|---|---:|
| DR4 nominal correction | −14.8 |
| Zero correction | **+7.9** |

At the seismic primary mass, the two solutions move closer again.

I would retain the luminous-triple interpretation as a leading hypothesis. The published 2.5–4σ combined preference is unreliable.

**Best observation:** Resolved blue speckle around J2027.25, predicted separation approximately 39–41 mas, PA ≈149°, with expected ΔB around 3–3.3 mag. Follow with multi-night spectroscopy.

The target's cached Johnson V is **7.852**, rather than 7.54, which is approximately its Gaia G.

### HIP 6690 — A missed archival measurement already exists

The [cached archive receipt, lines 1094–1143](code/wave8/track8A_rescue/cache/step3b_archival_rvs_and_hip18880.json#L1094) contains:

- LAMOST DR7 ObsID **56101129**.
- 2012 September 30.
- RV = **+9.77 ± 2.58 km/s**.
- Exact matching Gaia DR2 identifier.
- S/N_r = 85.

Independent APOGEE-constrained solutions predict approximately **+20.6 to +23.3 km/s** at that epoch.

That is a potentially important discrepancy. The spectrum has peculiar targeting metadata, including galaxy targeting of a very bright star. Inspect the original spectrum, saturation, fiber identity, sky subtraction and local velocity calibration before incorporating it.

The independent 2027.75 predictions are:

| Dark M₂ | RV | Projected separation |
|---|---:|---:|
| 1.4 | +11.69 km/s | 174 mas |
| 1.6 | +11.51 km/s | 165 mas |
| 2.2 | +11.24 km/s | 151 mas |
| 3.0 | +10.90 km/s | 146 mas |

A single new RV will have limited discriminatory power. Speckle at PA approximately 13–17° and a calibrated RV series are considerably better.

A self-consistent 0.8+0.8 M☉ alternative fits well. Modeling a single 1.4 M☉ main-sequence companion as dark would be physically inconsistent.

Its Johnson V is **6.571**.

### Packet #02 — TYC 9420-878-1

Do not allow the higher-profile discoveries to consume this observing window.

I propagated the [cached alpha orbit](code/agy_alpha/wave4_packets/packet02_metrics.json).

| Epoch | Projected separation |
|---|---:|
| Late December 2026 | 56.2 mas |
| 2027.25 | 53.3 mas |
| 2027.50 | 50.0 mas |
| 2027.75 | 46.1 mas |
| 2028.00 | 41.5 mas |

The angular separation is declining. This is a genuinely time-dependent reason for a southern high-angular-resolution observation.

---

# 12. Fresh laptop-feasible discovery programs

I would start the following projects before launching another broad homogeneous BH sweep. The first three already produced interesting results using local data.

## A. Find hidden outer companions around solved inner binaries

**Highest strategic upside.**

The existing selection removes short-period NSS binaries. Those systems offer a powerful additional observable because the inner orbital solution can supply an estimate of the barycentric proper motion.

Compare that motion with HGCA, accounting for the largest possible inner photocenter contribution to the historical position difference.

I ran an exploratory pilot requiring well-measured inner periods below five years, reliable parallaxes, low primary masses, acceptable goodness of fit, clean multiplicity screening and modest proper motions.

Of **5,723 systems**, 14 had a conservative residual-motion score above six and residual tangential velocity above 2 km/s.

The most interesting examples include:

| HIP | Inner period | Residual velocity |
|---|---:|---:|
| **104377** | 1668 d | 4.63 km/s |
| **112727** | 1653 d | 4.27 km/s |
| **78090** | 1631 d | 3.95 km/s |
| **66081** | 195.6 d | 3.26 km/s |
| **56582** | 56.5 d | 3.14 km/s |
| 108551 | 99.9 d | 2.52 km/s |
| 48459 | 119.9 d | 2.35 km/s |

None appeared in the original 46-star vetting pool.

I particularly like **HIP 66081 and HIP 56582**, because the inner orbits are short relative to the Gaia window and are jointly astrometric-spectroscopic.

These are preliminary tertiary-companion candidates. The residual score is a screening statistic, not a calibrated Gaussian detection significance.

Fit the known inner orbit first, then search for long-term acceleration in both AL residuals and systemic RV. Check Hipparcos component assignment, perspective acceleration, historical blends and release-dependent calibration.

**Local resource requirement:** Existing HGCA and NSS tables plus a targeted epoch cache should fit comfortably within the requested budget.

## B. Quantify Gaia DR4 eclipsing-binary mass-ratio reliability

**Highest-confidence new population-level finding.**

I reproduced this result directly from the two local NSS orbital tables.

Select systems having separate EclipsingBinary and double-lined spectroscopic solutions with:

- Period agreement within 0.1%.
- At least 15 good secondary RV observations.
- Combined fractional K₁/K₂ uncertainty below 5%.

Allow for component-label reversal by folding ratios to min(q,1/q).

| Result | Count |
|---|---:|
| Matched systems | 100 |
| Disagreement by more than 2× | **35** |
| Disagreement by more than 10× | **8** |
| Ordinary SB2 subset disagreeing by more than 2× | 27/82 |

A second comparison against SB9 yielded 18/75 large discrepancies among photometric solutions and 0/40 in the joint EclipsingSpectroSB2 comparison.

The showcase case is **HIP 108478 / κ¹ Ind**.

- Photometric q = 0.0497 ± 0.0136.
- Gaia RV q = 0.8855.
- SB9 q ≈ 0.8941.

This is distinct from your previous ellipsoidal minimum mass-ratio investigation.

Selection effects are important because systems with separate solutions may be precisely those that failed joint modeling. Study partial eclipses, third light, inclination, cadence and morphology.

I would pursue this as a conditional reliability paper. The evidence does not yet establish a pipeline defect.

## C. Search for disappearing eclipses in compact hierarchical triples

**Best unconventional discovery opportunity.**

Gaia DR4 **5407740790666066816** has two independent solution types in the local `nss_multiple_orbits` catalog.

| Parameter | Astrometric | Spectroscopic |
|---|---:|---:|
| Inner period | 40.424 d | 40.438 d |
| Outer period | 846.97 d | 839.68 d |
| Inner inclination | 87.72° | — |
| Outer inclination | 55.37° | — |

Independent exploratory three-body integrations suggest the inner inclination could have crossed 90° and reached approximately 91.5° by mid-2026.

Under plausible radii, eclipses could weaken or disappear around 2027–2029.

The inclination uncertainty alone corresponds to several years of timing uncertainty. The catalog fits are time-averaged, and the spectroscopic fit quality is concerning.

Nevertheless, the prediction is wonderfully falsifiable.

Compare TESS and ASAS-SN eclipse depths by observing season, account for dilution and sampling, and reserve the latest season as a held-out test. A physically consistent detection of secular eclipse evolution would be a compelling result.

## D. Search for astrometric microlensing using the corrected epoch identity

Use the 1,360 local microlensing events as a starting list. Join only high-quality, long-timescale candidates to available epoch astrometry.

Test a jointly constrained photometric and astrometric lensing model against ordinary acceleration, binary orbital motion, variability-induced motion and scan-angle systematics.

Prioritize sources whose centroid trajectory is oriented and phased consistently with their photometric microlensing event.

A single credible lens-mass measurement would justify the project. Establish the availability and quality of the epoch data before undertaking broader downloads.

## E. Revisit high-velocity stars through orbital systemic velocities

The generic high-proper-motion HVS search is already heavily competitive, as your [Wave 7B Red-Team dossier](peer_review/wave7_redteam_7B.md) demonstrates.

A more differentiated approach would select well-constrained Gaia NSS systems with large **center-of-mass Galactic velocities** after removing orbital motion.

Look for:

- Compact-remnant binaries with unusually high systemic speeds.
- Runaway hierarchical triples.
- Systems combining eccentricity, abnormal abundances and substantial peculiar velocity.
- Genuine high-velocity stars whose instantaneous Gaia RV misclassified them.

Use the existing small orbital tables and targeted astrometry. Require robustness to parallax offsets, distance inference and Galactic potential.

I would rank this below the three quantitatively piloted projects.

---

# 13. Publication, priority and credit

## A. Correct two remaining identifier failures

These are important for the credibility of the entire program.

### The existing public verifier still corrupts identifiers

[verify_release_offline.py, lines 121–129](outputs/publication/github_release_repo/verify_release_offline.py#L121) converts IDs through unsafe numerical inference.

Independent inspection found:

- 23,495 genuinely distinct catalog IDs.
- 15,370 lost through the floating-point conversion.
- HIP 83714 absent from the corrupted set.
- The current positive control still passes.

### The repaired reader overcounts identifiers

[step1_rescreen_fixed_regex.py, lines 53–59](code/wave8/track8A_rescue/step1_rescreen_fixed_regex.py#L53) searches complete CSV rows for 16–19-digit strings.

This extracts approximately **17,590 fractional parts of decimal numbers from notes** and incorrectly counts them as source IDs.

The reported 41,085-ID exclusion list therefore needs correction to 23,495 exact IDs.

The good news is that the exact set still intersects 154 HGCA stars and the 95 additional historical exclusions remain valid.

Read only explicit identifier columns as strings and convert digit-only fields directly to integers.

A related issue affects the Kervella cache. Approximately 72,000 paired K22/HGCA identifiers differ in the characteristic manner of floating-point rounding. The current HIP-based join protects the main analysis. Future alias searches must use authoritative IDs.

## B. Priority claims require one more literature audit

The [Zenodo search implementation](code/wave8/redteam_8A/rt1c_zenodo_pulkovo_simbad_fast.py#L213) limits queries and file sizes, tolerates decoder failures and can return empty results on unsuccessful requests.

The cached Zhou & Gu [2612.21716 manuscript](code/agy_beta/literature/papers/2612.21716/main.tex#L298) explicitly describes machine-readable tables of 1,211 and 549 systems. The known-object CSV has only 29 rows explicitly tagged to that arXiv identifier. I did not find those complete supplementary tables in the local workspace.

HIP 18880 may fall outside their final follow-up selection because of unavailable LAMOST epochs, but the program overlaps enough to require the check.

Use wording such as:

> We found no earlier published interpretation of this system as a massive dark-companion candidate in the literature and catalogs searched through 2026 December 21.

Remove “unscooped” from manuscripts.

The 1999 CORAVEL paper already identifies HD 25140 as a spectroscopic binary. Your potential priority concerns the massive-companion interpretation and the independent dynamical solution.

## C. The released reproducibility package is incomplete

All 161 listed hashes in the inspected v1.3.0 package verified.

However, the archive contains just four Python files and 14 XML files. It omits the principal Wave 8 orbital fitting scripts and essential reproduction inputs for some archive-paper claims.

The current RNAAS ZIP and submission tarball do match the working manuscript and figure, which is good.

For the next release, include:

- Portable orbital fitting scripts and fixed input tables.
- A standalone HIP 18880 reproducer.
- The exact selection-funnel membership ledger.
- Runnable archive defect tests and the necessary XML evidence.
- The corrected physical light-ratio likelihood.
- An explicit correction history comparing v1.3.0 with the new version.
- Version-specific DOI and synchronized citation metadata.

Preserve the earlier records. A transparent correction history strengthens scientific credibility.

## D. Recommended publication sequence

| Priority | Action |
|---|---|
| 1 | Secure HIP 18880 optical spectroscopy and original CORAVEL observations |
| 2 | Investigate the imminent 5335816203220025216 conjunction |
| 3 | Release corrected, reproducible archive evidence |
| 4 | Submit the ESA metadata technical paper |
| 5 | Submit a tightly focused HIP 18880 RNAAS note |
| 6 | Pursue UV observations and a full refereed dynamical paper |
| 7 | Publish the selection-function and eclipsing mass-ratio studies separately |

**Suggested RNAAS title**

*HIP 18880 (HD 25140): Evidence for a Massive Unseen Companion in a Long-Period Eccentric Orbit from Hipparcos and Gaia DR4*

Keep the identification and orbital measurements central. Remove the unrelated population null from the introduction, move Swift operational details out of the manuscript, and replace numerical elimination rhetoric with explicit competing model predictions.

The archive paper is a natural `astro-ph.IM` contribution. Pursue endorsement in parallel with the revision if needed. A technical journal submission could provide a much stronger long-term credit record than further small repository findings.

For telescope allocation, HERMES is the immediate low-cost route. Larger northern facilities are appropriate for Packet #01. Southern speckle or equivalent high-resolution imaging is especially attractive for HIP 58578, HIP 6690 and Packet #02.

I would reserve ATel-style communications and director's discretionary time for observed changes or genuine time-limited tests. The eclipse and shrinking-apastron opportunities have stronger urgency arguments than a generic stable candidate.

Current deadlines, eligibility, telescope modes, publication charges, endorsement requirements and indexing arrangements remain externally unverified under your read-only restriction.

---

# 14. My recommended next 72 hours

| Order | Work |
|---:|---|
| 1 | Correct HIP 18880 CORAVEL plots and RV predictions |
| 2 | Prepare the revised HERMES request and Geneva epoch request |
| 3 | Search archival photometry for the two-eclipse interpretation of 5335816203220025216 |
| 4 | Extract raw epochs for **5865217647344332928, HIP 50576, HIP 84142 and HIP 54499** |
| 5 | Correct HGCA covariance interpretation and Wave 8C parallax profiling |
| 6 | Refit the ten unmodeled systems in the 38-star sample |
| 7 | Replace the RvsTwoBodyOrbit novelty claim with the empirical triple result |
| 8 | Add the exact microlensing identity and ApHot UCD defect |
| 9 | Repair the release verifier and identifier handling |
| 10 | Begin the 100-system photometric mass-ratio reliability study |

## Final scientific judgment

HIP 18880 is worth real telescope time. The orbital evidence for a massive companion is substantially stronger than the evidence identifying that companion as a single black hole.

Your greatest program-wide vulnerability is treating a successful mechanism for finding interesting stars as a calibrated mechanism for ruling out every alternative. Those require different validation experiments.

Your greatest competitive advantage is the combination of historical astrometry, raw Gaia epoch data and independent physical tests across multiple observing techniques.

I would invest most heavily in **HIP 18880, Gaia DR4 5865217647344332928, HIP 50576, the imminent eclipse opportunity, and the archive timing paper**. Those five projects provide a credible combination of discovery upside, observational urgency and robust publishable outcomes.

---

**SUPERSET_WORKER_DONE**

- **task:** `codex-readonly-review`
- **summary:** Completed independent scientific and strategic review. Reproduced HIP 18880's orbit, identified additional likelihood and selection defects, established new archive evidence, ranked overlooked candidates and piloted new discovery searches.
- **files:** none
- **checks:** Read-only manuscript, source, literature, JSON, Parquet, raw-epoch, orbital, photometric, population-screening and publication-archive checks. Eleven independent specialist reviews completed. No full posterior-chain reruns or external verification.
- **handoff:** Hold the current release claims pending the identified corrections. Prioritize the ranked observing targets and technical paper. No outstanding clarification is required. No repository modifications, commits, pushes, PRs, external requests, emails or submissions were made.