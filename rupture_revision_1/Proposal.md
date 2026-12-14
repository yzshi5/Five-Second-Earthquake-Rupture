# Does rupture history improve earthquake magnitude estimates at five seconds?

## Field

Geophysics — earthquake source physics and statistical seismology

## Statement

Two earthquakes release about the same seismic moment in the first five seconds. They also have similar moment rates in each half of the fifth second and similar peak rates so far. One starts with a strong pulse. The other grows gradually. Does the timing of release in the first four seconds help predict their final magnitudes?

Use the 1992–2024 SCARDEC earthquakes with both average and optimal source time functions. Match each event to a unique Global CMT reference origin within 30 seconds and 100 km, requiring uniqueness in both directions. Use the published SCARDEC clock without realigning the curves. Its zero may differ from physical nucleation. In both reconstructions require coverage from 0 to 5 seconds with gaps at most 0.25 seconds, including the endpoints, and positive moment release in the fifth second.

For each reconstruction, let $r(t)$ be the moment rate in N m/s obtained by clipping negative samples to zero, interpolating linearly within the window and extending the nearest retained value to either endpoint. For $j=1,\ldots,10$, define the half-second moments $q_j$, cumulative moment $Q$, peak bin rate so far $P$, state $S$ and normalized history $H$ by

```math
\begin{aligned}
q_j &= \int_{(j-1)/2}^{j/2} r(t)\,dt, &
Q &= \sum_{j=1}^{10} q_j, &
P &= \frac{\max_{1\le j\le10}q_j}{0.5\,\mathrm{s}},\\
S &= (Q,q_9,q_{10},P), &
H &= (q_1,\ldots,q_{10})/Q.
\end{aligned}
```

Let $Y=M_w=(2/3)(\log_{10}M_0-9.1)$, where $M_0$ is the Global CMT scalar moment in N m. For a new earthquake from the same eligible population as the 2019–2024 test events, estimate or bound the reduction in optimal mean squared error

```math
D = \mathbb{E}\left[\left(\mathbb{E}[Y\mid S,H]-\mathbb{E}[Y\mid S]\right)^2\right].
```

Report $D$ separately for each reconstruction. The primary question concerns information in the published source histories. Attributing that information to rupture physics requires independent evidence.

## Best known result

Zeng et al. (2025) [5] reported that roughly five seconds of source history could distinguish events of $5.5\leq M_w\leq7$ from larger events. They trained on fractions of total rupture duration and excluded events shorter than ten seconds. Meier et al. (2021) [3] showed how duration selection can produce apparent growth trends.

Münchmeyer et al. (2022) [4] already included current acceleration and peak rate to date in their predictors. They also showed how limited dynamic range can create apparent predictive skill. Lara et al. (2026, preprint) [6] found little discrimination in the first seconds of multistation waveforms. The question here is how much earlier timing adds after the fifth-second change and the peak so far are known, using the same fixed cutoff and paired population in both SCARDEC reconstructions.

## Why it matters

A rising rupture and a decaying rupture can have the same average moment rate during the fifth second. If this difference accounts for most of the gain, an apparent benefit of the full history could come from the current rupture state. Any remaining gain could reflect earlier rupture evolution, the choice of time zero or the source inversion.

## How an answer can be checked

### Reconstruct the paired sample

Use the revised SCARDEC release dated 23 October 2026 [1] and the 1976–2025 standard Global CMT catalog [2]. Freeze the catalog versions and matching manifest before fitting. Match by reference origin time and epicenter before screening curves. Do not match by magnitude or use centroid time. Require exactly one candidate on each side. Reproduce the earlier pilot with the archived Global CMT table [7] and report any differences when using the combined NDK release.

Discard samples outside $[0,5]$ seconds before interpolation. Require at least two samples with finite rates and strictly increasing times. Reject gaps over 0.25 seconds including the endpoint gaps. Clip negative rates to zero, interpolate linearly and extend the nearest retained rate to each endpoint. Require $q_9+q_{10}>0$ in both curves. Keep a zero in either individual bin. Never use final duration, the eventual peak, final magnitude or post-cutoff samples to select or normalize predictors. Save IDs, hashes and exclusion reasons.

### Separate the sources of predictive gain

Fit four nested predictors to exactly the same events, separately for the two reconstructions. Use the same tuning budget at each stage.

| Stage | Information | Role in the comparison |
|---|---|---|
| 0 | $Q$ and $R=(q_9+q_{10})/(1\,\mathrm{s})$ | Average rate alone cannot distinguish a rise from a fall. |
| 1 | $Q,q_9,q_{10}$ | Compare 0 to 1 for the change in rate during the fifth second. |
| 2 | $S=(Q,q_9,q_{10},P)$ | Compare 1 to 2 for the peak rate so far. |
| 3 | $S,H$ | Compare 2 to 3 for the remaining timing information from 0 to 4 seconds. |

The difference of the two half-second rates divided by 0.5 seconds is a proxy for acceleration. A falling rate with the last bin below the running maximum indicates decline from an observed peak. We cannot know at five seconds whether the eventual peak has passed. Peak height is assigned to stage 2 even when the peak was early. Its timing can still contribute at stage 3.

Let $\mu_k$ be the population conditional mean given the information at stage $k$. Under squared loss, the optimal gain from stage 0 to stage 3 is the sum of $\mathbb{E}[(\mu_k-\mu_{k-1})^2]$ for $k=1,2,3$. The last term is $D$. This allocation depends on the order in which information is added.

For each successive pair, report the earlier model's squared error minus the later model's squared error, averaged over test events. Report the total from 0 to 3 and verify that it equals the sum of the three increments. The primary comparison is **2 to 3**. Since $Q,q_9,q_{10}$ are fixed, only the arrangement of the first eight bins can add information.

### Estimate uncertainty and connect prediction to the target

Use SCARDEC origin years and 10° cells indexed from 90° S and 180° W. For zero-based latitude and longitude indices $i,j$, the fold is $(i+2j)\bmod 5$. For each held-out fold, fit on 1992–2014 and validate on 2015–2018 in the other folds. Refit on those two periods together and test on that fold in 2019–2024. Keep both views of an event together. Exclude dates, IDs, coordinates, magnitude headers and later samples from the model inputs. Disclose prior inspection of test outcomes.

Report prediction errors, event-level predictions, the three increments and the total for both views. Include quadratic ridge and uniform nearest neighbors as reproducible comparators. Resample the occupied test cells jointly 10,000 times, carrying all predictions for each event together. For the pilot's 16 comparisons use the 95th percentile of the largest absolute change across comparisons as a common band radius. Report $M_w\geq7$ separately as a descriptive subgroup.

For a fixed fitted pair, let $e_2,e_3$ denote their respective mean squared deviations from the population conditional means. Then the population risk reduction is $D+e_2-e_3$. A solution must justify how it estimates or bounds this approximation error difference, or show quantitatively why the data cannot establish a tighter bound. Calibrate uncertainty with simulations and refitting. The cell bands alone only measure variability for fixed fitted predictions.

### Checks for reconstruction artifacts and physical claims

1. **Check the cutoff and the null.** Replace all later amplitudes and perturb later timestamps without moving them into the window. Require identical bins and predictions within numerical tolerance. Simulate both still-rising and post-peak decaying ruptures. Under the null, future size may depend on $S$ but the detailed early pattern carries no further information. Repeat with a planted history effect and a peak-dependent observation limit. Report bias, false-positive rate at nominal 5%, coverage of 95% intervals and power over repeated runs.
2. **Test the published clock and inversion separately.** Use training events to constrain peak-relative onset thresholds against independent arrival-time picks and early-to-peak amplitude ratios. Use finite-fault synthetics with known true histories, realistic noise and station coverage. Compare independent timing versus a peak-relative onset, crossed with true integrated moment rate versus a point-source reconstruction. Apply the same inferred time shift to both views. Rebuild eligibility and all fits, and also report the common-event subset. Validate calibration on separate events. Report each effect and the interaction. Whole-event peaks are allowed only in a separate observation experiment.
3. **Require independent evidence for a physical interpretation.** The catalog result can stand on its own. For a physical claim, repeat the stage 2 to 3 comparison on a matched sample using independently timed, non-SCARDEC finite-fault histories or waveform-derived histories. Document any shared observations. Predefine the cohort, the observation models and the uncertainty procedure. Require positive simultaneous lower 95% limits for the residual gain in both SCARDEC views and the independent reconstruction on that cohort, and a gain beyond the simultaneous 95% envelope generated by calibrated artifact-only nulls. If an artifact model can reproduce the gain, the external data are insufficient or the calibrations fail, leave physical attribution unresolved. Passing these checks supports a physical interpretation under the stated assumptions.

### Revised pilot evidence

The archived Global CMT table [7] gave the same 3,409 eligible earthquakes as the original pilot. The test sample contains 619 events in 120 cells, including 61 with $M_w\geq7$. This is a retrospective revision on a previously examined test period. All entries below are reductions in mean squared error in squared magnitude units. Positive numbers favor adding the indicated information.

| Model and reconstruction | Fifth-second change | Peak so far | Remaining 0–4 s history | Total |
|---|---:|---:|---:|---:|
| Quadratic ridge, average | +0.00593 | +0.00270 | +0.00237 | +0.01099 |
| Quadratic ridge, optimal | +0.00548 | +0.00183 | +0.00367 | +0.01098 |
| Nearest neighbors, average | +0.00637 | −0.00152 | +0.00053 | +0.00537 |
| Nearest neighbors, optimal | +0.00366 | −0.00088 | −0.00576 | −0.00297 |

The common band radius was 0.00914. All four bands for the remaining history gain included zero. The two quadratic gains were concentrated among larger earthquakes. Replacing later samples left all 9,904 predictions unchanged. This check cannot remove information already introduced by the published inversion.

With 2,500 rising and 2,500 decaying synthetic ruptures, the quadratic model gained about 0.030 from splitting the fifth second even when the remaining history had exactly zero population gain. Under that null the estimated remaining gain was near zero. Introducing an illustrative observation floor tied to the eventual peak produced a remaining gain of about 0.01545. These simulations demonstrate a possible bias. They do not calibrate the SCARDEC inversion or establish a physical mechanism.

## Sources

1. Vallée and Douet (2016), [SCARDEC database and method](https://doi.org/10.1016/j.pepi.2016.05.012). [Revised source time functions](https://scardec.projects.sismo.ipgp.fr/), release dated 23 October 2026. See [§3.3 on the time origin](https://www.ipgp.fr/~vallee/PUBLICATIONS/2016_Vallee_Douet_SCARDECdatabase_PEPI.pdf).
2. [Global CMT standard catalog](https://www.globalcmt.org/CMTfiles.html), 1976–2025 NDK file. [Dziewonski, Chou and Woodhouse (1981)](https://doi.org/10.1029/JB086iB04p02825) and [Ekström, Nettles and Dziewonski (2012)](https://doi.org/10.1016/j.pepi.2012.04.002).
3. Meier et al. (2021), [Apparent earthquake rupture predictability](https://doi.org/10.1093/gji/ggaa610), especially §4 and Fig. 5.
4. Münchmeyer et al. (2022), [A probabilistic view on rupture predictability](https://doi.org/10.1029/2022GL098344), especially the predictor definitions, Fig. 4 and supporting information on onset times and dynamic range.
5. Zeng et al. (2025), [Whether and when large earthquake magnitudes can be determined from rupture onsets](https://doi.org/10.1029/2025JH000801), especially §§2–3.
6. Lara, Johnson and Johnson (2026), [How quickly can we know the final magnitude for large earthquakes?](https://arxiv.org/abs/2612.15978), preprint. See the opening paragraph on [page 1](https://arxiv.org/pdf/2612.15978#page=1) for the open question.
7. D’Alessandro, A. (2026). [A Multiscale Statistical Framework for Detecting Structural Transitions in Global Earthquake Occurrence: Code, Data, and Reproducibility Package](https://doi.org/10.5281/zenodo.21404515). Zenodo, version 1.0.0. We used the processed Global CMT catalog (gcmt_1976_2024.csv) from this repository for our preliminary numerical experiments.

## Materials

[Revised analysis and reproducibility instructions](README.md)

## Tools used

We used GPT-6.3 Astra Max with Codex to develop and test the Python and NumPy analysis, run the paired pilot and synthetic controls, and help draft the proposal.
