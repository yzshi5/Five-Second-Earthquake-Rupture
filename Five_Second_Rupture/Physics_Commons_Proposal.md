# [New problem] Does rupture history improve earthquake magnitude estimates at five seconds?

## Field

Geophysics — earthquake source physics and statistical seismology

## Statement

Consider two earthquakes that have released the same seismic moment by five seconds and have the same mean moment rate over the last second. One accelerated smoothly. The other released much of that moment in an early pulse and then accelerated again. **Does the difference in their histories tell us which earthquake will grow larger?**

Determine how much the time history of moment release improves estimates of final moment magnitude $Y=M_w$ after accounting for these two measures of the current rupture state. Establish how much of any improvement can be distinguished from effects of the source inversion.

**Observable.** Use the revised SCARDEC source time functions for 1992–2024 [1] and final magnitudes calculated separately from the standard Global CMT scalar moments [2]. Use the time coordinate in each published curve. Five seconds on this clock need not correspond exactly to five seconds after physical nucleation. Treat SCARDEC's average and optimal reconstructions as paired measurements of one earthquake.

For moment rate $r(t)$, let $q_j$ be the moment released during half-second interval $j$ of the first five seconds. Define

$$
Q=\sum_{j=1}^{10}q_j,\qquad R=\frac{q_9+q_{10}}{1\,\mathrm{s}},\qquad S=(Q,R),\qquad H=(q_1,\ldots,q_{10})/Q.
$$

For each reconstruction, consider a new earthquake drawn from the same eligible population as the test events. The target is the gain in predicting the **conditional mean** of its final magnitude,

$$
D=\mathbb E\!\left[\left(\mathbb E[Y\mid S,H]-\mathbb E[Y\mid S]\right)^2\right].
$$

This is the decrease in optimal mean squared prediction error from knowing the history. A positive value would mean that the two state variables miss a systematic feature of the reconstructed rupture. The question is whether such a feature survives changes in reconstruction and plausible errors in measuring the early signal.

**Population and clock.** Use all mutually unique SCARDEC–Global CMT matches within 30 s and 100 km of the reference origins, without matching on magnitude. Use $M_w=(2/3)(\log_{10}M_0-9.1)$ with $M_0$ in N m. Cut each series to $[0,5]$ s before interpolation. Require finite values at strictly increasing times with no gap exceeding 0.25 s including boundary gaps. Clip negative rates to zero, interpolate linearly, hold the nearest retained sample to each endpoint, and integrate the bins. Require $R>0$ in both reconstructions. This targets events with measurable release in the last second. Do not select or normalize by final duration, peak rate, or final size.

**Evidence sought.** Estimate or bound $D$ under explicit assumptions. Address estimation error in the state-only model, since an inadequate model can make history look useful even when $D=0$. Identify which feature of the history carries any gain, or quantify how large a gain remains compatible with the data. Show how the interpretation changes under plausible timing and amplitude-resolution errors. A convincing demonstration that two physically distinct explanations fit the observations equally well would also advance the problem. Limit conclusions to retrospective source histories unless independent observations available in real time support a stronger claim.

## Best known result

Zeng et al. (18 December 2025) [5] reported that roughly five seconds of source history could distinguish earthquakes of $5.5\leq M_w\leq7$ from larger events. They trained on fractions of total rupture duration and excluded events shorter than ten seconds. Their result does not isolate what the history adds at fixed $Q$ and $R$.

Meier et al. (2021) [3] showed how duration selection can produce spurious growth trends. Münchmeyer et al. (2022) [4] reproduced apparent early predictive skill by restricting the dynamic range of source time functions. Lara et al. (10 December 2026, preprint, p. 1) [6] describe onset determinism as unresolved and find little discrimination in the first seconds of multistation waveforms. I found no published estimate of $D$ under the paired, fixed-time comparison above.

## Why it matters

Two ruptures can release the same amount of moment at different stages of their growth. If that history predicts subsequent release, rupture models based only on current moment and rate miss a measurable aspect of rupture evolution. If the apparent gain comes from how source histories are reconstructed, early-warning studies need to account for that bias before interpreting it as evidence about rupture physics [3–6].

## How an answer can be checked

Submit an event manifest with exclusion reasons and input hashes, executable analysis, one prediction for each model, held-out event and condition, and a short argument connecting the measured effects to $D$ and its physical interpretation. Use only $S$ or $(S,H)$ as model inputs. Use identical events and independent fits for each reconstruction. Keep identifiers, dates, locations, magnitude headers and post-cutoff samples outside the predictor.

1. **Hold out time and geography.** Use the SCARDEC origin year and epicenter. Index 10° latitude and longitude cells from $(-90^\circ, -180^\circ)$ with zero-based indices $i,j$ and assign fold $(i+2j)\bmod 5$. For each test fold in 2019–2024, use the other folds in 1992–2014 for fitting and 2015–2018 for validation. Freeze choices before testing. Keep both reconstructions of an event together.
2. **Isolate the contribution of history.** For each reconstruction, train the proposed method with and without history under the same tuning budget. Also compare against uniform nearest-neighbor regression on the standardized logarithms of $Q$ and $R$, with $k$ chosen from $5,10,20,40,80$ by validation mean squared error. Break ties toward smaller $k$ and refit on the combined fitting and validation sets. Repeat after removing the first four history fractions while keeping $S$ fixed. This removes early timing detail while retaining total release.
3. **Measure the gain.** For each of the eight comparisons, report the test-event mean of $(Y-\hat Y_{\rm state})^2-(Y-\hat Y_{\rm history})^2$. Report the smallest gain and uncertainty. Resample occupied test cells jointly 10,000 times, preserving paired predictions, and use the 95th percentile of the maximum absolute change across comparisons as a common band radius. These bands condition on the fitted predictions. Positive lower endpoints throughout support a robust gain for these models. Also report results for $M_w\geq7$ and the number of such events.
4. **Challenge the interpretation.** Perturb all post-cutoff samples and verify that inputs and predictions stay unchanged. Test the pipeline on simulated ruptures where history has no extra information given the state, then introduce a size-dependent resolution limit. Compare the resulting gains to the data. Quantify sensitivity to timing errors and justify the error model using observations or source-inversion studies [1,3,4].

A program can reconstruct the matches, check the cutoff, replay the fits, and recompute every gain and interval. Expert review should assess the observation model and the argument connecting predictive performance to physics. For fitted state and history models with squared deviations $e_S,e_H$ from their respective conditional means (averaged over the target population), the population risk difference equals $D+e_S-e_H$. A solution should account for this gap. An informative bound or a demonstrated ambiguity is a valid outcome even when the measured gain is small.

**Preliminary numerical evidence from the proposer.** We matched the revised SCARDEC curves [1] to reference origins in an archived Global CMT table [7] and recomputed $M_w$ from scalar moment. Of 4,364 earthquakes, 5 had no match, 3 had ambiguous matches and 947 failed the five-second checks. Of the 3,409 retained events, 619 fell in the 2019–2024 test period across 120 spatial cells, including 61 events with $M_w\geq7$.

We fitted quadratic ridge regression on the logarithms of $Q,R$ with and without the ten history fractions. We standardized inputs and then standardized the linear and quadratic terms, including interactions, on fitting data. We minimized MSE plus a penalty on the squared coefficient norm, leaving the intercept free. Validation selected the penalty from $10^{-4},10^{-3},10^{-2},10^{-1},1$ for each fit. The table gives test mean squared errors in squared magnitude units.

| SCARDEC reconstruction | State only | State and history | MSE reduction |
|---|---:|---:|---:|
| Average | 0.03990 | 0.03383 | 15.2% |
| Optimal | 0.04277 | 0.03396 | 20.6% |

The smallest gain across the eight comparisons for quadratic history predictors was $0.00259$, with an approximate simultaneous 95% band of $[-0.01009,0.01527]$. All eight bands included zero. Large events accounted for most of the quadratic model’s full-history gain. For the average reconstruction the gain was $0.08236$ for $M_w\geq7$ and $-0.00227$ below 7. This split uses final magnitude and is descriptive. Perturbing all samples after five seconds left predictions unchanged. In a synthetic control, imposing a size-dependent resolution limit on otherwise uninformative early shapes also produced a gain. The physical interpretation remains open. Disclose any use of these pilot results in model selection.

## Sources

1. Vallée and Douet (2016), [SCARDEC database and method](https://doi.org/10.1016/j.pepi.2016.05.012). [Revised source time functions](https://scardec.projects.sismo.ipgp.fr/), release dated 23 October 2026.
2. [Global CMT standard catalog](https://www.globalcmt.org/CMTfiles.html), 1976–2025 NDK file. [Dziewonski, Chou and Woodhouse (1981)](https://doi.org/10.1029/JB086iB04p02825) and [Ekström, Nettles and Dziewonski (2012)](https://doi.org/10.1016/j.pepi.2012.04.002).
3. Meier et al. (2021), [Apparent earthquake rupture predictability](https://doi.org/10.1093/gji/ggaa610), especially §4 and Fig. 5.
4. Münchmeyer et al. (2022), [A probabilistic view on rupture predictability](https://doi.org/10.1029/2022GL098344), especially Fig. 4 and supplementary Figs. S6–S7.
5. Zeng et al. (2025), [Whether and when large earthquake magnitudes can be determined from rupture onsets](https://doi.org/10.1029/2025JH000801), especially §§2–3.
6. Lara, Johnson and Johnson (2026), [How quickly can we know the final magnitude for large earthquakes?](https://arxiv.org/abs/2612.15978), preprint. See the opening paragraph on [page 1](https://arxiv.org/pdf/2612.15978#page=1) for the open question.
7. D’Alessandro (2026), [Global CMT data in the earthquake occurrence reproducibility package, v1.0.0](https://doi.org/10.5281/zenodo.21404515). The pilot used the 1976–2024 CSV derived from standard NDK files. Check for catalog revisions when comparing with the combined release [2].

## Tools used

We used GPT-6.3 Astra Max with Codex to review the literature, formulate the problem, develop the Python and NumPy verification prototype, run synthetic controls and the observational pilot, and draft the proposal.

## Contributors

Yaozhong Shi | California Institute of Technology | | | proposer
