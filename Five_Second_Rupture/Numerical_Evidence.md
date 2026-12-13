# Does rupture history help after accounting for moment and rate?

**Observational pilot · 13 December 2026 · Yaozhong Shi, Caltech**

The full five-second history reduced test mean squared error in both SCARDEC reconstructions for quadratic ridge regression. The reduction depended on the model, the reconstruction and the final size of the earthquake. All eight simultaneous uncertainty bands crossed zero. The data leave open how much information is present at fixed moment and rate, and whether that information arises from the physical rupture or the reconstruction.

The short version for the [problem submission](Physics_Commons_Proposal.md) is under **How an answer can be checked**. All numbers below are calculations for the proposal. They are separate from the published results in the literature review.

## Which events entered the pilot?

We paired the average and optimal curves for each of 4,364 SCARDEC earthquakes with reference origins from 67,270 Global CMT records. The rule required a unique counterpart in both directions within 30 seconds and 100 km. Five events had no candidate and three had ambiguous associations. Of the 4,356 unique matches, 437 had insufficient coverage near five seconds and 510 had zero integrated rate from four to five seconds in at least one view. This left **3,409 events**. The median absolute time offset was 0.5 seconds and the median epicentral separation was 0.34 km among these retained matches.

The fitting period contained 2,368 events, validation 422 and testing 619. Test folds held 118, 138, 129, 97 and 137 events. For each fold we excluded its geographic cells from fitting and validation. Each test earthquake received a prediction from its own held-out fold. Its two reconstructions never counted as two earthquakes.

The population is selective. Before matching, 646 of 1,143 SCARDEC events below magnitude 6 passed the prefix checks (56.5%), compared with 355 of 361 from 7 to below 8 (98.3%). In 507 cases the average reconstruction passed while the optimal reconstruction had zero release in the last second. See [eligibility counts](evidence/scardec_qc.json) and [event manifest](evidence/matched/manifest.csv). SCARDEC header magnitudes serve only to describe this selection in the matched analysis.

## How large was the effect?

Values are test mean squared errors and their reductions in squared magnitude units. The state predictors use the logarithms of total moment and mean rate over the last second. The full regression adds ten half-second fractions of the total. The late regression adds fractions 5–10, keeping the state fixed.

| Reconstruction | Quadratic state | Quadratic full | Quadratic late | kNN state | kNN full | kNN late |
|---|---:|---:|---:|---:|---:|---:|
| Average | 0.03990 | 0.03383 | 0.03138 | 0.03777 | 0.03171 | 0.03478 |
| Optimal | 0.04277 | 0.03396 | 0.03736 | 0.03994 | 0.03935 | 0.03802 |

For full history versus the corresponding state-only model, the relative MSE reductions were **15.2% and 20.6%** with quadratic regression and **16.0% and 1.5%** with nearest neighbors. Removing early timing detail helped quadratic regression on the average curves and hurt it on the optimal curves. These comparisons do not identify a unique physical feature.

| History model | Gain vs quadratic state | Gain vs kNN state |
|---|---:|---:|
| Average, full | 0.00607 | 0.00393 |
| Average, late | 0.00852 | 0.00638 |
| Optimal, full | 0.00881 | 0.00598 |
| Optimal, late | 0.00542 | 0.00259 |

Resampling 120 occupied test cells jointly 10,000 times gave a common 95% band radius of 0.01268 across these eight comparisons. The smallest gain was **0.00259**, with a band of **[−0.01009, 0.01527]**. This is an approximate band for differences in fitted prediction errors, conditional on the fitted models. It does not give an interval for the nonnegative population quantity $D$. Training uncertainty, dependent neighboring cells, selection and inversion error can all affect interpretation.

### Which earthquakes accounted for the gain?

| Full quadratic history versus quadratic state | All 619 | 61 with $M_w\geq7$ | 558 with $M_w<7$ |
|---|---:|---:|---:|
| Average | 0.00607 | 0.08236 | −0.00227 |
| Optimal | 0.00881 | 0.07530 | 0.00155 |

The large earthquakes contributed most of the overall reduction. These groups use final magnitude, which would be unknown at five seconds. The subgroup numbers are descriptive and have no separate simultaneous coverage claim. The models never received final size as an input.

### What did we check?

- The [independent audit](evidence/audit.json) compared all 293,566,280 possible origin-time pairs and checked geographic distances using unit vectors. It reproduced every match and exclusion. Independent midpoint integration agreed with the piecewise-linear bin integrals to within $2\times10^{-15}$ relative error, with a 1 N m denominator floor.
- Replacing every post-cutoff amplitude, shifting those later times and adding a large sample just beyond five seconds left all 8,728 prefix checks unchanged. Replaying the two models reproduced all 2,476 prediction rows per model exactly. The original retrospective inversion could still carry later information into early samples.
- A separate diagnostic using scalar moments from SCARDEC itself retained 3,417 events, including 620 test events. Its full quadratic gains were 0.00539 and 0.00829. This changes both the label source and the eligible set. It shares the source inversion and cannot independently validate physical predictability. See [same-catalog results](evidence/same/quadratic.json).
- The [synthetic checks](README.md#reproduce-the-synthetic-tests) show that a size-dependent resolution limit can create a gain even with no physical dependence in the underlying early shape. The simulated limit is illustrative. Calibrating plausible inversion and onset errors remains part of the open problem.

## Reproduce the results

**Quick arithmetic check.** From the unzipped folder with NumPy installed, run `python check_evidence.py`. It uses [cell error totals](evidence/matched/cell_losses.csv) to reproduce the eight gains, the large-event breakdown and the simultaneous bands in [the quadratic report](evidence/matched/quadratic.json). The cell totals alone cannot validate the matching or training. The [kNN report](evidence/matched/knn.json) gives the additional nearest-neighbor comparisons.

**Input sources.** The exact pilot requires about 105 MB of compressed downloads. No continuous waveforms or GPU are needed. Save both files in the working folder.

1. [SCARDEC archive](https://scardec.projects.sismo.ipgp.fr/sourcefunction_archive_all.tar.bz2), 31.9 MB. The [IPGP database](https://scardec.projects.sismo.ipgp.fr/) lists the 23 October 2026 revision. See [Vallée and Douet (2016)](https://doi.org/10.1016/j.pepi.2016.05.012).
2. [D’Alessandro (2026), Zenodo v1.0.0](https://doi.org/10.5281/zenodo.21404515), 73.5 MB. Its table uses the combined 1976–2020 Global CMT file and 48 monthly files for 2021–2024. The source manifest accompanies the table. We used reference origins and recomputed magnitude from the scalar moment in dyne cm multiplied by $10^{-7}$ to obtain N m. The maximum discrepancy from the CSV magnitude was below $10^{-12}$. Cite the [Global CMT Project](https://www.globalcmt.org/), [Dziewonski et al. (1981)](https://doi.org/10.1029/JB086iB04p02825) and [Ekström et al. (2012)](https://doi.org/10.1016/j.pepi.2012.04.002).

The later combined NDK release through 2025 was unavailable for direct comparison. Use the archived table for this exact pilot. Treat the combined release as a separate replication and compare manifests. The extraction script checks both archive hashes before writing. If an archive changes, record its version and rebuild separately.

**Full replay.** Use a fresh output directory and Python 3.12 with NumPy 2.3.5. Only the source curves and catalog table are extracted. The included code reads the supplied archives as data.

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python unpack_pilot.py sourcefunction_archive_all.tar.bz2 multiscale_structural_transition_framework_v1.0.0.zip data
python prepare.py data/SCARDEC data/gcmt_1976_2024.csv observations --pilot-csv
python scardec_qc.py data/SCARDEC > observations/quality.json
python evaluate.py observations/events.npz evidence/matched/knn.csv --write-example > observations/knn.json
python evaluate.py observations/events.npz evidence/matched/quadratic.csv --trusted-model quadratic.py > observations/quadratic.json
python check_evidence.py --rebuild observations/events.npz --table observations/rebuilt.csv
python audit_pilot.py data/SCARDEC data/gcmt_1976_2024.csv observations --predictions evidence/matched > observations/audit.json
python -m unittest -v
```

The two existing CSV files are checked against newly fitted predictions. The replay tolerates absolute differences up to $10^{-8}$. The pilot used one numerical thread. From the prepared event table, the quadratic run took about 1.3 seconds and the kNN run 3.8 seconds, each including scoring and bootstrap. These measurements exclude extraction, preparation, auditing and independent research by a solver.

The quadratic model standardizes each training column, adds every distinct degree-two product including squares, and standardizes the expanded columns. It minimizes MSE plus the penalty times squared coefficient norm, with an unpenalized intercept. Validation selects the best of 0.0001, 0.001, 0.01, 0.1 and 1. Both scaling and coefficients are refitted on the combined training and validation data for each fold. The kNN settings and splits are defined in [README.md](README.md). The pilot test period has now been examined. Report any further exploratory use of these outcomes.

**Optional same-catalog check**

```bash
python same_catalog.py data/SCARDEC same
python evaluate.py same/events.npz same/quadratic.csv --trusted-model quadratic.py > same/quadratic.json
python evaluate.py same/events.npz same/knn.csv --write-example > same/knn.json
```
