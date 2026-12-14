# Does earlier rupture history still help at five seconds?

[Revised proposal](Proposal.md) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/853#issuecomment-7696050481) · [Results](evidence/observed.json) · [Event predictions](evidence/predictions.csv)

**The first four seconds gave a small additional gain for quadratic ridge regression after controlling for the latest change in moment rate and the peak rate so far. The uncertainty bands included zero.** Nearest neighbors gave different results in the two reconstructions. These comparisons leave the optimal gain $D$ unresolved.

This directory supersedes the two-state comparison in the [original pilot](https://github.com/yzshi5/Five-Second-Earthquake-Rupture/tree/fec750e84148af387922550808f3225b1442a5ac/Five_Second_Rupture). Both analyses use the same earthquake IDs, published clocks, time periods, geography, tuning grids and Global CMT labels. The full model now receives explicit state variables alongside the earlier timing features, so the total fitted gain can change. The revised analysis is exploratory. Earlier results for 2019–2024 were already public.

## What the predictors know

For one published curve let $q_j$ be the moment in half-second bin $j$, $Q$ the total through five seconds, $L=q_9+q_{10}$ and $B=\max_{1\leq j\leq10} q_j$. Thus the fifth-second mean rate is $L/(1\,\mathrm{s})$ and the peak half-second rate to date is $P=B/(0.5\,\mathrm{s})$.

| Column in the prediction file | New inputs, added to all previous inputs |
|---|---|
| `mean` | Base-10 logarithms of $Q$ and the mean rate in the fifth second, in SI units |
| `split` | Signed contrast $(q_{10}-q_9)/L$, which recovers both final bins together with $L$ |
| `peak` | $B/Q$ and an indicator that $q_{10}<B$ |
| `history` | The first eight $q_j/Q$ values with their within-event mean subtracted |

The contrast remains finite when either last bin is zero. The last indicator is a deterministic function of the state. It records a fall below the running maximum, including cases where a second pulse has begun. It does not establish the eventual peak time. The mean subtracted from the eight fractions equals $(1-L/Q)/8$, so all ten normalized fractions are recoverable. The final stage cannot gain merely by receiving the two most recent fractions as new inputs.

For nested information sets, the squared-loss risk difference of successive population conditional means equals the expected square of their difference. Orthogonality makes these gains additive. The primary estimand $D$ is the last increment. Fitted risk differences also include the difference in the two predictors' approximation and estimation errors. They can be negative. The observed differences and their conditional bands cannot by themselves bound $D$.

## Results on the same 619 test earthquakes

The [manifest](evidence/manifest.csv) includes 4,364 paired events, five unmatched origins, three ambiguous cases and 947 events failing the five-second screens. There are 2,368 training, 422 validation and 619 test events before the spatial exclusions for each fold. Both reconstructions have 211 test events with a rising last half-second and 408 with a falling one. The last bin is below the largest earlier bin for 461 average and 477 optimal reconstructions.

| Model and view | Mean MSE | Split MSE | Peak MSE | History MSE | Peak minus history | Joint band for that difference |
|---|---:|---:|---:|---:|---:|---:|
| Quadratic, average | 0.03990 | 0.03397 | 0.03127 | 0.02891 | +0.00237 | [−0.00678, +0.01151] |
| Quadratic, optimal | 0.04277 | 0.03729 | 0.03547 | 0.03180 | +0.00367 | [−0.00548, +0.01281] |
| Nearest neighbors, average | 0.03777 | 0.03139 | 0.03292 | 0.03239 | +0.00053 | [−0.00862, +0.00967] |
| Nearest neighbors, optimal | 0.03994 | 0.03628 | 0.03716 | 0.04291 | −0.00576 | [−0.01490, +0.00339] |

All values use squared magnitude units. Differences use unrounded MSEs. Among the 61 events with final $M_w\geq7$, the quadratic residual gains were +0.05162 and +0.06951 for the average and optimal curves. Below 7 the gains were −0.00302 and −0.00353. This is a descriptive split by outcome. The predictor does not receive that outcome.

The models are fitted separately for each view and each stage. Quadratic ridge uses standardized inputs, all degree-two products including squares, and a second training-set standardization. It minimizes MSE plus a penalty on the squared coefficients, leaving the intercept free. Validation selects the penalty from 0.0001, 0.001, 0.01, 0.1 and 1. Uniform nearest neighbors uses standardized Euclidean distance and chooses from 5, 10, 20, 40 and 80 neighbors. Ties favor the first choice. The selected model is refitted on training and validation events in the other geographic folds. See [models.py](models.py), [quadratic.py](quadratic.py) and [nested.py](nested.py).

To quantify sampling variability for these fitted predictors, we jointly resampled the 120 occupied test cells with replacement 10,000 times, seed 512. The higher 95th percentile of the largest absolute deviation across 16 comparisons was 0.009145. These comparisons cover three increments and the total, two views and two model families. Bootstrap means use the resampled event count. These bands condition on the fitted models and assume an adequate geographic resampling unit. Spatial dependence across cells and model-fitting uncertainty remain concerns.

## Mixed growth and decay controls

[simulate.py](simulate.py) generates 5,000 paired events per case. Exactly half grow through bin 10. Half peak in bin 7 and decay through bin 10. Both groups have the same distribution of $Q$ and $L/Q$. The split of $L$ is 44% then 56% for growth and 56% then 44% for decay. For decay, the peak fraction is 0.22 or 0.27. The final moment always exceeds $Q$. The group labels are used only for diagnostics.

At fixed state the residual in magnitude is a fair random sign times $a=\log_{10}(12/3.5)/3$ in the growing group and $b=\log_{10}(2)/3$ in the declining group. In the null, earlier timing varies independently of that sign. In the planted case, early timing reveals it. In the artifact case we start with the null, censor the first bin when it falls below 1.5% of the whole-event peak bin and redistribute the unresolved moment over bins 2–6. With the chosen continuations, censoring reveals the positive sign in the growing group alone. This operation preserves $Q,q_9,q_{10},P$. The threshold and redistribution are illustrative choices.

| Control | Exact population $D$ | Fitted average gain | Fitted optimal gain |
|---|---:|---:|---:|
| Mixed null | 0 | −0.000068 | −0.000094 |
| Planted timing signal | $(a^2+b^2)/2=0.020943$ | +0.020613 | +0.020614 |
| Peak-dependent observation floor | $a^2/2=0.015908$ | +0.015453 | +0.015453 |

These [synthetic results](evidence/controls.json) use quadratic regression with the same split and tuning procedure, seed 9623. There are 425 rising and 452 decaying test events. Both synthetic views reduce MSE by about 0.02971 when the fifth second is split under the null. This demonstrates that the original baseline can miss information about growth even with $D=0$. The observation floor is a resolution example. It does not simulate the full SCARDEC processing chain. A single run cannot establish coverage or error rates.

## Published time zero and physical interpretation

[The SCARDEC method, section 3.3](https://www.ipgp.fr/~vallee/PUBLICATIONS/2016_Vallee_Douet_SCARDECdatabase_PEPI.pdf) sets the clock using the first significant release of the optimal reconstruction. [Münchmeyer et al.](https://doi.org/10.1029/2022GL098344) discuss peak-relative timing and limited dynamic range. Neither source supplies an exact universal onset rule for the present analysis.

The [timing diagnostic](evidence/onset.json) uses only the 2,368 included events from 1992–2014, pooled across geography. All optimal reconstructions have zero clipped rate at the published zero. For 2,333 of them, the next sample reaches at least 2% of the eventual peak. The median first-sample fraction is 2.75%. For 2,357 average curves there is some positive release at negative times. These are features of the files. They do not establish a 2% threshold or measure physical onset. This separate diagnostic alone uses whole-event peaks from observed curves. Its outputs never enter prediction, event selection or tuning.

The [cutoff audit](evidence/audit.json) independently recomputes matches, integrates bins by segment midpoints and tests all 8,728 curves. Altering later times and amplitudes and adding a large sample just after five seconds yielded exactly the same 9,904 fitted predictions. It cannot rule out inversion effects already present in the published prefix.

The [proposal](Proposal.md) requires independent clock anchors, point-source observation controls and a matched non-SCARDEC replication before making a physical claim. A future study should calibrate the timing and smoothing model on fitting data only, lock it before validation, and check timing errors, early-to-peak fractions and the eligible proportion by size on independent validation events. Reject observation models that fail those checks. If none is adequate, report that calibration failed. No independent finite-fault or waveform validation has been performed here.

## Reproduction

Run from this directory with Python 3.12 and NumPy 2.3.5. For offline verification of the event-level arithmetic, the nested features and the synthetic design, run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check_revision.py
python nested.py replay --controls
```

For the exact observational pilot, obtain the [SCARDEC release](https://scardec.projects.sismo.ipgp.fr/) and the [archived Global CMT table](https://doi.org/10.5281/zenodo.21404515). The two downloads are about 105 MB combined. Run in a fresh directory for the data outputs. The extraction script verifies both archive hashes before use.

```bash
curl -fL 'https://scardec.projects.sismo.ipgp.fr/sourcefunction_archive_all.tar.bz2' -o scardec.tar.bz2
curl -fL 'https://zenodo.org/records/21404515/files/multiscale_structural_transition_framework_v1.0.0.zip?download=1' -o gcmt.zip
python unpack_pilot.py scardec.tar.bz2 gcmt.zip data
python prepare.py data/SCARDEC data/gcmt_1976_2024.csv observations --pilot-csv
python nested.py replay --events observations/events.npz --controls
python audit.py data/SCARDEC data/gcmt_1976_2024.csv observations --predictions evidence
python onset_diagnostic.py data/SCARDEC observations/manifest.csv > replay/onset.json
```

Compare the manifest with [provenance.json](evidence/provenance.json). The audit checks reproduced predictions against the archived table with absolute tolerance $10^{-8}$. The [standard NDK file](https://www.globalcmt.org/CMTfiles.html) can be used for a separate release comparison by omitting `--pilot-csv` and substituting the NDK path. The pilot uses the archived CSV throughout. Check catalog revisions before comparing results from another release.

Yaozhong Shi, California Institute of Technology. The [proposal](Proposal.md) lists the scientific sources, data citations and AI assistance. Matching and regression code is adapted from the original submission at commit `fec750e84148af387922550808f3225b1442a5ac`.
