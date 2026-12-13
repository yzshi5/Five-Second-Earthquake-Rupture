# Five seconds of earthquake rupture

**Physics Commons problem proposal and optional verification prototype**  
Yaozhong Shi · California Institute of Technology · 13 December 2026

The submission is in [Physics_Commons_Proposal.md](Physics_Commons_Proposal.md). The question concerns two ruptures that have released the same moment at the same recent rate. Can their different paths to that state help explain which one will become larger?

**Pilot finding.** On 619 test earthquakes, quadratic regression reduced mean squared error by 15.2% on average reconstructions and 20.6% on optimal reconstructions when given the full history. All eight simultaneous bands included zero. The result motivates the question and leaves the underlying rupture physics open.

Read [Numerical_Evidence.md](Numerical_Evidence.md) for the observations, uncertainty, model comparisons and reproduction steps. The package includes a match manifest, held-out forecasts, grouped errors, scores, checksums, code and synthetic controls. The source catalogs are available separately.

Run the following from the unzipped folder with Python and NumPy to check the arithmetic without downloading either catalog.

```bash
python check_evidence.py
```

## Using the proposal

Use the [Physics Commons form](https://github.com/OpenRSI-Foundation/physics-commons/issues/new?template=submit-problem.yml). Copy the title once, keeping the form's prefix if supplied. Each second-level heading corresponds to a form field. The mathematical expressions use GitHub Markdown. The submission stands alone. Paste the preliminary numerical evidence at the end of **How an answer can be checked**. It is already included in that section.

- **Materials** is optional. Leave it empty unless a public copy of the supporting files is available. Use a pinned public version if linking files. Do not link private chat downloads.
- **Tools used** describes the AI assistance. The optional AI trajectory field can be left empty if no suitable redacted public trace is supplied. This is an AI-assisted proposal. No autonomous solution run is claimed.
- **Contributors** lists Yaozhong Shi as proposer. The two empty fields are the optional ORCID and GitHub handle. Confirm attribution, rights, and publication consent personally. Nothing has been posted.

See the [organizer's instructions](https://openrsi.foundation/openrsi-physics/join.txt) and [contribution guidelines](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). All split dates, numerical tolerances and tests in this package are proposed research choices.

## Interpreting the result

Let $g(S)$ and $f(S,H)$ be frozen state and history predictors. Write $e_S$ and $e_H$ for their respective mean squared distances from the true conditional means in the target population. Orthogonality of the conditional-mean residual gives

$$
R(g)-R(f)=D+e_S-e_H.
$$

Here $R$ is mean squared error and $D$ is the population quantity in the proposal. This identity explains why the project remains open even after a successful replay. A flexible history model can beat a weak state model without any extra population information. Conversely, a history model can fail to extract real information.

One route to progress is to justify an upper bound $u$ on $e_S$. For a population risk difference $d$, this gives $D\geq\max(0,d-u)$. A justified bound $v$ on $e_H$ gives $D\leq d+v$. Incorporate uncertainty in both the risk difference and the approximation errors. Neither fitted error is automatically a tight bound on the corresponding approximation error.

There is also a physical distinction. $D$ concerns the published reconstructions. A retrospective inversion can encode information from later arrivals. A solver attributing a gain to the physical rupture must quantify that alternative explanation. For example, compare plausible timing offsets and amplitude resolution floors calibrated from source studies, document how they affect the matched population, and test an observation model against independent data. Treat any analysis that uses later samples as a separate diagnostic. The primary score has a fixed five-second cutoff.

## Reproduce the synthetic tests

The only external dependency is NumPy. The reference run used Python 3.12.16 and NumPy 2.3.5. Run from this directory with a fresh output folder.

```bash
python -m pip install -r requirements.txt
python -m unittest -v
python controls.py demo > demo_results.json
python evaluate.py demo/planted.npz demo/forecast.csv --write-example > demo/replay.json
python evaluate.py demo/planted.npz demo/forecast.csv > demo/score.json
```

The example uses nearest neighbors for both state and history. The controls use 5,000 simulated events per case and the same seed, dates, locations and magnitudes. The smallest gain is the minimum across the eight reported comparisons in squared magnitude units. In this kNN-only example the two state models coincide, giving four distinct comparisons. Details are in [control_results.json](control_results.json).

| Synthetic case | Smallest gain | Joint band for that minimum | Interpretation |
|---|---:|---:|---|
| No information in shape | 0.00015 | [−0.00339, 0.00369] | No clear gain |
| Known signal in shape | 0.17948 | [0.17651, 0.18246] | The method recovers the planted signal |
| Size-dependent processing | 0.17942 | [0.17644, 0.18240] | The method also detects an artificial signal |

The last case starts from the first case's latent histories. A hidden size class changes the resolution floor on the first eight bins. The retained bins are rescaled to preserve moment and last-second rate. This intentionally strong counterexample illustrates a failure of physical interpretation. It is **not** a calibrated SCARDEC instrument or inversion model. These numbers say nothing about the actual predictability of earthquakes.

For the 5,000-event planted case, an example run from an existing event table took about 8 s on one CPU with about 72 MiB peak process memory. Replaying the predictor and recomputing the eight comparisons reproduced the scores. These measurements exclude downloads, catalog preparation and any solver's model or additional analyses.

## Prepare the combined-release analysis

1. Download and unpack the full [revised SCARDEC catalog](https://scardec.projects.sismo.ipgp.fr/) dated 23 October 2026. Keep both kinds of source file. The preparation script looks recursively for the standard filenames beginning with `fctmoysource_` and `fctoptsource_`.
2. Obtain the [Global CMT combined standard NDK file for 1976–2025](https://www.globalcmt.org/CMTfiles.html), either plain or gzip-compressed. Keep the original line spacing. Use the combined standard catalog alone. Cite the sources listed in the proposal.
3. Use the following command pattern, replacing the two input locations with the actual local paths. Use the same version of each catalog across comparisons. If a release changes, record the difference and regenerate a separate manifest.

```bash
python prepare.py data/SCARDEC data/jan76_dec25.ndk observations
python evaluate.py observations/events.npz observations/example.csv --write-example > observations/example.json
```

The pilot used all 4,364 real SCARDEC pairs and D’Alessandro’s archived GCMT table through 2024. The combined 1976–2025 NDK release was unavailable during the pilot. The direct NDK parser has been exercised on a format fixture only. For an exact pilot replay use the [archived CSV instructions](Numerical_Evidence.md). For the combined release, compare the new manifest, matching offsets and scalar moments with the pilot, document revisions and freeze the new manifest before fitting.

- `manifest.csv` records eligibility, event associations, signed time offsets (Global CMT minus SCARDEC), distances and per-curve SHA-256 hashes. A match is eligible only when both nodes have degree one in the candidate graph before curve quality cuts. Distances use a sphere of radius 6,371 km. Use the reference hypocenter on the first line of each Global CMT entry.
- `provenance.json` stores match counts and file hashes. Preserve the original archive names, download dates and hashes alongside it. File hashes cover the supplied source files, including their tails. A tail perturbation should change those hashes while leaving the numerical inputs unchanged.
- `events.npz` contains the Global CMT ID, SCARDEC year and epicenter, unrounded Global CMT magnitude and ten integrated moment bins per view. The NDK record uses dyne cm, so its formula uses 16.1 where the N m formula uses 9.1. Only the bin-derived variables reach the predictor. Retained events have positive moment in the last second in both views. That condition does not establish that physical rupture is still ongoing.

## Audit and replay a proposed answer

The solver should provide the manifest, a reproducible fitting routine, dependency versions, controlled seeds, forecasts, a sensitivity analysis and an interpretation. The code here checks the empirical component. Review of scientific assumptions remains essential.

| File | Purpose |
|---|---|
| `prepare.py` | Event matching, prefix quality checks and exact integration of the piecewise-linear curve |
| `evaluate.py` | Partitions, reference model, prediction validation, scoring and model replay |
| `controls.py` | Three deterministic synthetic scenarios |
| `test_protocol.py` | Ten tests covering parsing, matching, cutoff, features, held-out labels, invalid submissions, scoring and artifact controls |

**Solver interface.** A trusted Python module defines `fit_predict(x_train, y_train, x_val, y_val, x_test)` and returns a finite one-dimensional array of predicted magnitudes in supplied test order. The first two columns are base-10 logs of positive numerical $Q$ and $R$ in SI units. Additional columns, if present, are $q_j/Q$ for bins 1–10 or 5–10. The latter loses early timing detail but retains total moment. Refit the same model family without history. Use the same tuning budget. Do not pass information across calls, infer IDs from row order, look up labels or use test rows to fit preprocessing.

**Reference predictor.** Order events by Global CMT ID. Within fold $f$, permute train, validation, then test indices with one NumPy default generator seeded with $1500+f$. Divide log-state dimensions by their training population standard deviations, replacing any zero scale by one. Use Euclidean distance, stable ties in supplied order and the unweighted mean of the nearest labels. Choose the smallest validation-MSE minimizer over the proposed neighbor counts and recompute scales when refitting. The example method uses the same steps on all available feature columns. Latitude cells are half-open from −90° with the north pole in the last cell. Longitudes wrap into [−180°, 180°). Cells in different folds can be adjacent.

**CSV format.** Use the exact header `id,view,mode,ablation,history`. Provide four rows per test event, crossing `average` and `optimal` with `full` and `late`. Keep the state prediction fixed across modes for a given reconstruction. The evaluator rejects repeated, missing or unknown keys and nonfinite values. It builds the reference independently.

```bash
python evaluate.py observations/events.npz answer.csv > scores.json
python evaluate.py observations/events.npz answer.csv --trusted-model candidate.py > checked.json
```

The second command imports and runs Python. **Only use it with trusted, reviewed code.** If the CSV is absent it writes a new one. Otherwise it compares against all supplied predictions at absolute tolerance $10^{-8}$. The first command only checks the table and scores. Neither command provides an execution sandbox. For formal review, run untrusted methods in fresh isolated processes with only their permitted arrays, leaving raw catalogs, outputs of other fits, identifiers and held-out labels inaccessible. Audit data access, preprocessing, hyperparameter choices and any repeated test-set use. Re-run with perturbed post-cutoff data and compare numerical features and predictions.

**Uncertainty.** Resample the occupied test cells with replacement, drawing the same number of cells as originally occupied. Carry all events and all eight loss differences for each chosen cell. Divide by the number of resampled events. The code uses NumPy's default generator with seed 512 and 10,000 replicates. The common radius is the 0.95 quantile (method `higher`) of the maximum absolute deviation from the eight observed gains. Subtract and add this radius to each gain and to their minimum. This diagnostic conditions on fitted predictions and the observed spatial grouping. Dependence across nearby cells, catalog selection and repeated model selection can affect coverage. Report these limitations and supplement the band if making population claims.
