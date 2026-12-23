# Computational Validation

This document accompanies the manuscript **“Methodological choices shape the predictive utility of graph signal processing in neuroimaging.”** It records the validation of the MATLAB reproducibility workflow, distinguishing numerical implementation checks, integration tests and empirical reproduction.

**Status (23 December 2026):** component validation, reduced-cohort integration, synthetic orchestration and full-cohort empirical reproduction have been completed. Historical comparisons support preservation of the reported findings, with the expected harmonic-wise ordering correction and the numerical qualifications documented below. The final production archives are the reference for new executions.

## 1. Scope and environment

Validation was conducted using MATLAB R2025b on macOS, without explicit parallel computation. The workflow begins with analysis-ready HCP Young Adult derivatives, not raw imaging acquisitions. The validation framework does not independently validate upstream image preprocessing, tractography or behavioral factor derivation.

Five complementary levels of evidence are used:

1. Input integrity and archived partition verification.
2. Numerical function tests using analytical examples, independent calculations, retained original implementations and empirical inputs where appropriate.
3. Reduced empirical integration tests of methodological layers and structure–function comparisons.
4. Synthetic end-to-end statistical and figure-generation tests.
5. Full-cohort empirical reproduction and comparison with manuscript results.

Tests assess the intended conventions rather than imposing a single universal numerical tolerance. Exact equality is used where appropriate; floating-point comparisons, subspace comparisons and explicit tolerances are used elsewhere. A passed test may include an expected rejection of an invalid input. Counts of scalar comparisons are not counts of independent experiments.

## 2. Running the validation framework

Validation scripts are maintained under `validation/`. From the repository root, initialize the MATLAB path:

```matlab
addpath(fullfile(pwd,'config'));
addpath(genpath(fullfile(pwd,'src')));
addpath(genpath(fullfile(pwd,'external')));
addpath(fullfile(pwd,'validation'));
```

Individual scripts can then be executed using `run(fullfile('validation','Validate_Statistics.m'))`, for example. Inspect each script's initialization section for its required input paths and optional settings. Empirical validation scripts require the relevant analysis-ready inputs; synthetic tests do not require full-cohort prediction archives. The separately distributed `Inputs/` directory can remain outside the repository; inspect the path settings of each individual validation script (some historical routines require manually specified paths). Historical comparisons and preparation tests may require the original, non-distributed files. Keep any participant-level validation data subject to the same access conditions as the study inputs.

Retained `GSPTB_*_Original.m` implementations are reference material, not the production implementation. Do not add unrelated toolbox versions to the MATLAB path. Validation outputs should be kept separate from production outputs. Temporary workspaces are used by integration tests; cleanup and retention behavior depend on the script. Figure validation retains its generated PDFs for inspection.

## 3. Input integrity and prediction partitions

The input-loading checks cover geometry, structural connectivity consolidation, participant ordering, regional selection, functional acquisition correspondence and prediction initialization. The four complete parcellations contain 126, 172, 274 and 504 regions, with 68, 114, 216 and 446 cortical regions respectively. The reference analysis uses 216 cortical regions at Scale 3.

The archived nested prediction partitions were checked against the original assignments, not merely against their sample sizes. The full cohort comprises 875 participants, 100 outer splits and three inner folds. Families are kept together across outer training/test and inner training/validation boundaries. Inner validation folds cover the outer training set, with a maximum within-split size imbalance of one participant.

| Outer training | Outer test | Number of splits |
|---:|---:|---:|
| 700 | 175 | 52 |
| 701 | 174 | 35 |
| 702 | 173 | 9 |
| 703 | 172 | 4 |

The archived assignments are reused across configurations and sessions. The mean realized test/training ratio is approximately 0.248842; with 100 repeated splits the corrected resampling variance multiplier is approximately 0.258842, rather than the nominal 0.26. This small difference is explicitly accounted for in the statistical workflow.

The loading and partition validation inventory includes:

- `Validate_ArchivedPredictionSplits.m`
- `Validate_ConsolidatedStructuralConnectivity.m`
- `Validate_CreateInnerPredictionSplit.m`
- `Validate_CreatePredictionSplits.m`
- `Validate_CreateSplit.m`
- `Validate_GSPTB_LoadGeometry.m`
- `Validate_GSPTB_LoadPaper3Data.m`
- `Validate_InitializePaper3Prediction.m`
- `Validate_LoadPredictionSplits.m`
- `Validate_LoadStructuralConnectivity.m`
- `Validate_OriginalStructuralConnectivity.m`
- `Validate_Paper3Initialization.m`

The inventory records available validation scripts; individual input-test counts are not summarized here.

## 4. Numerical component validation

The following scripts cover graph construction, spectral operations, functional features, prediction and representational comparisons. The inventory records available tests; it is not a claim that every archived script was rerun in the present session.

- `Validate_CompareHarmonicBases.m`
- `Validate_CompareStructureFunction.m`
- `Validate_ComputeAffinityMatrix.m`
- `Validate_ComputeBandFilter.m`
- `Validate_ComputeFCSimilarity.m`
- `Validate_ComputeFilteredFC.m`
- `Validate_ComputeGraphFourierCoefficients.m`
- `Validate_ComputeGraphOperator.m`
- `Validate_ComputeJointRegionalFeatures.m`
- `Validate_ComputeNormalizedLaplacian.m`
- `Validate_ComputePopulationAverage.m`
- `Validate_ComputePopulationAverageNonZero.m`
- `Validate_ComputePopulationConnectome.m`
- `Validate_ComputePopulationConsensusMask.m`
- `Validate_ComputeR2.m`
- `Validate_ComputeR2_Covariate.m`
- `Validate_ComputeRegionalFeatures.m`
- `Validate_ComputeSortedHarmonics.m`
- `Validate_ComputeSpectralFilter.m`
- `Validate_ComputeSpectralFilter_HCP.m`
- `Validate_ComputeSubjectSimilarityKernel.m`
- `Validate_ComputeWeightedFilteredFC.m`
- `Validate_ComputeWeightedFilteredFC_HCP.m`
- `Validate_GetPopulationConnectomeHarmonics.m`
- `Validate_KernelRidgeRegression_MultiTarget.m`
- `Validate_ReconstructFilteredSignal.m`
- `Validate_SparsifyAffinityMatrix.m`

### Numerical conventions and targeted checks

- Graph operators: symmetry, eigenvector orthogonality, reconstruction, spectral ordering and diffusion normalization. Symmetrization avoids spurious complex eigensolutions. Comparisons of degenerate eigenspaces use projectors rather than requiring identical eigenvectors.
- Population connectomes: averaging over all or nonzero edges, consensus topology and training-only construction; shuffled individualized bases use separate train/test derangements.
- Affinity graphs: kernel construction, sparsification, realized density, connectivity and degree distributions; these diagnostics characterize graph differences rather than requiring distinct methods to yield identical graphs.
- Filtering: rectangular and smooth transfer functions, spectral index and retained-power calibration, reconstruction, terminal cutoffs and undefined quantities.
- Functional features: scrubbing, precision preservation, FC and covariance conventions, regional energy and joint features. Undefined SDI values are not replaced by arbitrary pseudocounts; nonfinite feature sets are excluded according to the analysis rules.
- Prediction: kernel construction, regularization selection, nested partition integrity, prediction metrics and session-specific FD adjustment. The historical no-intercept covariate convention is retained for Paper 3; it is not a claim that this convention is universally preferable.

An empirical weighted-FC test used ten participants, 216 regions, eight cutoffs and 1,600 configurations. All 1,600 FC and PSD comparisons were reported exact; 4,800 caching comparisons were performed. This supports equivalence of the tested caching implementation, not universal bitwise equality across environments.

## 5. Reduced empirical integration

The methodological scripts were tested on reduced empirical configurations, comparing migrated implementations against historical or independently calculated quantities, checking metadata and exercising checkpoint recovery. These tests are distinct from the full 875-participant analysis.

| Validation | Passed | Total runtime (s) | Selected evidence |
|---|---:|---:|---|
| Layer 1 | 12/12 | 552.73 | Four cortical scales; 4,800 exact recovered scalar outputs; 9/9 incompatible checkpoints rejected |
| Layer 2 | 12/12 | 353.63 | 6,000 exact recovered scalar outputs; 7/7 incompatible checkpoints rejected |
| Layer 3 | 12/12 | 745.66 | Four population constructions and shuffled individual bases; 11/11 incompatible checkpoints rejected |
| Layer 4 | 14/14 | 1234.53 | Affinity grid diagnostics; 3,600 recovery comparisons; 9/9 incompatible checkpoints rejected |
| Layer 5 | 14/14 | 498.84 | Graph-operator comparisons; 3,600 recovery comparisons; 8/8 incompatible checkpoints rejected |
| Layer 6 | 12/12 | 297.34 | Exact recovered scientific outputs; 80 retained-power comparisons with zero error; 6/6 incompatible checkpoints rejected |
| Layer 7 | 11/11 | 96.12 | 60 participants; 188 exact kernel matches; 11,280 exact scalar prediction comparisons; complementary reconstruction verified |
| Cross-layer consistency | 10/10 | 561.80 | 60 participants, 216 regions, five cutoffs, five outer splits, 268 terminal comparisons |
| Structure–function integration | 12/12 | 922.65 | Historical comparisons, independent aggregation, ordering, terminal cutoffs, checkpoints and incompatible archive rejection |

The Layer 1 reduced result above refers to the earlier cortical-scale validation; the cortical-plus-subcortical configurations were also executed in the final full-cohort run (Section 9). The Layer 3 reduced test includes options beyond the retained benchmark. Runtime measurements describe the particular validation runs and are not full-cohort runtime estimates.

Layer 5 downstream equivalence diagnostics included maximum discrepancies of approximately 1.40e-13 for separated projectors, 5.96e-8 for features, 2.49e-11 for kernels, 1.27e-11 for R² and 1.03e-11 for covariate-adjusted R², with no selected-lambda or prediction-NaN mismatches. These are observed diagnostics, not universal tolerances.

### Layer 7 complementary decomposition

The corrected reduced-cohort run used 60 participants, 216 regions, five spectral cutoffs (5, 54, 108, 162, 216), five outer splits, three inner folds and 25 regularization values. Complementary masks and reconstructions passed, with maximum relative reconstruction and orthogonality errors of approximately 6.32e-16 and 6.55e-17 respectively. The 188 valid kernels and all 3,760 finite values per prediction field (R², adjusted R² and selected lambda) agreed exactly with the reference implementation; terminal exclusions and NaN positions agreed. The integrated test passed 11/11 checks.

### Structure–function comparisons

The comparison workflow was exercised using 60 participants, 216 regions, five cutoffs and five outer splits. Layer 3 population connectomes were built using training participants only. Held-out participant comparisons were aggregated over test appearances before participant-level summarization; 43 participants appeared in at least one test set and 17 did not. Missing coverage was not treated as zero similarity.

The tests checked historical compatibility across Layers 2–5, independent Layer 3 aggregation, corrected reference harmonic ordering after optimal matching, terminal cutoff consistency, metadata and checkpoint recovery. The empty high-frequency projector at the terminal cutoff is distinguished from the historical functional FC convention, which is retained where defined by the implementation.

## 6. Statistical validation

The statistical tests use independent calculations, synthetic archives, historical arithmetic where applicable, and deliberate invalid inputs. The table records reported executed test counts; optional empirical tests not executed are excluded.

| Validation component | Passed |
|---|---:|
| Normalized AUC | 12/12 |
| Resampling correction | 12/12 |
| Corrected resampled t-test | 16/16 |
| Holm correction | 12/12 |
| Curve comparison | 14/14 |
| Statistical input compatibility | 12/12 |
| Contrast statistics | 14/14 |
| Cross-session findings | 12/12 |
| Curve consistency | 12/12 |
| Layer 1 statistics | 13/13 |
| Layer 2 statistics | 13/13 |
| Layer 3 statistics | 16/16 |
| AUC contrast statistics | 16/16 |
| Layer 4 statistics | 20/20 |
| Layer 5 statistics | 17/17 |
| Layer 6 statistics | 19/19 |
| Layer 7 statistics | 20/20 |
| Structure–function summaries | 14/14 |
| Prediction curve consolidation | 15/15 |
| Curve dissimilarity | 15/15 |
| Joint-session embedding | 19/19 |
| Integrated statistics | 19/19 |
| Statistical orchestration | 20/20 |

### 6.1 Statistical conventions

Normalized AUC uses the realized spectral fraction grid and trapezoidal integration normalized by the supported interval. The corrected resampled t-test uses realized partition sizes; confidence intervals are unadjusted 95% intervals. Holm adjustment is performed within each of seven primary layer-specific families, comprising 176 hypotheses (28, 16, 8, 20, 24, 32 and 48 respectively). Primary comparisons focus on Cognition. Main-text retention requires consistent direction, statistical significance after correction and absolute normalized AUC difference of at least 0.01 in both sessions.

Native prediction precision is preserved where required for historical numerical conventions; statistical contrasts use double precision. Layer 7 tests found a native-single versus double mean discrepancy of approximately 2.19e-7 and an AUC contrast discrepancy of approximately 3.31e-8. These were evaluated as precision effects rather than silently changing the computation.

### 6.2 Cross-layer consolidation and embedding

The earlier synthetic consolidation tests used 67 candidate configurations, retaining 55 after removing six repeated reference entries and six joint-feature entries. This test predates the final adjustment retaining separate reference configurations on distinct native grids. The final implementation excludes six joint-feature configurations and five repeated references, retaining 56 configurations, including the 40-position Layer 1 reference and the 107-position Layer 2 reference. Distinct methodological configurations are retained even when their numerical curves coincide. Interpolation uses actual spectral fractions over common support, without extrapolation, on a 100-position grid. The final empirical validation confirmed exact agreement at the 21 shared native reference positions and maximum reference discrepancy of 9.77e-10 across layers, within the production tolerance of 1e-6. The existing 55 aligned configuration curves were unchanged by the addition of the second reference. See Section 9.

Mean absolute difference and Spearman dissimilarity were independently tested, including ties, invalid inputs and permutation invariance. Spearman dissimilarity is not assumed to satisfy the triangle inequality. Joint-session classical multidimensional scaling was checked through reconstructed distances, eigenvalue diagnostics, stress and eigenspaces, rather than requiring unique coordinate signs or rotations. All 19 embedding tests passed.

### 6.3 Integrated analyses

The integrated validation tested 14 integrated alternatives (35 underlying source configurations), 56 integrated rows and 108 extended behavioral rows across 27 configurations. Participant-level integration precedes quartile summarization. A synthetic counterexample yielded an IQR of zero under the intended participant-first procedure versus 0.8 under incorrect pooling. Incomplete affinity groups and missing participant coverage were explicitly tested.

Integrated analyses reuse upstream inferential results and Holm-adjusted values rather than recomputing correction on selected subsets. The tests showed that an incorrect subset correction would affect 14 rows in the synthetic fixture. The maximum reported numerical discrepancy in the integrated tests was approximately 1.11e-15. Synthetic findings are not empirical scientific findings.

## 7. End-to-end statistical and figure orchestration

`Generate_StatisticsValidationArchives.m` constructs 53 synthetic computational archives (49 prediction and four structure–function archives) using a 60-participant fixture, 100 outer splits and compatible metadata. This avoids the need for full-cohort computation when checking downstream orchestration.

`Validate_Statistics.m` passed all 20 tests, recording 787 checks with zero maximum numerical error. Initial execution took 4.9709 s; total validation took 34.3251 s. Tests covered direct-call equivalence, output inventory, deterministic repeated execution, input preservation, selective execution, invalid dependencies, missing/incomplete archives, participant identity, actual outer and inner partition identity, covariates, structure–function metadata and preservation of existing statistical outputs on rejected inputs. The complete workflow produced 16 statistical MAT-files. Fifteen numerical archives agreed exactly on repeated execution; the execution manifest is distinguished from numerical outputs.

`Validate_Figures.m` subsequently exercised synthetic archive generation, statistical execution and figure export together:

| Stage | Outcome | Runtime (s) |
|---|---|---:|
| Synthetic archive generation | 53/53 | 3.8231 |
| Statistical execution | 16/16 | 4.2478 |
| Figure export | 33/33 nonempty PDFs | 73.6105 |
| Total | Passed | 81.6967 |

No expected PDF was missing and no unexpected PDF was generated. The generated panels were visually inspected by the researcher, with no obvious issue identified. Four axes-toolbar export warnings were reported in the synthetic test; subsequent plotting code disables default axes toolbar visibility. These warnings did not affect the numerical analysis. The test does not establish pixelwise equality with historical figures or reproduction of empirical findings.

The standalone Layer 6 transfer-function example was also executed on empirical participant 100307, REST1, with 216 regions and target K=10. It retained 2,388 volumes and reported low/high retained power fractions of approximately 0.221604 and 0.024088. This is a working illustrative example, not a verified recreation of the original manuscript's participant selection.

## 8. Corrections and qualifications

The validation process distinguished intended methodological conventions from implementation and fixture issues. Important examples include explicit graph-operator symmetrization, reference harmonic ordering in structure–function comparisons, exact nominal spectral fraction grid construction in the synthetic fixture, participant-first aggregation, and actual partition identity checks rather than sample-size-only checks. The synthetic fixture was corrected to use `0.025:0.025:1` to match the production grid exactly. These checks do not imply that every historical array is unchanged; the empirical comparison and expected differences are reported in Section 9.

Checkpoint tests establish recovery under the tested compatible configurations and rejection of deliberately incompatible archives. They do not establish recovery from every possible storage failure. Statistical output preservation on rejected inputs is not a guarantee of transactional behavior across arbitrary interruptions.

## 9. Full-cohort empirical reproduction

The complete production workflow was executed on the 875-participant cohort using the archived 100 family-aware outer partitions, three inner folds, and 400 regularization values. All requested computational layers completed, including all 24 affinity configurations, all eight parcellation configurations, and the four structure–function comparison layers. The definitive archive inventory contains 53 computational MAT-files (49 prediction and four structure–function files) and 16 statistical MAT-files. The released reference outputs correspond to the finalized analyses, not the intermediate migration or partial correction archives.

### 9.1 Behavioral prediction comparisons

Historical comparisons evaluated observation-level prediction values, prediction curves, selected regularization parameters where historically available, metadata, completion, and relevant consistency checks. Historical archives differ in their fields; unavailable historical lambdas or adjusted R² are not treated as exact matches.

**Layer 1.** All eight parcellation configurations were computed. The historical archive contains raw R² only. The largest discrepancies were concentrated in the highest-resolution configurations. For Scale 4 (cortex), mean prediction-curve absolute discrepancy was 3.74e-6 and maximum curve discrepancy was 7.68e-5; for Scale 4 with subcortex, the corresponding values were 5.65e-7 and 1.25e-5. Full-band maximum discrepancies were 1.77e-8 and 2.33e-13 respectively. Individual split-level values can differ more than the mean curves (see `Layer1_FinalValidation.txt`). Both main and supplementary figures were visually unchanged.

**Layer 2.** Across 856,000 historical R² values, the mean absolute difference was 3.35e-9 and RMSE was 1.69e-6. Selected regularization values agreed in 855,998 of 856,000 cases (99.99977%). Two exceptions explain the substantial maxima: MedianLength, K=183, outer split 30, SubstanceUse, REST1, low-pass (absolute R² difference 5.15e-5); MedianFA, K=213, split 98, Cognition, REST1, low-pass (absolute R² difference 0.00156106). For the latter, the historical and reproduced R² values were 0.13583435 and 0.13427329. In the MedianFA cases selecting the same lambda, the maximum R² difference was 3.10e-8. These exceptions were retained and are not evidence of universal exact reproduction.

**Layer 3.** Across IND, AVG, CONS and SHUFF, 684,800 R² values were compared. Mean absolute difference was 1.46e-9, maximum difference 4.79e-8, and RMSE 2.76e-9. All 342,400 available historical lambda values agreed exactly (IND and CONS; historical lambdas were unavailable for AVG and SHUFF). All 100 shuffled train/test assignments passed permutation, separation, and no-self-assignment checks. Full-band low/high predictions agreed exactly within each configuration, and full-band cross-configuration discrepancies were of order 1e-12. The IND and Layer 2 NFD historical references agreed exactly.

**Layers 4–6.** Full production runs and historical comparisons were completed. The regenerated prediction plots were visually unchanged. This document does not specify scalar comparison totals or universal error bounds for these layers without the corresponding detailed logs.

**Layer 7.** An initial migration incorrectly used noncomplementary subspaces for the six joint features. The production code was corrected to use the first K harmonics and the last R-K harmonics, and the corrected selective recomputation was verified before merging into the definitive production archive. All six joint feature configurations agreed with the historical results up to roundoff: 508,800 R² comparisons, mean absolute difference 1.68e-10, maximum 9.68e-9, RMSE 3.44e-10 and 508,800/508,800 exact selected lambdas. The seven direction-specific configurations (1,198,400 finite predictions per result field) were preserved; integrity checks passed for R², covariate-adjusted R² and selected lambda. Joint features exclude K=R. The complete final archive contains 1,707,200 finite predictions per result field.

For Pearson-based regional variance and energy, spatial profiles at the full-band endpoint K=216 are nearly constant because of prior temporal signal standardization. Small numerical differences can therefore be amplified by Pearson normalization. The original full-cohort comparison identified 284 and 334 lambda differences, respectively, all at K=216; the corresponding maximum R² discrepancies were 0.002892 and 0.003865. At nonterminal cutoffs the comparison showed much smaller precision effects. No new regularization or variance threshold was introduced. See `Layer7_FinalValidation.txt` and the retained precision diagnostics. The finalized archive is the reference for new executions; the historical correction/merge procedure is not necessary when running the corrected production code from scratch.

### 9.2 Structure–function comparisons

All four full-cohort structure–function archives passed metadata, completion, condition and finite-mask checks. No nonfinite FC contributions were reported. For Layer 3, all 875 participants appeared in at least one held-out partition.

| Layer | Low-projector comparisons | High-projector comparisons | FC comparisons | Maximum absolute FC discrepancy |
|---|---:|---:|---:|---:|
| 2 | 374,500 | 371,000 | 1,498,000 | 2.43e-8 |
| 3 | 187,250 | 185,500 | 749,000 | 1.50e-8 |
| 4 | 2,247,000 | 2,226,000 | 8,988,000 | 3.35e-8 |
| 5 | 561,750 | 556,500 | 2,247,000 | 3.50e-8 |

All finite projector comparisons agreed exactly. Full-band FC maximum discrepancies were below 2.5e-14. The zero-dimensional high-frequency projector was undefined at the terminal cutoff in both implementations.

Harmonic-wise Hungarian matching differed in the ordering of the assigned overlaps. The corrected production implementation reports each matched squared overlap at the corresponding reference harmonic index. This changes some pointwise harmonic-wise curves but not the matched collection or the mean-over-modes similarity. In the direct comparison, sorted overlaps agreed exactly for Layers 2, 4 and 5, and mean-over-modes discrepancies were at most 5.0e-16 across all four layers (including Layer 3, whose averaging across test appearances precludes the same sorted-mode check). The affected supplementary panels were regenerated and replaced in the manuscript; the main qualitative relationships were preserved. No other structural or functional similarity curves showed substantive visual changes.

### 9.3 Statistics, consolidation and figures

The full statistical run verified 49 prediction and four structure–function archives, confirmed realized prediction partition identity, and produced all 16 expected output archives. The behavioral statistical archives were exactly unchanged when the structure–function analyses were added (seven layer-specific statistical files, consolidated prediction curves and two embeddings, ten checked numerical archives).

A final consolidation adjustment retained the canonical reference evaluated on the relative Layer 1 grid (40 positions) separately from the canonical reference evaluated on the absolute Layer 2 grid (107 positions). The two agree exactly at their 21 shared native cutoffs; within-grid repeated references were excluded after numerical agreement checks. Configuration count increased from 55 to 56, with zero changes to existing aligned curves. The final two-dimensional MDS embeddings therefore contain 112 configuration–session observations per direction. Session pairs are included jointly, with low- and high-pass embeddings analyzed separately. The MAD embedding is the reported manuscript measure; Spearman is an additional implemented output. The two canonical references are not independent methodological variants.

The regenerated main and supplementary figures were visually compared with the historical manuscript panels. Layer 1 and Layers 6–7, predictive curves throughout, and integrated forest plots were visually unchanged. The harmonic-wise similarity panels in Layers 2–5 and the two MDS plots were updated as described above. These are visual and numerical checks, not pixelwise comparison of manually assembled figure PDFs.

### 9.4 Computational cost

Illustrative observed full-cohort runtimes (seconds converted to hours) are given below. Runs may include initialization, checkpoint recovery or selective recomputation; these measurements are not universal benchmarks.

| Execution | Recorded time |
|---|---:|
| Layer 2, current execution (resumed) | 4.61 h |
| Layer 4, all 24 affinity configurations | 28.41 h |
| Layer 3, cumulative cutoff runtime across three configurations | 73.98 h |
| Layer 7, corrected joint-only recomputation | 2.93 h |
| Structure–function comparisons, Layers 2–5 | 21.22 h |
| Complete statistical execution (one full run) | 19.15 s |

The computation cost motivates distributing reference outputs alongside the code. No full-cohort timing is inferred for analyses without a recorded timing in this document.

## 10. Checking a fresh execution

1. Obtain the code and the eligible analysis-ready inputs/reference outputs; follow [README.md](README.md) to configure paths and the archived prediction partitions.
2. Run the desired production stage or optional validation test. Historical comparison and merge scripts are not needed in a new production run.
3. Write outputs to a separate directory, preserving the reference archives.
4. Compare metadata, finite/undefined masks, dimensions, selected model settings where available, prediction curves, numerical summaries and relevant figure panels against the finalized reference outputs. For MDS, compare dissimilarities or embeddings up to rigid coordinate transformations, not arbitrary axis signs.
5. Investigate unexpected differences; do not silently relax numerical checks. Hardware and MATLAB differences can cause small discrepancies, and exact equality is not the universal criterion.

The validation framework supports correct execution of the tested methods and reproduction of the reported findings from the analysis-ready inputs. It does not independently validate upstream preprocessing or prove generalizability, clinical validity, or optimality of all investigated methodological choices. Reference outputs, documentation and code should be distributed as a consistent versioned release, respecting HCP data-use conditions and third-party licenses.
