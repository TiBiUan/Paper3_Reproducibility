# Reproducibility package — Paper 3

## Methodological choices shape the predictive utility of graph signal processing in neuroimaging

This repository accompanies the manuscript **“Methodological choices shape the predictive utility of graph signal processing in neuroimaging”** by Thomas A. W. Bolton, Mikkel Schöttner Sieler, Jagruti Patel, Hugo Fluhra, Yasser Alemán-Gómez and Patric Hagmann.

The study evaluates how seven methodological dimensions of graph signal processing (GSP) influence structural and functional brain representations and behavioral prediction in 875 Human Connectome Project (HCP) Young Adult participants. Prediction of four behavioral factors is investigated using two resting-state sessions, with primary statistical inference focused on Cognition.

The package combines reusable MATLAB functions from the research implementation of the Graph Signal Processing Toolbox (GSPTB) with study-specific configuration, analysis, statistics and plotting routines. It also contains validation scripts and retained reference implementations.

- Code repository: [TiBiUan/Paper3_Reproducibility](https://github.com/TiBiUan/Paper3_Reproducibility)
- Archived data and reference outputs: [10.5281/zenodo.25571557](https://doi.org/10.5281/zenodo.25571557)
- Computational validation: [VALIDATION.md](VALIDATION.md)

## 1. Repository organization

```text
Paper3_Reproducibility/
├── config/            # Configuration and input loaders
├── examples/          # Standalone illustrative filter responses
├── external/          # Third-party dependencies
├── scripts/
│   ├── 00_Initialization/
│   │   └── Prepare_StructuralConnectivity.m
│   ├── Script_Layer1.m
│   ├── Script_Layer2.m
│   ├── Script_Layer3.m
│   ├── Script_Layer4.m
│   ├── Script_Layer5.m
│   ├── Script_Layer6.m
│   ├── Script_Layer7.m
│   ├── Script_CompareSF.m
│   ├── Script_Statistics.m
│   └── Script_Figures.m
├── src/
│   ├── bases/
│   ├── features/
│   ├── metrics/
│   ├── operators/
│   ├── plotting/
│   ├── prediction/
│   ├── representations/
│   ├── sampling/
│   ├── similarity/
│   ├── statistics/
│   └── utils/
├── validation/
├── README.md
└── VALIDATION.md
```

The release should also include its software license, citation metadata and exclusion rules for local data and generated files. The main configuration is `config/GSPTB_Paper3Config.m`. The definitive cohort, parcellation, spectral sampling and prediction settings are defined there and in the relevant layer scripts.

## 2. Data and reference outputs

The data and large computational outputs are maintained separately from the code. The expected organization of the accompanying archive is:

```text
Paper3_Data/
├── Inputs/
│   ├── Factor_Scores.mat
│   ├── FramewiseDisplacement.mat
│   ├── Paper3_PredictionSplits.mat
│   ├── Parents.mat
│   ├── Subject_Indices.mat
│   ├── Scale1/
│   ├── Scale2/
│   ├── Scale3/
│   └── Scale4/
├── Results/
├── Statistics/
├── Figures/
└── Figures_Reproduced/
```

Each scale directory contains `Geometry.mat`, `SC.mat`, `X_REST1.mat` and `X_REST2.mat`. These files contain analysis-ready geometry, consolidated structural adjacency matrices and regional functional time courses. The workflow does not perform upstream imaging preprocessing, tractography or behavioral factor derivation. `Prepare_StructuralConnectivity.m` documents the structural consolidation step; it is unnecessary when the consolidated SC files are available.

The input inventory describes the files required for full execution. Access and redistribution of HCP-derived participant-level data are subject to the applicable data-use conditions; consult the accompanying deposit's access instructions for obtaining any inputs not publicly distributed. The software license does not grant rights to the data. Preserve the original participant ordering and the archived family-aware prediction assignments; do not regenerate them for an exact reproduction of this study.

### Reference results

The final computational output inventory comprises 49 behavioral prediction archives and four structure–function archives:

| Analysis | Files | Archive naming |
|---|---:|---|
| Layer 1 | 8 | `Paper3_Scale*.mat` (with and without subcortex) |
| Layer 2 | 5 | `Paper3_Property_*.mat` |
| Layer 3 | 3 | Two `Paper3_Population_*.mat` files and `Paper3_ShuffledIndividual_Realization01.mat` |
| Layer 4 | 24 | `Paper3_Aff_*.mat` |
| Layer 5 | 7 | `Paper3_GSO_*.mat` |
| Layer 6 | 1 | `Paper3_Filter_Layer6A.mat` |
| Layer 7 | 1 | `Paper3_Layer7.mat` |
| Structure–function, Layers 2–5 | 4 | `Paper3_Layer*_StructureFunction.mat` |
| Total | **53** | |

The individualized Layer 3 reference is reused from the Layer 2 normalized fiber density archive. The historical filename suffix `Layer6A` denotes Layer 6 and should not be renamed. Intermediate Layer 7 archives (`JointOnly`, `PreCorrection`) are not needed.

The 16 final statistical archives comprise seven behavioral layer summaries, four structure–function summaries, one integrated summary, one consolidated prediction-curve archive, two embedding archives (MAD and Spearman), and one execution manifest. The final consolidation contains 56 configurations including two canonical references on distinct grids; each direction-specific embedding contains 112 configuration–session observations. MAD embeddings are the measure reported in the manuscript; the Spearman output is an additional implemented descriptive analysis.

`Figures/` contains the assembled manuscript figures (PDF and editable Keynote sources); `Figures_Reproduced/` contains the computationally generated figure panels. MATLAB generates the panels, not the complete manual page layouts.

## 3. Requirements and setup

The validation was performed using MATLAB R2025b on macOS without explicit parallel computation. The complete toolbox requirement list and compatibility with other MATLAB releases have not been independently established. The workflow uses MATLAB statistical, graph and numerical functions together with third-party dependencies.

The `external/` directory contains the versions used in the study, including `28790` (required by `cbrewer2`), `cbrewer2`, `fcn_group_bins.m`, `munkres`, `TbCAPs` and `y_regress_ss.m`. Included third-party components retain their respective licenses and attribution. Do not mix the study's production functions with unrelated versions already on the MATLAB path.

Download the code and obtain the relevant data/outputs. They may remain in separate directories. Use absolute paths to avoid differences in the working directory when MATLAB runs scripts.

From a fresh MATLAB session:

```matlab
RepoDir = '/path/to/Paper3_Reproducibility';
DataDir = '/path/to/Paper3_Data';
WorkDir = '/path/to/Paper3_NewRun';

cd(RepoDir);
addpath(fullfile(RepoDir,'config'));
addpath(genpath(fullfile(RepoDir,'src')));
addpath(genpath(fullfile(RepoDir,'external')));
```

Set these three paths for your installation. Use a separate writable `WorkDir` for fresh outputs, not the archived reference directories. The commands below use actual script option structures instead of editing their machine-specific default path placeholders. If you execute scripts without option structures, inspect their initialization sections first. Reset the relevant option structure when switching between workflows.

## 4. Three levels of reproduction

### A. Inspect reference outputs or regenerate figures

This is the fastest route. No new subject-level filtering or model fitting is required. Using the precomputed Results and Statistics:

```matlab
FigureOpts = struct();
FigureOpts.DataDirLoad = fullfile(DataDir,'Results');
FigureOpts.StatisticsDir = fullfile(DataDir,'Statistics');
FigureOpts.FigureDir = fullfile(WorkDir,'Figures_Reproduced');
run(fullfile(RepoDir,'scripts','Script_Figures.m'));
```

Some panels load the computational Results directly, so the Statistics directory alone is not sufficient. Compare the generated panels to the archived computational figures and the finalized manuscript.

### B. Recompute statistics and figures

Use the archived Results to regenerate the statistical outputs:

```matlab
ExecutionOpts = struct();
ExecutionOpts.Root = RepoDir;  % code root, not Inputs
ExecutionOpts.DataDirLoad = fullfile(DataDir,'Results');
ExecutionOpts.DataDirSave = fullfile(WorkDir,'Statistics');
ExecutionOpts.Layers = 1:7;
ExecutionOpts.StructureFunctionLayers = 2:5;
ExecutionOpts.RunCrossLayer = true;
ExecutionOpts.RunIntegrated = true;
ExecutionOpts.ValidationMode = false;
run(fullfile(RepoDir,'scripts','Script_Statistics.m'));
```

The statistical workflow checks archive compatibility, participant identity, realized prediction partitions, and completion before computing the requested statistics. The full execution uses 176 primary hypotheses across seven Holm correction families and creates 16 statistical archives.

Then use the figure command from A, replacing `FigureOpts.StatisticsDir` with `fullfile(WorkDir,'Statistics')`.

### C. Recompute the full workflow

This route requires the analysis-ready Inputs and the archived prediction splits. The seven layers can be run separately:

| Layer | Methodological dimension |
|---|---|
| 1 | Four Lausanne 2018 spatial scales, with and without subcortex |
| 2 | Five structural connectivity weighting properties |
| 3 | Individualized, average population, consensus population and shuffled individualized harmonics |
| 4 | Affinity graphs: three kernels, two sparsifications and four densities |
| 5 | Seven graph-operator configurations |
| 6 | Rectangular and smooth spectral filters (index and power matching) |
| 7 | Thirteen feature/kernel configurations |

For each layer, start with a fresh option structure. For example, Layer 2:

```matlab
ExecutionOpts = struct();
ExecutionOpts.Root = fullfile(DataDir,'Inputs');
ExecutionOpts.DataDirSave = fullfile(WorkDir,'Results');
ExecutionOpts.ValidationMode = false;
ExecutionOpts.Resume = true;
run(fullfile(RepoDir,'scripts','Script_Layer2.m'));
```

Use the corresponding `Script_Layer1.m` through `Script_Layer7.m` for the other layers, with the following production-specific settings:

- Layer 1: `ExecutionOpts.ScaleIndices = 1:4;` and `ExecutionOpts.IsCortexOnly = [true,false];`.
- Layer 3: `ExecutionOpts.PopulationMethods = [1,3];` (all-edge and consensus masks, both averaging across all values including zero); `ExecutionOpts.ShuffledRealizations = 1;`. The individualized reference is in Layer 2. Other population methods available in the code are not part of the final benchmark.
- Layer 4: `ExecutionOpts.AffinityIndices = 1:24;`.
- Layer 5: `ExecutionOpts.GSOIndices = 1:7;`.
- Layer 7: `ExecutionOpts.JointOnly = false;`. The final full execution must compute both direction-specific and complementary joint features. Selective correction and merge scripts are historical validation tools, not required for a fresh execution.

The canonical cohort uses 875 participants, 216 cortical regions, two sessions, 100 outer prediction splits, three inner folds, and 400 regularization values. The canonical absolute spectral grid is `[5:2:215,216]`; Layer 1 uses the 40 nominal fractional positions `0.025:0.025:1`, rounded to harmonic counts. The original prediction assignments are loaded from `Paper3_PredictionSplits.mat`.

Run the structure–function comparisons for Layers 2–5:

```matlab
ExecutionOpts = struct();
ExecutionOpts.Root = fullfile(DataDir,'Inputs');
ExecutionOpts.DataDirSave = fullfile(WorkDir,'Results');
ExecutionOpts.ValidationMode = false;
ExecutionOpts.Resume = true;
ExecutionOpts.Layers = 2:5;
ExecutionOpts.HungarianReferenceOrder = true;
run(fullfile(RepoDir,'scripts','Script_CompareSF.m'));
```

Finally execute B and A, changing their computational input directories to `fullfile(WorkDir,'Results')` and using the newly generated statistics.

### Computational cost, checkpointing and resumption

Full reruns are computationally demanding: some layers take many hours or days, even on the validated environment. The archived outputs are provided so that statistical and graphical reproduction do not require these calculations. Several main scripts support resuming compatible incomplete executions. Where supported, retain the same input data, execution options and output directory and set `Resume = true`. Completed compatible work can then be skipped. Consult the relevant initialization and checkpoint code; resume support is not asserted for every script (in particular, do not assume Layer 7 supports incremental recovery). Do not overwrite reference outputs, and do not use incompatible partial archives.

## 5. Optional example

`examples/Plot_Layer6_TransferFunctions.m` illustrates representative smooth filter responses. It requires the relevant empirical input data but not the prediction archives. Inspect its path and participant/session settings before running:

```matlab
ExampleOpts = struct();
ExampleOpts.DataDirLoad = fullfile(DataDir,'Inputs');
ExampleOpts.FigureDir = fullfile(WorkDir,'Figures_Reproduced');
run(fullfile(RepoDir,'examples','Plot_Layer6_TransferFunctions.m'));
```

## 6. Validation

The accompanying [VALIDATION.md](VALIDATION.md) describes component tests, reduced-cohort integration, synthetic end-to-end orchestration and completed full-cohort reproduction.

All seven behavioral layers and four structure–function layers were recomputed and checked against reference analyses. The final statistical and figure workflows were completed; historical harmonic-wise ordering and the Layer 7 complementary reconstruction correction are documented. Agreement is numerical and scientific, not a claim of universal bitwise equality across hardware or MATLAB releases.

The `validation/` directory also contains retained original implementations and historical comparison or migration scripts. Some require historical inputs or archives not part of the standard release. These scripts are optional and should not be invoked as part of normal production analysis.

## 7. Citation, licensing and contact

Please cite the accompanying manuscript if using this repository. The archived reproducibility package is identified by DOI [10.5281/zenodo.25571557](https://doi.org/10.5281/zenodo.25571557). Final citation metadata will be added at release. Consult the software LICENSE and third-party license notices; software licensing does not extend to HCP data.

Contact: Thomas A. W. Bolton.
