function [Cfg] = GSPTB_Paper3Config()
% GSPTB_Paper3Config - Define the reference configuration for Paper 3.
%
% Syntax:
%   Cfg = GSPTB_Paper3Config()
%
% Description:
%   Defines the dataset-specific and common analytical settings used
%   throughout the methodological benchmarking investigation described
%   in the article "Methodological choices shape the predictive utility of 
%   graph signal processing in neuroimaging" (Bolton et al., 2026)
%
%   The default settings correspond to the Human Connectome Project
%   dataset and the canonical GSP pipeline investigated in the paper.
%   Dataset-specific settings may be adjusted when applying the
%   analytical framework to alternative datasets.
%
% Outputs:
%   Cfg - Structure containing acquisition, functional session,
%         behavioral, atlas, structural connectivity, spectral
%         filtering, prediction and statistical settings.
%
% Notes:
%   - Subject indices refer to positions within the input data arrays,
%     rather than to original participant identifiers.
%   - Region indices refer to the ordering of the complete parcellation.
%   - Layer-specific settings may be defined separately within the
%     corresponding analytical scripts.
%   - File paths are defined independently of this configuration.



    %% 1. Acquisition and participant selection

    % Repetition time (seconds).
    Cfg.Data.TR = 0.72;

    % Indices of participants to include in the analyses.
    Cfg.Data.ToLoad = 1:875;

    % Framewise displacement threshold (mm).
    % Frames with FD >= this threshold are excluded.
    Cfg.Data.ScrubbingThreshold = 0.5;

    % Account for familial relationships when generating
    % cross-validation partitions.
    % Enabled for the HCP dataset, which includes related participants.
    Cfg.Data.UseFamilyStructure = true;



    %% 2. Functional sessions

    % Names of the investigated functional sessions.
    Cfg.Tasks.Names = {'REST1','REST2'};

    % Number of runs within each session.
    % For the HCP, one run has right-left acquisition direction and the
    % other left-right.
    Cfg.Tasks.NumRuns = [2,2];

    % Number of time points per run within each session,
    % following the removal of the initial functional volumes
    % and before frame censoring.
    Cfg.Tasks.NumTimePoints = [1194,1194];



    %% 3. Behavioral variables

    % Behavioral target names, ordered according to the columns
    % of the input behavioral score matrix.
    % For the HCP data, the behavioral scores are factor scores derived in
    % a previous publication (Schottner et al., Scientific Reports, 2023)
    Cfg.Behavior.Names = {'MentalHealth','Cognition', ...
        'ProcessingSpeed','SubstanceUse'};

    % Primary behavioral target emphasized in the manuscript.
    Cfg.Behavior.PrimaryTarget = 'Cognition';



    %% 4. Reference brain parcellation

    % Lausanne 2018 parcellation scale.
    Cfg.Atlas.Scale = 3;

    % Restrict the reference analysis to cortical regions.
    Cfg.Atlas.IsCortexOnly = true;

    % Optional selection of regions in the complete parcellation.
    % If empty, retain all regions consistent with IsCortexOnly.
    Cfg.Atlas.RegionIndices = [];



    %% 5. Structural connectivity properties

    % Available edge properties, ordered according to the third
    % dimension of the input structural connectivity arrays.
    Cfg.Structural.PropertyNames = {'NumberOfFibers', ...
        'FiberDensity','NormalizedFiberDensity', ...
        'FiberProportion','MedianFiberLength', ...
        'MedianFA','MedianADC'};

    % Properties investigated in Layer 2.
    Cfg.Structural.PropertyIndices = [1,3,5,6,7];

    % Reference edge property: normalized fiber density.
    Cfg.Structural.ReferencePropertyIndex = 3;



    %% 6. Spectral filtering

    % Minimum number of retained harmonics and increment between
    % successive spectral spans in the reference parcellation.
    Cfg.Filtering.KMin = 5;
    Cfg.Filtering.KStep = 2;

    % Absolute spectral spans (KValues) are determined after
    % loading the atlas geometry, as they depend on the number
    % of retained regions.

    % Relative spectral spans used in Layer 1 to facilitate
    % comparisons across parcellations of different dimensions.
    Cfg.Filtering.SpectralFractions = 0.025:0.025:1;



    %% 7. Behavioral prediction

    % Candidate regularization parameters for kernel ridge
    % regression.
    Cfg.Prediction.Lambda = logspace(-4,4,400);

    % Number of outer training-test partitions.
    Cfg.Prediction.NumOuterSplits = 100;

    % Number of inner cross-validation folds used for
    % regularization parameter selection.
    Cfg.Prediction.NumInnerFolds = 3;

    % Target fraction of participants assigned to the test set.
    % The realized fraction may vary slightly when accounting
    % for familial relationships.
    Cfg.Prediction.LeftOutFraction = 0.2;

    % Seed used to generate the partitioning used in the paper.
    Cfg.Prediction.RandomSeed = 42;



    %% 8. Statistical inference

    % Significance threshold applied to Holm-adjusted p-values.
    Cfg.Statistics.Alpha = 0.05;

    % Minimum absolute difference in normalized prediction AUC
    % required in both sessions for a contrast to satisfy the
    % combined statistical, magnitude and consistency criteria.
    Cfg.Statistics.MinAbsDeltaAUC = 0.01;
end