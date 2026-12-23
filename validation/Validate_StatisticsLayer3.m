% Validate_StatisticsLayer3
%
% Validate the integrated statistical analysis
% of Layer 3 of Paper 3.
%
% DESCRIPTION
%
%   Constructs synthetic prediction archives
%   corresponding to individualized, population
%   and shuffled individualized harmonics.
%
%   Independently validates descriptive and
%   inferential statistics against historical
%   numerical expressions.
%
%   Particular attention is given to:
%
%       - Preservation of the four historical
%         core configurations.
%
%       - Preservation of the eight primary
%         Cognition hypotheses.
%
%       - Double-precision integration and
%         averaging.
%
%       - Descriptive contrast agreement across
%         all behavioral factors.
%
%       - Validity of shuffled donor assignments.
%
%       - Isolation of optional extensions from
%         the historical statistical family.
%
%       - Numerical invariance under consistent
%         behavioral factor permutation.
%
% OPTIONAL EXECUTION OPTIONS
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing migrated Layer 3
%       prediction archives and the individualized
%       normalized fiber density reference.
%
%       Default: empty.
%
%   ValidationOpts.EmpiricalExtensionFiles
%       Cell vector of additional empirical
%       archive filenames, relative to
%       EmpiricalDataDir.
%
%       Default: empty cell array.
%
% REQUIREMENTS
%
%   Paper3_StatisticsLayer3
%   Shared Paper 3 statistical utilities
%   Statistics and Machine Learning Toolbox
%
% NOTES
%
%   - Synthetic validation does not require
%     empirical imaging data.
%
%   - Synthetic effects have no scientific
%     interpretation.
%
%   - Donor validation verifies the stored
%     assignments, not their use during prediction.
%
%   - Historical numerical expressions are
%     evaluated independently of the production
%     statistical utilities.
%
%   - Structure-function similarity summaries
%     are validated separately.
%
%   - No empirical archives are modified.
%
% SEE ALSO
%
%   Validate_StatisticsLayer1,
%   Validate_StatisticsLayer2,
%   Validate_StatisticalInputs,
%   Validate_ComputeContrastStatistics,
%   Validate_ComputeCrossSessionFindings.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


if ~exist('ValidationOpts','var')

    ValidationOpts = struct();
end


if ~isfield(ValidationOpts,'EmpiricalDataDir')

    ValidationOpts.EmpiricalDataDir = '';
end


if ~isfield(ValidationOpts,'EmpiricalExtensionFiles')

    ValidationOpts.EmpiricalExtensionFiles = {};
end


Stream = RandStream('mt19937ar','Seed',271828);


Alpha = 0.05;

MinAbsDeltaAUC = 0.01;

Tolerance = 1e-12;

ProbabilityTolerance = 1e-10;


NumTests = 17;


Passed = false(NumTests,1);

Skipped = false(NumTests,1);


S = 60;

M = 100;

J = 3;

R = 216;


K = [5:2:215,216]';

NK = numel(K);


X = K/R;


ConfigurationFields = { ...
    'IND','POP_ALL','POP_CONS','IND_SHUFFLED'};


ConfigurationNames = { ...
    'Individualized', ...
    'AllEdges_AllValues', ...
    'ConsensusEdges_AllValues', ...
    'ShuffledIndividual_Realization01'};


ComparisonNames = { ...
    'POP_ALL_minus_IND'; ...
    'POP_CONS_minus_IND'};


PopulationNames = { ...
    'AllEdges_AllValues', ...
    'AllEdges_NonZeroValues', ...
    'ConsensusEdges_AllValues', ...
    'ConsensusEdges_NonZeroValues'};


FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};


SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};


CognitionIndex = 2;

ProcessingSpeedIndex = 3;


RegionIndices = [1:108,136:243]';


BaselineIndex = 1;

ContrastIndices = [2,3];


Counts = struct( ...
    'Metadata',0, ...
    'Support',0, ...
    'AUC',0, ...
    'Integration',0, ...
    'Curves',0, ...
    'Agreement',0, ...
    'Ranking',0, ...
    'Contrasts',0, ...
    'Inference',0, ...
    'Correction',0, ...
    'Reporting',0, ...
    'ContrastEffects',0, ...
    'Summary',0, ...
    'Pairing',0, ...
    'Donors',0, ...
    'Extensions',0, ...
    'Precision',0, ...
    'InvalidInputs',0, ...
    'Empirical',0);


Errors = struct( ...
    'AUC',0, ...
    'Integration',0, ...
    'Curves',0, ...
    'Agreement',0, ...
    'Ranking',0, ...
    'Contrasts',0, ...
    'Inference',0, ...
    'Holm',0, ...
    'Correction',0, ...
    'ContrastEffects',0, ...
    'Summary',0, ...
    'Permutation',0, ...
    'Extensions',0, ...
    'Precision',0, ...
    'Empirical',0);


NumEmpiricalArchives = 0;

NumEmpiricalExtensions = 0;


fprintf('\nLayer 3 statistical validation\n');

fprintf('==============================\n\n');


fprintf('Synthetic participants: %d\n',S);

fprintf('Outer partitions: %d\n',M);

fprintf('Inner folds: %d\n',J);

fprintf('Cortical regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Core configurations: 4\n');

fprintf('Primary hypotheses: 8\n\n');



%% 2. Construct synthetic prediction archives



%% 2.1. Prediction partitions

% Singleton families are sufficient for testing
% the integrated statistical analysis.
%
% Family-aware partitioning has been validated
% separately.

Splits = struct();


Splits.tt = cell(1,M);

Splits.leftout = cell(1,M);

Splits.train = cell(1,M);

Splits.test = cell(1,M);


NumTrain = zeros(M,1);

NumTest = zeros(M,1);


for m = 1:M

    Order = randperm(Stream,S);


    CurrentNumTest = 12-mod(m,2);


    OuterTest = sort(Order(1:CurrentNumTest));


    OuterTrain = sort( ...
        Order(CurrentNumTest+1:end));


    Splits.tt{m} = OuterTrain;

    Splits.leftout{m} = OuterTest;


    NumTrain(m) = numel(OuterTrain);

    NumTest(m) = numel(OuterTest);


    InnerOrder = OuterTrain( ...
        randperm(Stream,numel(OuterTrain)));


    Splits.train{m} = cell(1,J);

    Splits.test{m} = cell(1,J);


    for j = 1:J

        InnerTest = sort(InnerOrder(j:J:end));


        InnerTrain = setdiff(OuterTrain,InnerTest);


        Splits.train{m}{j} = InnerTrain;

        Splits.test{m}{j} = InnerTest;
    end
end


ExpectedCorrection = ...
    1/M+mean(NumTest./NumTrain);


NominalCorrection = 1/M+0.25;



%% 2.2. Prediction options

PredOpts = struct();


PredOpts.NumOuterSplits = M;

PredOpts.NumInnerFolds = J;

PredOpts.LeftOutFraction = 0.2;


PredOpts.Lambda = logspace(-4,4,25);


PredOpts.FamilyKernel = eye(S);


PredOpts.IncludeIntercept = false;


PredOpts.Covariate_REST1 = ...
    0.1+0.05*rand(Stream,S,1);


PredOpts.Covariate_REST2 = ...
    0.1+0.05*rand(Stream,S,1);


PredOpts.Splits = Splits;



%% 2.3. Common configuration

Cfg = struct();


Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.NumRegions = R;

Cfg.Atlas.NumRegionsFull = 274;


Cfg.Atlas.RegionIndices = RegionIndices(:)';


Cfg.Tasks.Names = SessionNames;

Cfg.Tasks.NumRuns = [2,2];

Cfg.Tasks.NumTimePoints = [1194,1194];


Cfg.Data.TR = 0.72;

Cfg.Data.ScrubbingThreshold = 0.5;


Cfg.Prediction.NumOuterSplits = M;

Cfg.Prediction.NumInnerFolds = J;

Cfg.Prediction.LeftOutFraction = 0.2;

Cfg.Prediction.Lambda = PredOpts.Lambda;



%% 2.4. Shared prediction profiles

Dimensions = [NK,M,4,2,2];


Base = 0.04+0.025*randn(Stream,Dimensions);


Profile = reshape( ...
    0.05*sin(pi*X),NK,1,1,1,1);


Base = Base+Profile;


PSProfile = reshape( ...
    0.04*cos(pi*X)-0.01,NK,1,1,1,1);


Base(:,:,ProcessingSpeedIndex,:,:) = ...
    PSProfile+0.01*randn(Stream,NK,M,1,2,2);



%% 2.5. Prescribed Cognition effects

% Dimensions:
%   Configuration x Session x Direction
%
% POP_ALL:
%   Low:  significant and sufficiently large.
%   High: significant but insufficiently large.
%
% POP_CONS:
%   Low:  opposite signs across sessions.
%   High: significant and sufficiently large.
%
% IND_SHUFFLED:
%   Deliberately large negative effects.
%   Must remain outside primary inference.

Effects = zeros(4,2,2);


Effects(:,:,1) = [ ...
     0.000, 0.000; ...
     0.035, 0.030; ...
     0.030,-0.030; ...
    -0.080,-0.070];


Effects(:,:,2) = [ ...
     0.000, 0.000; ...
     0.004, 0.005; ...
     0.040, 0.035; ...
    -0.090,-0.080];


SplitVariation = randn(Stream,1,M);


SplitVariation = SplitVariation ...
    -mean(SplitVariation);


SplitVariation = 0.001*SplitVariation/ ...
    std(SplitVariation,0,2);



%% 2.6. Construct valid shuffled donor assignments

% Use cyclic permutations independently within
% each outer partition.
%
% These are deliberately constructed valid
% derangements, not reproductions of the
% production random-number sequence.

DonorIndex = MakeDonors(Splits,S,M,1);



%% 2.7. Generate the four core archives

Archives = cell(1,4);


for p = 1:4

    Y = Base;


    if p ~= BaselineIndex

        Y = Y+0.002*randn(Stream,Dimensions);


        for s = 1:2

            for d = 1:2

                Y(:,:,CognitionIndex,s,d) = ...
                    Base(:,:,CognitionIndex,s,d) ...
                    +Effects(p,s,d) ...
                    +SplitVariation;
            end
        end
    end


    Results = struct();


    Results.R2 = Y;


    Results.R2_Cova = Y-0.15;


    Results.LambdaOpt = ...
        ones(size(Y))*PredOpts.Lambda(10);


    Results.KValues = K(:)';


    Results.Scale = 3;

    Results.NumRegions = R;


    Results.PropertyIndex = 3;


    Results.FactorNames = FactorNames;


    Results.SubjectIndices = (1:S)';



    %% Configuration-specific metadata

    switch p

        case 1

            Results.PropertyName = ...
                'NormalizedFiberDensity';


            Results.Completed = true(NK,1);


        case {2,3}

            Method = 2*p-3;


            Results.BasisType = ...
                'PopulationFromOuterTraining';


            Results.PopulationMethod = Method;


            Results.PopulationName = ...
                PopulationNames{Method};


            Results.NumDistanceBins = 20;


            Results.Completed = true(NK,M);


        case 4

            Results.BasisType = ...
                'ShuffledIndividualWithinOuterPartition';


            Results.Realization = 1;


            Results.SeedBase = 271828;


            Results.DonorIndex = DonorIndex;


            Results.Completed = true(NK,M);
    end


    Archives{p} = struct( ...
        'Results',Results, ...
        'PredOpts',PredOpts, ...
        'Cfg',Cfg);
end



%% 2.8. Execute production statistical routine

AnalysisTimer = tic;


Stats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC);


fprintf('Synthetic statistical analysis: %.4f seconds\n\n', ...
    toc(AnalysisTimer));



%% 3. Test 1: Output structure and metadata

RequiredFields = { ...
    'Metadata', ...
    'ConfigurationFields', ...
    'ConfigurationNames', ...
    'ConstructionNames', ...
    'BaselineIndex', ...
    'BaselineConfiguration', ...
    'ContrastIndices', ...
    'ContrastNames', ...
    'ComparisonNames', ...
    'NumRegions', ...
    'FactorNames', ...
    'SessionNames', ...
    'DirectionNames', ...
    'SubjectIndices', ...
    'KValues', ...
    'SpectralFractions', ...
    'ArchiveInfo', ...
    'DonorVerification', ...
    'AUC', ...
    'MeanAUC', ...
    'MeanCurves', ...
    'ContrastDifferences', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'RankingRho', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2', ...
    'ContrastSameSign', ...
    'ContrastMetadata', ...
    'Tests', ...
    'CrossSessionFindings', ...
    'Summary', ...
    'Extensions', ...
    'Resampling', ...
    'TestTrainRatio', ...
    'CorrectionFactor', ...
    'Alpha', ...
    'MinAbsDeltaAUC', ...
    'Notes'};


assert(isscalar(Stats));


assert(all(isfield(Stats,RequiredFields)));


Checks = [ ...
    Stats.Metadata.FormatVersion == 1; ...
    Stats.Metadata.Layer == 3; ...
    strcmp(Stats.Metadata.PredictionMetric,'R2'); ...
    strcmp(Stats.Metadata.PrimaryFactor,'Cognition'); ...
    Stats.Metadata.NumCoreConfigurations == 4; ...
    Stats.Metadata.NumExtensions == 0; ...
    Stats.Metadata.NumScientificContrasts == 2; ...
    Stats.Metadata.NumHypotheses == 8; ...
    Stats.Metadata.NumCrossSessionComparisons == 4; ...
    strcmp(Stats.Metadata.IntegrationPrecision,'double'); ...
    Stats.Metadata.AtlasScale == 3; ...
    Stats.Metadata.IsCortexOnly; ...
    Stats.Metadata.ReferencePropertyIndex == 3; ...
    Stats.Metadata.PairingVerified; ...
    Stats.Metadata.ShuffledDonorsVerified; ...
    Stats.BaselineIndex == BaselineIndex; ...
    strcmp(Stats.BaselineConfiguration,'IND'); ...
    isequal(Stats.ContrastIndices,ContrastIndices); ...
    isequal(Stats.ConfigurationFields,ConfigurationFields); ...
    isequal(Stats.ConfigurationNames,ConfigurationNames); ...
    isequal(Stats.ComparisonNames,ComparisonNames); ...
    isequal(Stats.FactorNames,FactorNames); ...
    isequal(Stats.SessionNames,SessionNames); ...
    isequal(Stats.DirectionNames,DirectionNames); ...
    isequal(Stats.SubjectIndices,(1:S)'); ...
    Stats.NumRegions == R; ...
    Stats.Alpha == Alpha; ...
    Stats.MinAbsDeltaAUC == MinAbsDeltaAUC; ...
    Stats.Tests.NumContrasts == 8; ...
    numel(Stats.CrossSessionFindings) == 4; ...
    height(Stats.ContrastMetadata) == 8; ...
    isequal(size(Stats.ArchiveInfo),[1,4]); ...
    isequal(size(Stats.AUC),[M,4,2,2,4]); ...
    isequal(size(Stats.MeanAUC),[4,2,2,4]); ...
    isequal(size(Stats.MeanCurves),[NK,4,2,2,4]); ...
    isequal(size(Stats.ContrastDifferences),[M,4,2,2,2]); ...
    isequal(size(Stats.CurveSpearman),[4,2,4]); ...
    isequal(size(Stats.CurvePearson),[4,2,4]); ...
    isequal(size(Stats.CurveMAD),[4,2,4]); ...
    isequal(size(Stats.CurveBias),[4,2,4]); ...
    isequal(size(Stats.RankingRho),[4,2]); ...
    isequal(size(Stats.ContrastEffectREST1),[4,2,2]); ...
    isequal(size(Stats.ContrastEffectREST2),[4,2,2]); ...
    isequal(size(Stats.ContrastSameSign),[4,2,2]); ...
    isempty(Stats.Extensions)];


assert(all(Checks), ...
    'Incorrect Layer 3 output metadata.');


Counts.Metadata = numel(RequiredFields) ...
    +numel(Checks)+1;


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Metadata checks: %d\n',Counts.Metadata);



%% 4. Test 2: Construction identity and spectral support

assert(isequal(Stats.KValues,K));


assert(isequal(Stats.SpectralFractions,X));


assert(numel(K) == 107);


assert(all(diff(K(1:end-1)) == 2));


assert(K(end)-K(end-1) == 1);


assert(X(end) == 1);


assert(abs(X(end)-X(1)-211/216) ...
    <= Tolerance);


Counts.Support = 7;


for p = 1:4

    I = Stats.ArchiveInfo{p};


    assert(I.Scale == 3);


    assert(I.IsCortexOnly);


    assert(I.NumRegions == R);


    assert(isequal( ...
        double(I.RegionIndices(:)),RegionIndices));


    assert(I.NumCutoffs == NK);


    assert(isequal(double(I.KValues(:)),K));


    assert(max(abs( ...
        I.ActualSpectralFractions(:)-X)) ...
        <= Tolerance);


    assert(strcmp( ...
        I.ConfigurationField,ConfigurationFields{p}));


    assert(strcmp( ...
        I.ConfigurationName,ConfigurationNames{p}));


    Counts.Support = Counts.Support+9;


    switch p

        case 1

            assert(strcmp( ...
                I.BasisType,'Individualized'));


            assert(I.PropertyIndex == 3);


            Counts.Support = Counts.Support+2;


        case {2,3}

            Method = 2*p-3;


            assert(strcmp( ...
                I.BasisType, ...
                'PopulationFromOuterTraining'));


            assert(I.PopulationMethod == Method);


            assert(strcmp( ...
                I.PopulationName,PopulationNames{Method}));


            assert(I.PropertyIndex == 3);


            assert(I.NumDistanceBins == 20);


            Counts.Support = Counts.Support+5;


        case 4

            assert(strcmp( ...
                I.BasisType, ...
                'ShuffledIndividualWithinOuterPartition'));


            assert(I.Realization == 1);


            assert(I.SeedBase == 271828);


            Counts.Support = Counts.Support+3;
    end
end


Passed(2) = true;


fprintf('Test 2 passed: construction identity and support.\n');

fprintf('  Construction and spectral checks: %d\n', ...
    Counts.Support);

fprintf('  Integration bounds: [%.12g, %.12g]\n', ...
    X(1),X(end));



%% 5. Test 3: Historical normalized AUC

[ReferenceAUC,ReferenceAUC_K,ReferenceCurves] = ...
    HistoricalPredictionStatistics(Archives,K,R);


ReferenceMeanAUC = reshape( ...
    mean(ReferenceAUC,1),4,2,2,4);


ReferenceMeanAUC_K = reshape( ...
    mean(ReferenceAUC_K,1),4,2,2,4);


Errors.AUC = CompareNumeric( ...
    Stats.AUC,ReferenceAUC,Tolerance);


Errors.AUC = max(Errors.AUC, ...
    CompareNumeric( ...
        Stats.MeanAUC,ReferenceMeanAUC,Tolerance));


Counts.AUC = numel(ReferenceAUC) ...
    +numel(ReferenceMeanAUC);



%% 5.1. Integration over K versus K/R

Errors.Integration = CompareNumeric( ...
    ReferenceAUC,ReferenceAUC_K,Tolerance);


Errors.Integration = max(Errors.Integration, ...
    CompareNumeric( ...
        ReferenceMeanAUC,ReferenceMeanAUC_K, ...
        Tolerance));


Counts.Integration = numel(ReferenceAUC) ...
    +numel(ReferenceMeanAUC);



%% 5.2. Terminal spectral interval

TerminalCurve = zeros(NK,1);


TerminalCurve(end) = 1;


ExpectedTerminalAUC = 1/(2*(K(end)-K(1)));


ObservedTerminalAUC = ...
    GSPTB_ComputeNormalizedAUC(X,TerminalCurve,1);


Errors.Integration = max(Errors.Integration, ...
    CompareNumeric( ...
        ObservedTerminalAUC,ExpectedTerminalAUC, ...
        Tolerance));


UniformAUC = trapz(TerminalCurve)/(NK-1);


assert(abs(UniformAUC-ExpectedTerminalAUC) ...
    > 1e-4);


Counts.Integration = Counts.Integration+2;



%% 5.3. Verify use of raw R2

Y = Archives{1}.Results.R2_Cova;


WrongAUC = trapz(X,double(Y(:,:,1,1,1)),1)/ ...
    (X(end)-X(1));


assert(all(abs( ...
    Stats.AUC(:,1,1,1,1)-WrongAUC(:)) > 0.10));


Passed(3) = true;


fprintf('Test 3 passed: historical normalized AUC.\n');

fprintf('  AUC comparisons: %d\n',Counts.AUC);

fprintf('  Integration convention checks: %d\n', ...
    Counts.Integration);

fprintf('  Maximum AUC error: %.12g\n',Errors.AUC);

fprintf('  Maximum integration error: %.12g\n', ...
    Errors.Integration);

fprintf('  Terminal-only AUC: %.12g\n', ...
    ObservedTerminalAUC);

fprintf('  Incorrect uniform-spacing AUC: %.12g\n', ...
    UniformAUC);



%% 6. Test 4: Historical mean prediction curves

Errors.Curves = CompareNumeric( ...
    Stats.MeanCurves,ReferenceCurves,Tolerance);


Counts.Curves = numel(ReferenceCurves);


Passed(4) = true;


fprintf('Test 4 passed: historical mean curves.\n');

fprintf('  Mean-curve comparisons: %d\n',Counts.Curves);

fprintf('  Maximum mean-curve error: %.12g\n', ...
    Errors.Curves);



%% 7. Test 5: Cross-session curve agreement

[Counts.Agreement,Errors.Agreement] = ...
    CheckCurveAgreement( ...
        Stats,ReferenceCurves,Tolerance);


Passed(5) = true;


fprintf('Test 5 passed: cross-session curve agreement.\n');

fprintf('  Agreement checks: %d\n',Counts.Agreement);

fprintf('  Maximum agreement error: %.12g\n', ...
    Errors.Agreement);



%% 8. Test 6: Configuration-ranking agreement

for b = 1:4

    for d = 1:2

        A = reshape( ...
            ReferenceMeanAUC(b,1,d,:),[],1);


        B = reshape( ...
            ReferenceMeanAUC(b,2,d,:),[],1);


        Expected = corr(A,B,'Type','Spearman');


        Error = CompareNumeric( ...
            Stats.RankingRho(b,d),Expected,Tolerance);


        Errors.Ranking = max(Errors.Ranking,Error);


        Counts.Ranking = Counts.Ranking+1;
    end
end


Passed(6) = true;


fprintf('Test 6 passed: configuration-ranking agreement.\n');

fprintf('  Ranking comparisons: %d\n',Counts.Ranking);

fprintf('  Maximum ranking error: %.12g\n', ...
    Errors.Ranking);



%% 9. Test 7: Primary contrast construction

ExpectedDifferences = nan(M,8);


HypothesisMap = zeros(2,2,2);


T = Stats.ContrastMetadata;


for c = 1:2

    p = ContrastIndices(c);


    for s = 1:2

        for d = 1:2

            Row = find( ...
                T.ContrastIndex == c & ...
                T.SessionIndex == s & ...
                T.DirectionIndex == d);


            assert(isscalar(Row));


            HypothesisMap(c,s,d) = Row;


            assert(T.ConfigurationA(Row) == 1);


            assert(T.ConfigurationB(Row) == p);


            assert(strcmp( ...
                T.ConfigurationFieldA(Row),'IND'));


            assert(strcmp( ...
                T.ConfigurationFieldB(Row), ...
                ConfigurationFields{p}));


            assert(strcmp( ...
                T.Comparison(Row),ComparisonNames{c}));


            Current = Stats.Tests.Results(Row);


            assert(strcmp( ...
                Current.Comparison,ComparisonNames{c}));


            assert(strcmp( ...
                Current.Session,SessionNames{s}));


            assert(strcmp( ...
                Current.Direction,DirectionNames{d}));


            assert(isequal(Current.X(:),X));


            A = ReferenceAUC(:,CognitionIndex,s,d,1);


            B = ReferenceAUC(:,CognitionIndex,s,d,p);


            ExpectedDifferences(:,Row) = B-A;


            C = Current.Statistics;


            Expected = [mean(A),mean(B),mean(B-A)];


            Observed = [ ...
                C.MeanA,C.MeanB,C.MeanDifference];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            Errors.Contrasts = max( ...
                Errors.Contrasts,Error);


            Error = CompareNumeric( ...
                C.MeanDifference,Effects(p,s,d), ...
                Tolerance);


            Errors.Contrasts = max( ...
                Errors.Contrasts,Error);


            Counts.Contrasts = Counts.Contrasts+14;
        end
    end
end


assert(numel(unique(HypothesisMap(:))) == 8);


assert(numel(unique({Stats.Tests.Results.Name})) == 8);


assert(~any(T.ConfigurationB == 4));


assert(~any(T.ConfigurationA == 4));


Counts.Contrasts = Counts.Contrasts+4;


Passed(7) = true;


fprintf('Test 7 passed: primary contrast construction.\n');

fprintf('  Primary hypotheses: 8\n');

fprintf('  Contrast checks: %d\n',Counts.Contrasts);

fprintf('  Maximum contrast error: %.12g\n', ...
    Errors.Contrasts);



%% 10. Test 8: Independent inferential statistics

[Inference,Diagnostics] = CheckInference( ...
    Stats,ExpectedDifferences,NumTrain,NumTest, ...
    Tolerance,ProbabilityTolerance);


Counts.Inference = Inference.NumChecks;


Counts.Correction = Diagnostics.NumChecks;


Errors.Inference = Inference.MaxError;


Errors.Holm = Inference.MaxHolmError;


Errors.Correction = Diagnostics.MaxError;


ExpectedP = Inference.P;


ExpectedHolm = Inference.PHolm;


ExpectedDelta = Inference.Delta;


assert(abs(Stats.CorrectionFactor- ...
    ExpectedCorrection) <= Tolerance);


assert(isequal( ...
    Stats.TestTrainRatio,NumTest./NumTrain));


assert(Diagnostics.NominalCorrection == ...
    NominalCorrection);


Passed(8) = true;


fprintf('Test 8 passed: independent inferential statistics.\n');

fprintf('  Inferential checks: %d\n',Counts.Inference);

fprintf('  Correction comparison checks: %d\n', ...
    Counts.Correction);


PrintCorrectionDiagnostics(Diagnostics);


fprintf('  Maximum inferential error: %.12g\n', ...
    Errors.Inference);

fprintf('  Maximum Holm error: %.12g\n',Errors.Holm);

fprintf('  Maximum correction comparison error: %.12g\n', ...
    Errors.Correction);



%% 11. Test 9: Cross-session reporting criteria

F = Stats.CrossSessionFindings;


ExpectedRetained = false(2,2);


ExpectedReplicated = false(2,2);


for c = 1:2

    for d = 1:2

        H1 = HypothesisMap(c,1,d);

        H2 = HypothesisMap(c,2,d);


        Delta1 = ExpectedDelta(H1);

        Delta2 = ExpectedDelta(H2);


        BothSignificant = ...
            ExpectedHolm(H1) < Alpha && ...
            ExpectedHolm(H2) < Alpha;


        SameDirection = ...
            sign(Delta1) == sign(Delta2) && ...
            Delta1 ~= 0 && Delta2 ~= 0;


        BothLargeEnough = ...
            abs(Delta1) >= MinAbsDeltaAUC && ...
            abs(Delta2) >= MinAbsDeltaAUC;


        Replicated = BothSignificant && SameDirection;


        Retain = Replicated && BothLargeEnough;


        ExpectedReplicated(c,d) = Replicated;


        ExpectedRetained(c,d) = Retain;


        Row = find( ...
            strcmp({F.Comparison},ComparisonNames{c}) & ...
            strcmp({F.Direction},DirectionNames{d}));


        assert(isscalar(Row));


        Current = F(Row);


        CompareNumeric( ...
            Current.DeltaAUC_REST1,Delta1,Tolerance);


        CompareNumeric( ...
            Current.DeltaAUC_REST2,Delta2,Tolerance);


        assert(Current.BothSignificant == ...
            BothSignificant);


        assert(Current.SameDirection == SameDirection);


        assert(Current.BothLargeEnough == ...
            BothLargeEnough);


        assert(Current.Replicated == Replicated);


        assert(Current.RetainInMainText == Retain);


        Counts.Reporting = Counts.Reporting+8;
    end
end



%% 11.1. Verify prescribed outcomes

PrescribedReplicated = logical([1,1;0,1]);


PrescribedRetained = logical([1,0;0,1]);


assert(isequal( ...
    ExpectedReplicated,PrescribedReplicated));


assert(isequal( ...
    ExpectedRetained,PrescribedRetained));


Counts.Reporting = Counts.Reporting+2;



%% 11.2. Custom reporting threshold

StrictStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,0.10);


assert(isequal(StrictStats.Tests.P,Stats.Tests.P));


assert(isequal( ...
    StrictStats.Tests.PHolm,Stats.Tests.PHolm));


assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));


assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Stats.CrossSessionFindings.Replicated]));


Counts.Reporting = Counts.Reporting+4;


Passed(9) = true;


fprintf('Test 9 passed: cross-session reporting criteria.\n');

fprintf('  Reporting checks: %d\n',Counts.Reporting);

fprintf('  Matched cross-session comparisons: 4\n');

fprintf('  Synthetic replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('  Synthetic retained comparisons: %d\n', ...
    nnz(ExpectedRetained));



%% 12. Test 10: Descriptive contrast agreement

ReferenceDifferences = nan(M,4,2,2,2);


for c = 1:2

    p = ContrastIndices(c);


    ReferenceDifferences(:,:,:,:,c) = ...
        ReferenceAUC(:,:,:,:,p) ...
        -ReferenceAUC(:,:,:,:,1);
end


Errors.ContrastEffects = CompareNumeric( ...
    Stats.ContrastDifferences, ...
    ReferenceDifferences,Tolerance);


Counts.ContrastEffects = numel(ReferenceDifferences);



%% 12.1. Independent descriptive effects

EffectREST1 = nan(4,2,2);

EffectREST2 = nan(4,2,2);


for b = 1:4

    for d = 1:2

        for c = 1:2

            EffectREST1(b,d,c) = mean( ...
                ReferenceDifferences(:,b,1,d,c));


            EffectREST2(b,d,c) = mean( ...
                ReferenceDifferences(:,b,2,d,c));
        end
    end
end


SameSign = ...
    (EffectREST1 > 0 & EffectREST2 > 0) | ...
    (EffectREST1 < 0 & EffectREST2 < 0);


Errors.ContrastEffects = max( ...
    Errors.ContrastEffects, ...
    CompareNumeric( ...
        Stats.ContrastEffectREST1, ...
        EffectREST1,Tolerance));


Errors.ContrastEffects = max( ...
    Errors.ContrastEffects, ...
    CompareNumeric( ...
        Stats.ContrastEffectREST2, ...
        EffectREST2,Tolerance));


assert(isequal(Stats.ContrastSameSign,SameSign));


Counts.ContrastEffects = Counts.ContrastEffects ...
    +numel(EffectREST1) ...
    +numel(EffectREST2) ...
    +numel(SameSign);



%% 12.2. Explicit zero-effect cases

% Construct identical baseline and population
% prediction curves for selected nonprimary
% factors and sessions.

ZeroArchives = Archives;


ZeroArchives{2}.Results.R2(:,:,1,1,1) = ...
    ZeroArchives{1}.Results.R2(:,:,1,1,1);


ZeroArchives{2}.Results.R2(:,:,4,:,2) = ...
    ZeroArchives{1}.Results.R2(:,:,4,:,2);


ZeroStats = Paper3_StatisticsLayer3( ...
    ZeroArchives,Alpha,MinAbsDeltaAUC);


assert(abs( ...
    ZeroStats.ContrastEffectREST1(1,1,1)) ...
    <= Tolerance);


assert(abs( ...
    ZeroStats.ContrastEffectREST1(4,2,1)) ...
    <= Tolerance);


assert(abs( ...
    ZeroStats.ContrastEffectREST2(4,2,1)) ...
    <= Tolerance);


% Confirm exact zero differences before
% evaluating the strict nonzero-sign criterion.

assert(all( ...
    ZeroStats.ContrastDifferences(:,1,1,1,1) == 0));


assert(all( ...
    ZeroStats.ContrastDifferences(:,4,1,2,1) == 0));


assert(all( ...
    ZeroStats.ContrastDifferences(:,4,2,2,1) == 0));


assert(~ZeroStats.ContrastSameSign(1,1,1));


assert(~ZeroStats.ContrastSameSign(4,2,1));


Counts.ContrastEffects = Counts.ContrastEffects+8;


Passed(10) = true;


fprintf('Test 10 passed: descriptive contrast agreement.\n');

fprintf('  Descriptive contrast checks: %d\n', ...
    Counts.ContrastEffects);

fprintf('  Maximum contrast effect error: %.12g\n', ...
    Errors.ContrastEffects);



%% 13. Test 11: Historical behavioral summary tables

[Counts.Summary,Errors.Summary] = ...
    CheckBehavioralSummary( ...
        Stats.Summary, ...
        ReferenceCurves,ReferenceMeanAUC_K, ...
        K,ConfigurationFields, ...
        CognitionIndex,ProcessingSpeedIndex, ...
        Tolerance);


Passed(11) = true;


fprintf('Test 11 passed: behavioral summary tables.\n');

fprintf('  Cognition rows: %d\n', ...
    height(Stats.Summary.BehaviorCognition));

fprintf('  Processing Speed rows: %d\n', ...
    height(Stats.Summary.BehaviorProcessingSpeed));

fprintf('  Cross-session rows: %d\n', ...
    height(Stats.Summary.CrossSession));

fprintf('  Summary checks: %d\n',Counts.Summary);

fprintf('  Maximum summary error: %.12g\n', ...
    Errors.Summary);



%% 14. Test 12: Factor ordering and archive pairing



%% 14.1. Consistent behavioral factor permutation

Order = [4,3,1,2];


Permuted = Archives;


for p = 1:4

    Q = Permuted{p}.Results;


    Q.FactorNames = Q.FactorNames(Order);


    Q.R2 = Q.R2(:,:,Order,:,:);


    Q.R2_Cova = Q.R2_Cova(:,:,Order,:,:);


    Q.LambdaOpt = Q.LambdaOpt(:,:,Order,:,:);


    Permuted{p}.Results = Q;
end


PermutedStats = Paper3_StatisticsLayer3( ...
    Permuted,Alpha,MinAbsDeltaAUC);


assert(isequal( ...
    PermutedStats.FactorNames,FactorNames(Order)));


PermutationErrors = zeros(12,1);


PermutationErrors(1) = CompareNumeric( ...
    PermutedStats.AUC, ...
    Stats.AUC(:,Order,:,:,:),Tolerance);


PermutationErrors(2) = CompareNumeric( ...
    PermutedStats.MeanAUC, ...
    Stats.MeanAUC(Order,:,:,:),Tolerance);


PermutationErrors(3) = CompareNumeric( ...
    PermutedStats.MeanCurves, ...
    Stats.MeanCurves(:,Order,:,:,:),Tolerance);


PermutationErrors(4) = CompareNumeric( ...
    PermutedStats.ContrastDifferences, ...
    Stats.ContrastDifferences(:,Order,:,:,:), ...
    Tolerance);


PermutationErrors(5) = CompareNumeric( ...
    PermutedStats.CurveSpearman, ...
    Stats.CurveSpearman(Order,:,:),Tolerance);


PermutationErrors(6) = CompareNumeric( ...
    PermutedStats.CurvePearson, ...
    Stats.CurvePearson(Order,:,:),Tolerance);


PermutationErrors(7) = CompareNumeric( ...
    PermutedStats.CurveMAD, ...
    Stats.CurveMAD(Order,:,:),Tolerance);


PermutationErrors(8) = CompareNumeric( ...
    PermutedStats.CurveBias, ...
    Stats.CurveBias(Order,:,:),Tolerance);


PermutationErrors(9) = CompareNumeric( ...
    PermutedStats.RankingRho, ...
    Stats.RankingRho(Order,:),Tolerance);


PermutationErrors(10) = CompareNumeric( ...
    PermutedStats.ContrastEffectREST1, ...
    Stats.ContrastEffectREST1(Order,:,:), ...
    Tolerance);


PermutationErrors(11) = CompareNumeric( ...
    PermutedStats.ContrastEffectREST2, ...
    Stats.ContrastEffectREST2(Order,:,:), ...
    Tolerance);


assert(isequal( ...
    PermutedStats.ContrastSameSign, ...
    Stats.ContrastSameSign(Order,:,:)));


CompareNumeric( ...
    PermutedStats.Tests.P,Stats.Tests.P, ...
    ProbabilityTolerance);


CompareNumeric( ...
    PermutedStats.Tests.PHolm,Stats.Tests.PHolm, ...
    ProbabilityTolerance);


assert(isequal( ...
    PermutedStats.Tests.Significant, ...
    Stats.Tests.Significant));


[FindingChecks,FindingError] = CompareFindings( ...
    PermutedStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings, ...
    Tolerance,ProbabilityTolerance);


[SummaryChecks,SummaryError] = CompareSummaries( ...
    PermutedStats.Summary,Stats.Summary,Tolerance);


PermutationErrors(12) = SummaryError;


Errors.Permutation = max( ...
    [PermutationErrors;FindingError]);


Counts.Pairing = Counts.Pairing+16 ...
    +FindingChecks+SummaryChecks;



%% 14.2. Archive orientation

ColumnStats = Paper3_StatisticsLayer3( ...
    Archives(:),Alpha,MinAbsDeltaAUC);


assert(isequaln(ColumnStats,Stats));


Counts.Pairing = Counts.Pairing+1;



%% 14.3. Default reporting options

DefaultStats = Paper3_StatisticsLayer3(Archives);


assert(isequaln(DefaultStats,Stats));


Counts.Pairing = Counts.Pairing+1;



%% 14.4. Verify all archive pairings

for p = 1:4

    I = Paper3_ValidateStatisticalInputs( ...
        Archives{1},Archives{p});


    assert(I.PairingVerified);


    assert(isequal(I.NumTrain,NumTrain));


    assert(isequal(I.NumTest,NumTest));


    assert(abs(I.Correction-ExpectedCorrection) ...
        <= Tolerance);


    Counts.Pairing = Counts.Pairing+4;
end


Passed(12) = true;


fprintf('Test 12 passed: factor ordering and pairing.\n');

fprintf('  Pairing and ordering checks: %d\n', ...
    Counts.Pairing);

fprintf('  Maximum permutation AUC error: %.12g\n', ...
    PermutationErrors(1));

fprintf('  Maximum permutation mean AUC error: %.12g\n', ...
    PermutationErrors(2));

fprintf('  Maximum permutation curve error: %.12g\n', ...
    PermutationErrors(3));

fprintf('  Maximum permutation summary error: %.12g\n', ...
    PermutationErrors(12));

fprintf('  Maximum overall permutation error: %.12g\n', ...
    Errors.Permutation);



%% 15. Test 13: Shuffled donor assignments



%% 15.1. Independently verify valid assignments

[Counts.Donors,DonorCounts] = CheckDonors( ...
    DonorIndex,Splits,S,M,Stats.DonorVerification);


assert(isequaln( ...
    Stats.ArchiveInfo{4}.DonorVerification, ...
    Stats.DonorVerification));


Counts.Donors = Counts.Donors+1;



%% 15.2. Alternative valid donor assignments

AlternativeDonors = MakeDonors(Splits,S,M,2);


assert(~isequal(AlternativeDonors,DonorIndex));


AlternativeArchives = Archives;


AlternativeArchives{4}.Results.DonorIndex = ...
    AlternativeDonors;


AlternativeStats = Paper3_StatisticsLayer3( ...
    AlternativeArchives,Alpha,MinAbsDeltaAUC);


[AdditionalChecks,~] = CheckDonors( ...
    AlternativeDonors,Splits,S,M, ...
    AlternativeStats.DonorVerification);


Counts.Donors = Counts.Donors+AdditionalChecks;


assert(isequaln(AlternativeStats.Tests,Stats.Tests));


assert(isequaln( ...
    AlternativeStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings));


Counts.Donors = Counts.Donors+2;



%% 15.3. Invalid donor assignments

DonorCases = cell(0,3);


% Self-assignment.

Bad = Archives;

Bad{4}.Results.DonorIndex(1,1) = 1;


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Self-donor assignment', ...
    'Self-donor assignment'};


% Duplicated donor without introducing a
% self-assignment.

Bad = Archives;


Recipient = 1;


OtherRecipient = find( ...
    DonorIndex(:,1) ~= Recipient & ...
    DonorIndex(:,1) ~= DonorIndex(Recipient,1), ...
    1);


Bad{4}.Results.DonorIndex(Recipient,1) = ...
    DonorIndex(OtherRecipient,1);


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Duplicated donor', ...
    'not a permutation'};


% Swap a training donor and a testing donor.
% This preserves the global permutation but
% violates partition membership.

Bad = Archives;


TrainRecipient = Splits.tt{1}(1);


TestRecipient = Splits.leftout{1}(1);


Rows = [TrainRecipient,TestRecipient];


Bad{4}.Results.DonorIndex(Rows,1) = ...
    Bad{4}.Results.DonorIndex(fliplr(Rows),1);


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Cross-partition donor assignment', ...
    'Invalid training donor permutation'};


% Invalid participant positions.

Bad = Archives;

Bad{4}.Results.DonorIndex(1,1) = 0;


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Zero donor index',''};


Bad = Archives;

Bad{4}.Results.DonorIndex(1,1) = S+1;


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Out-of-range donor index',''};


Bad = Archives;

Bad{4}.Results.DonorIndex(1,1) = 1.5;


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Noninteger donor index',''};


Bad = Archives;

Bad{4}.Results.DonorIndex(1,1) = NaN;


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Nonfinite donor index',''};


Bad = Archives;

Bad{4}.Results.DonorIndex = DonorIndex';


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Transposed donor matrix', ...
    'Incorrect shuffled donor dimensions'};


Bad = Archives;

Bad{4}.Results.DonorIndex(:,end) = [];


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing donor partition', ...
    'Incorrect shuffled donor dimensions'};


Bad = Archives;

Bad{4}.Results = rmfield( ...
    Bad{4}.Results,'DonorIndex');


DonorCases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing donor metadata', ...
    'Missing shuffled metadata'};


for c = 1:size(DonorCases,1)

    ExpectFailure( ...
        DonorCases{c,1}, ...
        DonorCases{c,2}, ...
        DonorCases{c,3});
end


NumRejectedDonorCases = size(DonorCases,1);


Passed(13) = true;


fprintf('Test 13 passed: shuffled donor verification.\n');

fprintf('  Donor checks: %d\n',Counts.Donors);

fprintf('  Core donor assignments: %d\n', ...
    DonorCounts.NumAssignments);

fprintf('  Core training assignments: %d\n', ...
    DonorCounts.NumTrainingAssignments);

fprintf('  Core testing assignments: %d\n', ...
    DonorCounts.NumTestingAssignments);

fprintf('  Verified within-partition permutations: %d\n', ...
    DonorCounts.NumVerifiedPermutations);

fprintf('  Self-assignments: 0\n');

fprintf('  Cross-partition assignments: 0\n');

fprintf('  Invalid donor cases rejected: %d/%d\n', ...
    NumRejectedDonorCases,size(DonorCases,1));



%% 16. Test 14: Optional descriptive extensions



%% 16.1. Construct four extension archives

% Two additional population constructions and
% two additional shuffled realizations.

ExtensionArchives = cell(1,4);


ExtensionNames = { ...
    'AllEdges_NonZeroValues', ...
    'ConsensusEdges_NonZeroValues', ...
    'ShuffledIndividual_Realization02', ...
    'ShuffledIndividual_Realization03'};


for e = 1:4

    if e <= 2

        Method = 2*e;


        Current = Archives{e+1};


        Current.Results.PopulationMethod = Method;


        Current.Results.PopulationName = ...
            PopulationNames{Method};

    else

        Realization = e-1;


        Current = Archives{4};


        Current.Results.Realization = Realization;


        Current.Results.DonorIndex = ...
            MakeDonors(Splits,S,M,Realization);
    end


    % Give each extension a distinct prediction
    % profile, including effects larger than
    % those of the core population constructions.

    Current.Results.R2 = ...
        Current.Results.R2 ...
        +0.025*e ...
        +0.002*randn(Stream,Dimensions);


    Current.Results.R2_Cova = ...
        Current.Results.R2-0.15;


    ExtensionArchives{e} = Current;
end



%% 16.2. Execute with optional extensions

ExtendedStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC, ...
    ExtensionArchives);


assert(ExtendedStats.Metadata.NumExtensions == 4);


assert(numel(ExtendedStats.Extensions) == 4);


assert(isequal( ...
    {ExtendedStats.Extensions.ConfigurationName}, ...
    ExtensionNames));


Counts.Extensions = Counts.Extensions+3;



%% 16.3. Verify exact core-output isolation

Core = ExtendedStats;


Core.Extensions = Stats.Extensions;


Core.Metadata.NumExtensions = 0;


CoreFields = fieldnames(Stats);


for f = 1:numel(CoreFields)

    Name = CoreFields{f};


    assert(isequaln(Core.(Name),Stats.(Name)), ...
        'Extension modified core output: %s.',Name);


    Counts.Extensions = Counts.Extensions+1;
end


assert(ExtendedStats.Tests.NumContrasts == 8);


assert(numel(ExtendedStats.CrossSessionFindings) == 4);


Counts.Extensions = Counts.Extensions+2;



%% 16.4. Independent extension statistics

for e = 1:4

    E = ExtendedStats.Extensions(e);


    Current = ExtensionArchives{e};


    [ExpectedAUC,ExpectedAUC_K,ExpectedCurves] = ...
        HistoricalPredictionStatistics( ...
            {Current},K,R);


    ExpectedMeanAUC = reshape( ...
        mean(ExpectedAUC,1),4,2,2);


    ExpectedMeanAUC_K = reshape( ...
        mean(ExpectedAUC_K,1),4,2,2);


    ExpectedEffect = reshape( ...
        mean(ExpectedAUC-ReferenceAUC(:,:,:,:,1),1), ...
        4,2,2);


    Error = CompareNumeric( ...
        E.AUC,ExpectedAUC,Tolerance);


    Errors.Extensions = max(Errors.Extensions,Error);


    Error = CompareNumeric( ...
        E.MeanAUC,ExpectedMeanAUC,Tolerance);


    Errors.Extensions = max(Errors.Extensions,Error);


    Error = CompareNumeric( ...
        E.MeanCurves,ExpectedCurves,Tolerance);


    Errors.Extensions = max(Errors.Extensions,Error);


    Error = CompareNumeric( ...
        E.MeanEffectVsIndividual, ...
        ExpectedEffect,Tolerance);


    Errors.Extensions = max(Errors.Extensions,Error);


    Counts.Extensions = Counts.Extensions ...
        +numel(ExpectedAUC) ...
        +numel(ExpectedMeanAUC) ...
        +numel(ExpectedCurves) ...
        +numel(ExpectedEffect);


    [AgreementChecks,AgreementError] = ...
        CheckCurveAgreement(E,ExpectedCurves,Tolerance);


    Counts.Extensions = Counts.Extensions ...
        +AgreementChecks;


    Errors.Extensions = max( ...
        Errors.Extensions,AgreementError);


    [SummaryChecks,SummaryError] = ...
        CheckBehavioralSummary( ...
            E.Summary,ExpectedCurves, ...
            ExpectedMeanAUC_K,K, ...
            ExtensionNames(e), ...
            CognitionIndex,ProcessingSpeedIndex, ...
            Tolerance);


    Counts.Extensions = Counts.Extensions ...
        +SummaryChecks;


    Errors.Extensions = max( ...
        Errors.Extensions,SummaryError);


    assert(~isfield(E,'Tests'));


    assert(~isfield(E,'CrossSessionFindings'));


    Counts.Extensions = Counts.Extensions+2;


    if e <= 2

        assert(E.PopulationMethod == 2*e);


        assert(isempty(E.Realization));


        assert(isempty(E.DonorVerification));


        Counts.Extensions = Counts.Extensions+3;

    else

        assert(E.Realization == e-1);


        assert(isempty(E.PopulationMethod));


        [AdditionalChecks,~] = CheckDonors( ...
            Current.Results.DonorIndex, ...
            Splits,S,M,E.DonorVerification);


        Counts.Extensions = Counts.Extensions ...
            +AdditionalChecks+2;
    end
end



%% 16.5. Canonical extension ordering

ExtensionOrder = [4,2,1,3];


ReorderedStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC, ...
    ExtensionArchives(ExtensionOrder));


assert(isequaln(ReorderedStats,ExtendedStats));


ColumnExtensionStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC, ...
    ExtensionArchives(:));


assert(isequaln(ColumnExtensionStats,ExtendedStats));


Counts.Extensions = Counts.Extensions+2;



%% 16.6. Partial and empty extension sets

PartialStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC, ...
    ExtensionArchives([4,1]));


assert(PartialStats.Metadata.NumExtensions == 2);


assert(isequal( ...
    {PartialStats.Extensions.ConfigurationName}, ...
    ExtensionNames([1,4])));


assert(isequaln( ...
    PartialStats.Extensions, ...
    ExtendedStats.Extensions([1,4])));


PartialCore = PartialStats;


PartialCore.Extensions = Stats.Extensions;


PartialCore.Metadata.NumExtensions = 0;


assert(isequaln(PartialCore,Stats));


EmptyStats = Paper3_StatisticsLayer3( ...
    Archives,Alpha,MinAbsDeltaAUC,{});


assert(isequaln(EmptyStats,Stats));


Counts.Extensions = Counts.Extensions+5;



%% 16.7. Shuffled control remains descriptive

ChangedControl = Archives;


ChangedControl{4}.Results.R2 = ...
    ChangedControl{4}.Results.R2-0.50;


ControlStats = Paper3_StatisticsLayer3( ...
    ChangedControl,Alpha,MinAbsDeltaAUC);


assert(isequaln(ControlStats.Tests,Stats.Tests));


assert(isequaln( ...
    ControlStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings));


assert(isequaln( ...
    ControlStats.ContrastDifferences, ...
    Stats.ContrastDifferences));


assert(~isequal( ...
    ControlStats.AUC(:,:,:,:,4), ...
    Stats.AUC(:,:,:,:,4)));


Counts.Extensions = Counts.Extensions+4;


Passed(14) = true;


fprintf('Test 14 passed: optional descriptive extensions.\n');

fprintf('  Extension configurations: %d\n', ...
    numel(ExtendedStats.Extensions));

fprintf('  Extension checks: %d\n',Counts.Extensions);

fprintf('  Core output fields preserved exactly: %d\n', ...
    numel(CoreFields));

fprintf('  Primary hypotheses with extensions: %d\n', ...
    ExtendedStats.Tests.NumContrasts);

fprintf('  Maximum extension error: %.12g\n', ...
    Errors.Extensions);



%% 17. Test 15: Prediction precision

% Compare production results against independent
% double-precision expressions applied to the
% actual stored values.
%
% Do not require single-precision inputs to
% reproduce the original unquantized double
% prediction values exactly.

PrecisionCases = { ...
    [1,2,3,4], ...
    [2,4], ...
    1};


MaxQuantizationEffect = 0;


for c = 1:numel(PrecisionCases)

    CurrentArchives = Archives;


    SingleIndices = PrecisionCases{c};


    for p = SingleIndices

        Q = CurrentArchives{p}.Results;


        Q.R2 = single(Q.R2);


        Q.R2_Cova = single(Q.R2_Cova);


        Q.LambdaOpt = single(Q.LambdaOpt);


        CurrentArchives{p}.Results = Q;
    end


    CurrentStats = Paper3_StatisticsLayer3( ...
        CurrentArchives,Alpha,MinAbsDeltaAUC);


    [ExpectedAUC,ExpectedAUC_K,ExpectedCurves] = ...
        HistoricalPredictionStatistics( ...
            CurrentArchives,K,R);


    ExpectedMeanAUC = reshape( ...
        mean(ExpectedAUC,1),4,2,2,4);


    ExpectedMeanAUC_K = reshape( ...
        mean(ExpectedAUC_K,1),4,2,2,4);


    assert(isa(CurrentStats.AUC,'double'));


    assert(isa(CurrentStats.MeanAUC,'double'));


    assert(isa(CurrentStats.MeanCurves,'double'));


    Counts.Precision = Counts.Precision+3;


    Error = CompareNumeric( ...
        CurrentStats.AUC,ExpectedAUC,Tolerance);


    Errors.Precision = max(Errors.Precision,Error);


    Error = CompareNumeric( ...
        CurrentStats.MeanAUC,ExpectedMeanAUC,Tolerance);


    Errors.Precision = max(Errors.Precision,Error);


    Error = CompareNumeric( ...
        CurrentStats.MeanCurves,ExpectedCurves,Tolerance);


    Errors.Precision = max(Errors.Precision,Error);


    Counts.Precision = Counts.Precision ...
        +numel(ExpectedAUC) ...
        +numel(ExpectedMeanAUC) ...
        +numel(ExpectedCurves);



    %% 17.1. Independent precision-specific inference

    D = BuildReferenceDifferences( ...
        CurrentStats,ExpectedAUC,CognitionIndex);


    [CurrentInference,CurrentDiagnostics] = ...
        CheckInference( ...
            CurrentStats,D,NumTrain,NumTest, ...
            Tolerance,ProbabilityTolerance);


    Counts.Precision = Counts.Precision ...
        +CurrentInference.NumChecks ...
        +CurrentDiagnostics.NumChecks;


    Errors.Precision = max( ...
        [Errors.Precision, ...
         CurrentInference.MaxError, ...
         CurrentInference.MaxHolmError, ...
         CurrentDiagnostics.MaxError]);



    %% 17.2. Precision-specific descriptive agreement

    [AgreementChecks,AgreementError] = ...
        CheckCurveAgreement( ...
            CurrentStats,ExpectedCurves,Tolerance);


    Counts.Precision = Counts.Precision ...
        +AgreementChecks;


    Errors.Precision = max( ...
        Errors.Precision,AgreementError);


    [SummaryChecks,SummaryError] = ...
        CheckBehavioralSummary( ...
            CurrentStats.Summary, ...
            ExpectedCurves,ExpectedMeanAUC_K, ...
            K,ConfigurationFields, ...
            CognitionIndex,ProcessingSpeedIndex, ...
            Tolerance);


    Counts.Precision = Counts.Precision+SummaryChecks;


    Errors.Precision = max( ...
        Errors.Precision,SummaryError);



    %% 17.3. Quantify input quantization effects

    Difference = abs(CurrentStats.AUC-Stats.AUC);


    MaxQuantizationEffect = max( ...
        MaxQuantizationEffect,max(Difference(:)));


    assert(isequal( ...
        CurrentStats.Tests.Significant, ...
        Stats.Tests.Significant));


    assert(isequal( ...
        [CurrentStats.CrossSessionFindings. ...
            RetainInMainText], ...
        [Stats.CrossSessionFindings. ...
            RetainInMainText]));


    Counts.Precision = Counts.Precision+2;
end


Passed(15) = true;


fprintf('Test 15 passed: prediction precision.\n');

fprintf('  Precision configurations: %d\n', ...
    numel(PrecisionCases));

fprintf('  Precision checks: %d\n',Counts.Precision);

fprintf('  Maximum precision validation error: %.12g\n', ...
    Errors.Precision);

fprintf('  Maximum input quantization effect: %.12g\n', ...
    MaxQuantizationEffect);



%% 18. Test 16: Invalid archive rejection

Cases = cell(0,3);



%% 18.1. Invalid top-level inputs

Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives(1:3)), ...
    'Missing core configuration', ...
    'four-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3([Archives,Archives]), ...
    'Excess core configurations', ...
    'four-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(struct()), ...
    'Noncell core input', ...
    'four-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives,0), ...
    'Invalid Alpha: zero',''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives,1), ...
    'Invalid Alpha: one',''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives,NaN), ...
    'Invalid Alpha: NaN',''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives,Alpha,-0.01), ...
    'Negative magnitude threshold',''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Archives,Alpha,Inf), ...
    'Nonfinite magnitude threshold',''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,struct()), ...
    'Noncell extension input', ...
    'ExtensionArchives must be a cell vector'};



%% 18.2. Incorrect core configuration identity

Bad = Archives;

Bad{3} = [];


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing population archive', ...
    'Prediction archive pairing was not verified'};


Bad = Archives;

Bad([2,3]) = Bad([3,2]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Swapped population constructions', ...
    'Incorrect population construction method'};


Bad = Archives;

Bad{1}.Results.PropertyIndex = 1;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect individualized structural property', ...
    'Incorrect reference structural property index'};


Bad = Archives;

Bad{1}.Results.PropertyName = 'FiberCount';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect individualized property name', ...
    'Expected individualized NFD reference'};


Bad = Archives;

Bad{1}.Results = rmfield( ...
    Bad{1}.Results,'PropertyName');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing individualized property name', ...
    'Missing reference structural property name'};


Bad = Archives;

Bad{2}.Results.BasisType = 'IncorrectBasis';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect population basis type', ...
    'Incorrect population basis type'};


Bad = Archives;

Bad{2}.Results.PopulationMethod = 2;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect population construction method', ...
    'Incorrect population construction method'};


Bad = Archives;

Bad{2}.Results.PopulationName = ...
    'ConsensusEdges_AllValues';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect population construction name', ...
    'Incorrect population construction name'};


Bad = Archives;

Bad{3}.Results.PropertyIndex = 5;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect population structural property', ...
    'Incorrect population structural property'};


Bad = Archives;

Bad{3}.Results.NumDistanceBins = 10;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect population distance bins', ...
    'Incorrect number of population distance bins'};


Bad = Archives;

Bad{3}.Results = rmfield( ...
    Bad{3}.Results,'PopulationName');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing population metadata', ...
    'Missing population metadata'};


Bad = Archives;

Bad{4}.Results.Realization = 2;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect core shuffled realization', ...
    'Incorrect shuffled realization index'};


Bad = Archives;

Bad{4}.Results.SeedBase = 123;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect shuffled seed base', ...
    'Incorrect shuffled seed base'};


Bad = Archives;

Bad{4}.Results.BasisType = 'IncorrectBasis';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect shuffled basis type', ...
    'Incorrect shuffled basis type'};



%% 18.3. Atlas and spectral incompatibility

Bad = Archives;

Bad{3}.Cfg.Atlas.Scale = 2;

Bad{3}.Results.Scale = 2;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect atlas scale', ...
    'Expected Lausanne 2018 Scale 3'};


Bad = Archives;

Bad{3}.Cfg.Atlas.IsCortexOnly = false;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect atlas coverage', ...
    'Expected cortex-only atlas coverage'};


Bad = Archives;

Bad{3}.Cfg.Atlas.RegionIndices([1,2]) = ...
    Bad{3}.Cfg.Atlas.RegionIndices([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect cortical region ordering', ...
    'Incorrect cortical region selection or ordering'};


Bad = Archives;

Bad{3}.Results.KValues(1) = 4;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect initial spectral cutoff', ...
    'Incorrect Layer 3 spectral cutoffs'};


Bad = Archives;


Bad{3}.Results.KValues(end) = [];


Bad{3}.Results.R2(end,:,:,:,:) = [];

Bad{3}.Results.R2_Cova(end,:,:,:,:) = [];

Bad{3}.Results.LambdaOpt(end,:,:,:,:) = [];


Bad{3}.Results.Completed(end,:) = [];


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing terminal spectral cutoff', ...
    'Expected 107 spectral cutoffs'};



%% 18.4. Participant and prediction incompatibility

Bad = Archives;

Bad{3}.Results.SubjectIndices([1,2]) = ...
    Bad{3}.Results.SubjectIndices([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Inconsistent participant ordering',''};


Bad = Archives;

Bad{3}.Results.FactorNames([1,2]) = ...
    Bad{3}.Results.FactorNames([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Inconsistent factor ordering',''};


Bad = Archives;

Bad{3}.PredOpts.IncludeIntercept = true;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Inconsistent intercept convention',''};


Bad = Archives;

Bad{3}.PredOpts.Covariate_REST1(1) = ...
    Bad{3}.PredOpts.Covariate_REST1(1)+0.01;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Inconsistent motion covariate',''};


Bad = Archives;

Fields = {'tt','leftout','train','test'};


for f = 1:numel(Fields)

    Name = Fields{f};


    Current = Bad{3}.PredOpts.Splits.(Name);


    Current([1,2]) = Current([2,1]);


    Bad{3}.PredOpts.Splits.(Name) = Current;
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Inconsistent outer partition ordering',''};


Bad = Archives;

Bad{3} = rmfield(Bad{3},'PredOpts');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing prediction options',''};



%% 18.5. Invalid prediction results

Bad = Archives;

Bad{3}.Results.Completed(end,end) = false;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incomplete population prediction archive',''};


Bad = Archives;

Bad{4}.Results.Completed = true(NK,1);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect shuffled completion dimensions',''};


Bad = Archives;

Bad{3}.Results.R2(1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Nonfinite population prediction', ...
    'Nonfinite Layer 3 R2'};


Bad = Archives;

Bad{4}.Results.R2(1) = Inf;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Infinite shuffled prediction',''};


Bad = Archives;

Bad{3}.Results.R2 = ...
    Bad{3}.Results.R2(:,1:end-1,:,:,:);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Incorrect prediction dimensions',''};


Bad = Archives;


for p = 1:4

    Bad{p}.Results.FactorNames{3} = 'OtherFactor';
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3(Bad), ...
    'Missing Processing Speed factor', ...
    'Processing Speed factor not uniquely identified'};



%% 18.6. Invalid optional extensions

BadExtensions = {ExtensionArchives{1}, ...
    ExtensionArchives{1}};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Duplicated population extension', ...
    'Duplicated extension configuration'};


BadExtensions = {ExtensionArchives{3}, ...
    ExtensionArchives{3}};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Duplicated shuffled extension', ...
    'Duplicated extension configuration'};


BadExtensions = Archives(2);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Core population archive used as extension', ...
    'Extension population method must be 2 or 4'};


BadExtensions = Archives(4);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Core shuffled archive used as extension',''};


BadExtensions = Archives(1);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Individualized reference used as extension', ...
    'Missing extension basis type'};


BadExtensions = ExtensionArchives(1);

BadExtensions{1}.Results.BasisType = ...
    'UnsupportedBasis';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Unsupported extension basis type', ...
    'Unsupported extension basis type'};


BadExtensions = ExtensionArchives(1);

BadExtensions{1}.Results.PopulationName = ...
    'AllEdges_AllValues';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Incorrect extension population name', ...
    'Incorrect population construction name'};


BadExtensions = ExtensionArchives(1);

BadExtensions{1}.PredOpts.IncludeIntercept = true;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Incompatible extension prediction options',''};


BadExtensions = ExtensionArchives(3);

BadExtensions{1}.Results.DonorIndex(1,1) = 1;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Invalid extension donor assignment', ...
    'Self-donor assignment'};


BadExtensions = ExtensionArchives(3);

BadExtensions{1}.Results.Realization = 2.5;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Noninteger extension realization',''};


BadExtensions = ExtensionArchives(3);

BadExtensions{1}.Results.SeedBase = 123;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Incorrect extension seed base', ...
    'Incorrect shuffled seed base'};


BadExtensions = {[]};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer3( ...
        Archives,Alpha,MinAbsDeltaAUC,BadExtensions), ...
    'Missing extension archive', ...
    'Extension archive pairing was not verified'};



%% 18.7. Execute invalid input tests

for c = 1:size(Cases,1)

    ExpectFailure( ...
        Cases{c,1},Cases{c,2},Cases{c,3});


    Counts.InvalidInputs = Counts.InvalidInputs+1;
end


NumExpectedRejected = size(Cases,1);


assert(Counts.InvalidInputs == NumExpectedRejected);


Passed(16) = true;


fprintf('Test 16 passed: invalid archive rejection.\n');

fprintf('  Invalid archives rejected: %d/%d\n', ...
    Counts.InvalidInputs,NumExpectedRejected);



%% 19. Test 17: Optional empirical verification

if isempty(ValidationOpts.EmpiricalDataDir)

    Skipped(17) = true;


    fprintf(['Test 17 skipped: empirical verification ' ...
        'not requested.\n']);

else

    DataDir = ValidationOpts.EmpiricalDataDir;


    FileNames = { ...
        'Paper3_Property_NormalizedFiberDensity.mat', ...
        'Paper3_Population_AllEdges_AllValues.mat', ...
        'Paper3_Population_ConsensusEdges_AllValues.mat', ...
        'Paper3_ShuffledIndividual_Realization01.mat'};


    EmpiricalArchives = cell(1,4);


    for p = 1:4

        FilePath = fullfile(DataDir,FileNames{p});


        assert(isfile(FilePath), ...
            'Missing empirical archive: %s',FilePath);


        EmpiricalArchives{p} = load( ...
            FilePath,'Results','PredOpts','Cfg');


        NumEmpiricalArchives = ...
            NumEmpiricalArchives+1;
    end


    ExtensionFiles = ...
        ValidationOpts.EmpiricalExtensionFiles;


    EmpiricalExtensions = cell( ...
        1,numel(ExtensionFiles));


    for e = 1:numel(ExtensionFiles)

        FilePath = fullfile(DataDir,ExtensionFiles{e});


        assert(isfile(FilePath), ...
            'Missing empirical extension: %s',FilePath);


        EmpiricalExtensions{e} = load( ...
            FilePath,'Results','PredOpts','Cfg');


        NumEmpiricalExtensions = ...
            NumEmpiricalExtensions+1;
    end


    EmpiricalStats = Paper3_StatisticsLayer3( ...
        EmpiricalArchives,Alpha,MinAbsDeltaAUC, ...
        EmpiricalExtensions);


    [Counts.Empirical,Errors.Empirical, ...
        EmpiricalDiagnostics] = ...
        CheckEmpiricalStatistics( ...
            EmpiricalArchives,EmpiricalStats, ...
            Tolerance,ProbabilityTolerance);


    Passed(17) = true;


    fprintf('Test 17 passed: empirical verification.\n');

    fprintf('  Empirical core archives: %d\n', ...
        NumEmpiricalArchives);

    fprintf('  Empirical extension archives loaded: %d\n', ...
        NumEmpiricalExtensions);

    fprintf('  Empirical core comparisons: %d\n', ...
        Counts.Empirical);

    fprintf('  Maximum empirical core error: %.12g\n', ...
        Errors.Empirical);

    fprintf('  Empirical participants: %d\n', ...
        numel(EmpiricalStats.SubjectIndices));

    fprintf('  Empirical outer partitions: %d\n', ...
        EmpiricalStats.Tests.NumSplits);

    fprintf('  Empirical donor assignments: %d\n', ...
        EmpiricalStats.DonorVerification.NumAssignments);


    PrintCorrectionDiagnostics(EmpiricalDiagnostics);


    fprintf('  Empirical main-text findings: %d\n', ...
        nnz([EmpiricalStats.CrossSessionFindings. ...
            RetainInMainText]));


    fprintf('\nEmpirical cross-session findings:\n');


    disp(struct2table( ...
        EmpiricalStats.CrossSessionFindings));
end



%% 20. Global validation summary

assert(all(Passed | Skipped), ...
    'One or more Layer 3 statistical tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d executed\n', ...
    nnz(Passed),NumTests-nnz(Skipped));


fprintf('Tests skipped: %d\n',nnz(Skipped));


fprintf('Metadata checks: %d\n',Counts.Metadata);

fprintf('Construction and spectral checks: %d\n', ...
    Counts.Support);

fprintf('AUC comparisons: %d\n',Counts.AUC);

fprintf('Integration convention checks: %d\n', ...
    Counts.Integration);

fprintf('Mean-curve comparisons: %d\n',Counts.Curves);

fprintf('Curve agreement checks: %d\n',Counts.Agreement);

fprintf('Configuration-ranking checks: %d\n', ...
    Counts.Ranking);

fprintf('Contrast checks: %d\n',Counts.Contrasts);

fprintf('Inferential checks: %d\n',Counts.Inference);

fprintf('Correction comparison checks: %d\n', ...
    Counts.Correction);

fprintf('Reporting checks: %d\n',Counts.Reporting);

fprintf('Descriptive contrast checks: %d\n', ...
    Counts.ContrastEffects);

fprintf('Summary checks: %d\n',Counts.Summary);

fprintf('Pairing and ordering checks: %d\n',Counts.Pairing);

fprintf('Donor verification checks: %d\n',Counts.Donors);

fprintf('Extension checks: %d\n',Counts.Extensions);

fprintf('Precision checks: %d\n',Counts.Precision);


fprintf('Invalid donor cases rejected: %d/%d\n', ...
    NumRejectedDonorCases,size(DonorCases,1));


fprintf('Invalid archives rejected: %d/%d\n', ...
    Counts.InvalidInputs,NumExpectedRejected);


fprintf('Total invalid cases rejected: %d/%d\n', ...
    Counts.InvalidInputs+NumRejectedDonorCases, ...
    NumExpectedRejected+size(DonorCases,1));


fprintf('Empirical core archives: %d\n', ...
    NumEmpiricalArchives);

fprintf('Empirical extension archives: %d\n', ...
    NumEmpiricalExtensions);

fprintf('Empirical core comparisons: %d\n', ...
    Counts.Empirical);


fprintf('\nMaximum numerical errors\n');

fprintf('  Normalized AUC: %.12g\n',Errors.AUC);

fprintf('  Integration conventions: %.12g\n', ...
    Errors.Integration);

fprintf('  Mean curves: %.12g\n',Errors.Curves);

fprintf('  Curve agreement: %.12g\n',Errors.Agreement);

fprintf('  Configuration ranking: %.12g\n',Errors.Ranking);

fprintf('  Contrast estimates: %.12g\n',Errors.Contrasts);

fprintf('  Inferential statistics: %.12g\n', ...
    Errors.Inference);

fprintf('  Holm correction: %.12g\n',Errors.Holm);

fprintf('  Correction comparison: %.12g\n', ...
    Errors.Correction);

fprintf('  Descriptive contrast effects: %.12g\n', ...
    Errors.ContrastEffects);

fprintf('  Behavioral summaries: %.12g\n',Errors.Summary);

fprintf('  Factor permutation: %.12g\n',Errors.Permutation);

fprintf('  Optional extensions: %.12g\n',Errors.Extensions);

fprintf('  Prediction precision: %.12g\n',Errors.Precision);


if Passed(17)

    fprintf('  Empirical core expressions: %.12g\n', ...
        Errors.Empirical);
end


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll executed Layer 3 statistical tests passed.\n');



%% Local functions

function Donors = MakeDonors(Splits,S,M,Shift)
% Construct valid within-partition cyclic
% derangements independently of the production
% donor-generation procedure.



    Donors = zeros(S,M);


    for m = 1:M

        Train = Splits.tt{m}(:);


        Test = Splits.leftout{m}(:);


        assert(Shift < numel(Train));


        assert(Shift < numel(Test));


        Donors(Train,m) = circshift(Train,Shift);


        Donors(Test,m) = circshift(Test,Shift);
    end

end



function [AUC,AUC_K,Curves] = ...
    HistoricalPredictionStatistics(Archives,K,R)
% Independently reproduce historical numerical
% expressions for normalized AUC and mean curves.
%
% Explicitly convert stored prediction values
% to double precision before computation.



    NumConfigurations = numel(Archives);


    NK = numel(K);


    M = size(Archives{1}.Results.R2,2);


    X = K(:)/R;


    AUC = nan(M,4,2,2,NumConfigurations);


    AUC_K = nan(M,4,2,2,NumConfigurations);


    Curves = nan(NK,4,2,2,NumConfigurations);


    for p = 1:NumConfigurations

        Y = double(Archives{p}.Results.R2);


        for b = 1:4

            for s = 1:2

                for d = 1:2

                    Current = Y(:,:,b,s,d);


                    Integrated = trapz(X,Current,1)/ ...
                        (X(end)-X(1));


                    IntegratedK = trapz(K,Current,1)/ ...
                        (K(end)-K(1));


                    AUC(:,b,s,d,p) = Integrated(:);


                    AUC_K(:,b,s,d,p) = IntegratedK(:);


                    Curves(:,b,s,d,p) = mean(Current,2);
                end
            end
        end
    end

end



function [NumChecks,MaxError] = ...
    CheckCurveAgreement(Stats,Curves,Tolerance)
% Independently validate cross-session agreement
% for all factors, directions and configurations.



    NumChecks = 0;

    MaxError = 0;


    NumConfigurations = size(Curves,5);


    for p = 1:NumConfigurations

        for b = 1:4

            for d = 1:2

                A = Curves(:,b,1,d,p);


                B = Curves(:,b,2,d,p);


                Expected = [ ...
                    corr(A,B,'Type','Spearman'), ...
                    corr(A,B,'Type','Pearson'), ...
                    mean(abs(B-A)), ...
                    mean(B-A)];


                Observed = [ ...
                    Stats.CurveSpearman(b,d,p), ...
                    Stats.CurvePearson(b,d,p), ...
                    Stats.CurveMAD(b,d,p), ...
                    Stats.CurveBias(b,d,p)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxError = max(MaxError,Error);


                NumChecks = NumChecks+4;
            end
        end
    end

end



function D = BuildReferenceDifferences( ...
    Stats,AUC,CognitionIndex)
% Construct independent paired AUC differences
% using the statistical contrast metadata.



    T = Stats.ContrastMetadata;


    M = size(AUC,1);


    D = nan(M,height(T));


    for h = 1:height(T)

        A = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.ConfigurationA(h));


        B = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.ConfigurationB(h));


        D(:,h) = B-A;
    end

end



function [Inference,Diagnostics] = CheckInference( ...
    Stats,D,NumTrain,NumTest, ...
    Tolerance,ProbabilityTolerance)
% Independently validate corrected resampled
% t-tests and Holm adjustment.
%
% Compare the realized correction against the
% historical nominal correction.
%
% Two-sided Student t probabilities are
% computed using the incomplete beta function.



    M = size(D,1);


    H = size(D,2);


    DF = M-1;


    Alpha = Stats.Alpha;


    RealizedCorrection = ...
        1/M+mean(NumTest(:)./NumTrain(:));


    NominalCorrection = 1/M+0.25;


    CriticalT = tinv(1-Alpha/2,DF);


    P = nan(H,1);

    PNominal = nan(H,1);


    Delta = nan(H,1);


    MaxError = 0;

    MaxCorrectionError = 0;


    NumChecks = 0;

    NumCorrectionChecks = 0;


    assert(abs(Stats.CorrectionFactor ...
        -RealizedCorrection) <= Tolerance);


    assert(isequal( ...
        Stats.TestTrainRatio, ...
        NumTest(:)./NumTrain(:)));


    NumChecks = NumChecks+2;


    for h = 1:H

        Current = D(:,h);


        Mu = sum(Current)/M;


        SD = sqrt(sum((Current-Mu).^2)/(M-1));


        if all(Current == Current(1))

            Mu = Current(1);

            SD = 0;
        end


        Delta(h) = Mu;


        SE = SD*sqrt(RealizedCorrection);


        SENominal = SD*sqrt(NominalCorrection);


        if SD == 0

            if Mu == 0

                TStatistic = 0;


                P(h) = 1;

                PNominal(h) = 1;

            else

                TStatistic = sign(Mu)*Inf;


                P(h) = 0;

                PNominal(h) = 0;
            end


            CI = [Mu,Mu];


            CINominal = CI;

        else

            TStatistic = Mu/SE;


            TNominal = Mu/SENominal;


            P(h) = betainc( ...
                DF/(DF+TStatistic^2),DF/2,0.5);


            PNominal(h) = betainc( ...
                DF/(DF+TNominal^2),DF/2,0.5);


            CI = Mu+[-1,1]*CriticalT*SE;


            CINominal = ...
                Mu+[-1,1]*CriticalT*SENominal;
        end


        C = Stats.Tests.Results(h).Statistics;


        Expected = [ ...
            Mu,SD,SD^2,RealizedCorrection, ...
            SE,TStatistic,DF,CI];


        Observed = [ ...
            C.MeanDifference, ...
            C.StdDifference, ...
            C.VarianceDifference, ...
            C.Correction, ...
            C.SE,C.T,C.DF,C.CI(:)'];


        Scale = max(1,abs(Expected));


        Scale(~isfinite(Scale)) = 1;


        Error = CompareNumeric( ...
            Observed./Scale,Expected./Scale, ...
            Tolerance);


        MaxError = max(MaxError,Error);


        Error = CompareNumeric( ...
            C.P,P(h),ProbabilityTolerance);


        MaxError = max(MaxError,Error);


        NumChecks = NumChecks+10;



        %% Compare nominal and realized corrections

        if SD > 0

            ExpectedRatio = sqrt( ...
                RealizedCorrection/NominalCorrection);


            ErrorSE = CompareNumeric( ...
                C.SE/SENominal, ...
                ExpectedRatio,Tolerance);


            WidthRealized = C.CI(2)-C.CI(1);


            WidthNominal = CINominal(2)-CINominal(1);


            % For very small empirical variances,
            % subtraction of CI endpoints can
            % amplify cancellation error.
            %
            % Compare widths in absolute units.

            ErrorCI = CompareNumeric( ...
                WidthRealized, ...
                WidthNominal*ExpectedRatio, ...
                Tolerance);


            ErrorEffect = CompareNumeric( ...
                mean(CINominal),C.MeanDifference, ...
                Tolerance);


            if RealizedCorrection < NominalCorrection

                assert(C.SE < SENominal);


                assert(C.P <= ...
                    PNominal(h)+ProbabilityTolerance);

            elseif RealizedCorrection > NominalCorrection

                assert(C.SE > SENominal);


                assert(C.P >= ...
                    PNominal(h)-ProbabilityTolerance);

            else

                CompareNumeric( ...
                    C.SE,SENominal,Tolerance);


                CompareNumeric( ...
                    C.P,PNominal(h), ...
                    ProbabilityTolerance);
            end


            MaxCorrectionError = max( ...
                [MaxCorrectionError, ...
                 ErrorSE,ErrorCI,ErrorEffect]);


            NumCorrectionChecks = ...
                NumCorrectionChecks+5;
        end
    end



    %% Independent Holm adjustment

    PHolm = IndependentHolm(P);


    PHolmNominal = IndependentHolm(PNominal);


    Error = CompareNumeric( ...
        Stats.Tests.P(:),P,ProbabilityTolerance);


    MaxError = max(MaxError,Error);


    MaxHolmError = CompareNumeric( ...
        Stats.Tests.PHolm(:),PHolm, ...
        ProbabilityTolerance);


    assert(isequal( ...
        Stats.Tests.Significant(:),PHolm < Alpha));


    NumChecks = NumChecks+3*H;



    %% Assemble diagnostics

    Inference = struct();


    Inference.NumChecks = NumChecks;


    Inference.MaxError = MaxError;


    Inference.MaxHolmError = MaxHolmError;


    Inference.P = P;


    Inference.PHolm = PHolm;


    Inference.Delta = Delta;


    Diagnostics = struct();


    Diagnostics.NumChecks = NumCorrectionChecks;


    Diagnostics.MaxError = MaxCorrectionError;


    Diagnostics.NominalCorrection = ...
        NominalCorrection;


    Diagnostics.RealizedCorrection = ...
        RealizedCorrection;


    Diagnostics.RelativeSEChange = 100*( ...
        sqrt(RealizedCorrection/NominalCorrection)-1);


    Diagnostics.MaxRawPChange = max(abs( ...
        P-PNominal));


    Diagnostics.MaxHolmPChange = max(abs( ...
        PHolm-PHolmNominal));


    Diagnostics.NumChangedDecisions = nnz( ...
        (PHolm < Alpha) ~= ...
        (PHolmNominal < Alpha));

end



function PrintCorrectionDiagnostics(D)
% Display nominal-versus-realized correction
% diagnostics.



    fprintf('  Realized correction: %.12g\n', ...
        D.RealizedCorrection);


    fprintf('  Nominal correction: %.12g\n', ...
        D.NominalCorrection);


    fprintf('  Relative SE change: %.8f%%\n', ...
        D.RelativeSEChange);


    fprintf('  Maximum raw p change: %.12g\n', ...
        D.MaxRawPChange);


    fprintf('  Maximum Holm p change: %.12g\n', ...
        D.MaxHolmPChange);


    fprintf('  Changed significance decisions: %d\n', ...
        D.NumChangedDecisions);

end



function [NumChecks,MaxError] = ...
    CheckBehavioralSummary( ...
        Summary,Curves,MeanAUC,K,Labels, ...
        CognitionIndex,ProcessingSpeedIndex,Tolerance)
% Independently verify historical behavioral
% summary tables and their row ordering.



    NumConfigurations = numel(Labels);


    NK = numel(K);


    Cog = Summary.BehaviorCognition;


    PS = Summary.BehaviorProcessingSpeed;


    Repro = Summary.CrossSession;


    assert(isequal( ...
        size(Cog),[4*NumConfigurations,6]));


    assert(isequal( ...
        size(PS),[4*NumConfigurations,7]));


    assert(isequal( ...
        size(Repro),[2*NumConfigurations,5]));


    assert(isequal(Cog.Properties.VariableNames,{ ...
        'Construction','Session','Direction', ...
        'AUC','MaxR2','KAtMax'}));


    assert(isequal(PS.Properties.VariableNames,{ ...
        'Construction','Session','Direction', ...
        'MaxR2','KAtMax','NumPositive','FracPositive'}));


    assert(isequal(Repro.Properties.VariableNames,{ ...
        'Construction','Direction', ...
        'Spearman','MAD','Bias'}));


    NumChecks = 6;


    MaxError = 0;


    BehaviorRow = 0;


    AgreementRow = 0;


    for p = 1:NumConfigurations

        for s = 1:2

            for d = 1:2

                BehaviorRow = BehaviorRow+1;


                Row = BehaviorRow;



                %% Cognition

                assert(strcmp( ...
                    Cog.Construction(Row),Labels{p}));


                assert(Cog.Session(Row) == s);


                assert(Cog.Direction(Row) == d);


                Curve = Curves(:,CognitionIndex,s,d,p);


                [Peak,Index] = max(Curve);


                Expected = [ ...
                    MeanAUC(CognitionIndex,s,d,p), ...
                    Peak];


                Observed = [ ...
                    Cog.AUC(Row),Cog.MaxR2(Row)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxError = max(MaxError,Error);


                assert(Cog.KAtMax(Row) == K(Index));


                NumChecks = NumChecks+6;



                %% Processing Speed

                assert(strcmp( ...
                    PS.Construction(Row),Labels{p}));


                assert(PS.Session(Row) == s);


                assert(PS.Direction(Row) == d);


                Curve = Curves( ...
                    :,ProcessingSpeedIndex,s,d,p);


                [Peak,Index] = max(Curve);


                Positive = nnz(Curve > 0);


                Error = CompareNumeric( ...
                    PS.MaxR2(Row),Peak,Tolerance);


                MaxError = max(MaxError,Error);


                assert(PS.KAtMax(Row) == K(Index));


                assert(PS.NumPositive(Row) == Positive);


                Error = CompareNumeric( ...
                    PS.FracPositive(Row), ...
                    Positive/NK,Tolerance);


                MaxError = max(MaxError,Error);


                NumChecks = NumChecks+7;
            end
        end



        %% Cross-session agreement

        for d = 1:2

            AgreementRow = AgreementRow+1;


            Row = AgreementRow;


            assert(strcmp( ...
                Repro.Construction(Row),Labels{p}));


            assert(Repro.Direction(Row) == d);


            A = Curves(:,CognitionIndex,1,d,p);


            B = Curves(:,CognitionIndex,2,d,p);


            Expected = [ ...
                corr(A,B,'Type','Spearman'), ...
                mean(abs(B-A)), ...
                mean(B-A)];


            Observed = [ ...
                Repro.Spearman(Row), ...
                Repro.MAD(Row), ...
                Repro.Bias(Row)];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxError = max(MaxError,Error);


            NumChecks = NumChecks+5;
        end
    end

end



function [NumChecks,MaxError] = ...
    CompareSummaries(A,B,Tolerance)
% Compare summary tables while distinguishing
% continuous quantities from discrete metadata.



    NumChecks = 0;

    MaxError = 0;


    Names = { ...
        'BehaviorCognition', ...
        'BehaviorProcessingSpeed', ...
        'CrossSession'};


    Continuous = { ...
        {'AUC','MaxR2'}, ...
        {'MaxR2','FracPositive'}, ...
        {'Spearman','MAD','Bias'}};


    for n = 1:numel(Names)

        T1 = A.(Names{n});


        T2 = B.(Names{n});


        assert(isequal( ...
            T1.Properties.VariableNames, ...
            T2.Properties.VariableNames));


        assert(isequal(size(T1),size(T2)));


        Variables = T1.Properties.VariableNames;


        NumChecks = NumChecks+2;


        for v = 1:numel(Variables)

            Name = Variables{v};


            if ismember(Name,Continuous{n})

                Error = CompareNumeric( ...
                    T1.(Name),T2.(Name),Tolerance);


                MaxError = max(MaxError,Error);

            else

                assert(isequaln( ...
                    T1.(Name),T2.(Name)));
            end


            NumChecks = NumChecks+height(T1);
        end
    end

end



function [NumChecks,MaxError] = ...
    CompareFindings(A,B,Tolerance,ProbabilityTolerance)
% Compare matched findings numerically while
% requiring exact equality of reporting decisions
% and categorical metadata.



    assert(isequal(size(A),size(B)));


    assert(isequal(fieldnames(A),fieldnames(B)));


    Fields = fieldnames(A);


    NumChecks = 2;

    MaxError = 0;


    Continuous = { ...
        'DeltaAUC_REST1','DeltaAUC_REST2'};


    Probabilities = { ...
        'P_REST1','P_REST2', ...
        'PHolm_REST1','PHolm_REST2'};


    for h = 1:numel(A)

        for f = 1:numel(Fields)

            Name = Fields{f};


            if ismember(Name,Continuous)

                Error = CompareNumeric( ...
                    A(h).(Name),B(h).(Name), ...
                    Tolerance);


                MaxError = max(MaxError,Error);

            elseif ismember(Name,Probabilities)

                Error = CompareNumeric( ...
                    A(h).(Name),B(h).(Name), ...
                    ProbabilityTolerance);


                MaxError = max(MaxError,Error);

            else

                assert(isequaln( ...
                    A(h).(Name),B(h).(Name)));
            end


            NumChecks = NumChecks+1;
        end
    end

end



function [NumChecks,Expected] = ...
    CheckDonors(Donors,Splits,S,M,Verification)
% Independently verify donor assignment validity
% using recipient and donor partition labels.
%
% This implementation deliberately differs from
% the production sorted-permutation checks.



    assert(isequal(size(Donors),[S,M]));


    NumChecks = 1;


    NumTrainingAssignments = 0;

    NumTestingAssignments = 0;


    for m = 1:M

        Train = Splits.tt{m}(:);


        Test = Splits.leftout{m}(:);


        if islogical(Train)

            Train = find(Train);
        end


        if islogical(Test)

            Test = find(Test);
        end


        Donor = double(Donors(:,m));


        assert(all(Donor >= 1 & Donor <= S));


        assert(all(Donor == round(Donor)));


        assert(all(Donor ~= (1:S)'));


        Membership = zeros(S,1);


        Membership(Train) = 1;


        Membership(Test) = 2;


        assert(all(Membership > 0));


        assert(all( ...
            Membership == Membership(Donor)));


        Frequency = accumarray(Donor,1,[S,1]);


        assert(all(Frequency == 1));


        NumTrainingAssignments = ...
            NumTrainingAssignments+numel(Train);


        NumTestingAssignments = ...
            NumTestingAssignments+numel(Test);


        NumChecks = NumChecks+5*S+1;
    end


    Expected = struct();


    Expected.Verified = true;


    Expected.NumSubjects = S;


    Expected.NumSplits = M;


    Expected.NumAssignments = S*M;


    Expected.NumTrainingAssignments = ...
        NumTrainingAssignments;


    Expected.NumTestingAssignments = ...
        NumTestingAssignments;


    Expected.NumSelfAssignments = 0;


    Expected.NumCrossPartitionAssignments = 0;


    Expected.NumVerifiedPermutations = 2*M;


    Names = fieldnames(Expected);


    for f = 1:numel(Names)

        Name = Names{f};


        assert(isequal( ...
            Verification.(Name),Expected.(Name)));


        NumChecks = NumChecks+1;
    end

end



function Error = CompareNumeric(A,B,Tolerance)
% Compare numerical arrays while preserving
% undefined correlation and infinite statistic
% locations.



    assert(isequal(size(A),size(B)), ...
        'Numerical comparison dimension mismatch.');


    assert(isequal(isnan(A),isnan(B)), ...
        'Inconsistent NaN locations.');


    assert(isequal(isinf(A),isinf(B)), ...
        'Inconsistent Inf locations.');


    Use = isfinite(A) & isfinite(B);


    if any(~Use(:))

        assert(isequaln(A(~Use),B(~Use)));
    end


    if any(Use(:))

        Difference = abs( ...
            double(A(Use))-double(B(Use)));


        Error = max(Difference(:));


        assert(Error <= Tolerance, ...
            ['Numerical error %.16g exceeds ' ...
             'tolerance %.16g.'], ...
            Error,Tolerance);

    else

        Error = 0;
    end

end



function Adjusted = IndependentHolm(P)
% Independently compute Holm adjustment using
% explicit maxima over preceding hypotheses.



    P = P(:);


    N = numel(P);


    [SortedP,Order] = sort(P,'ascend');


    Adjusted = zeros(N,1);


    for h = 1:N

        Candidates = zeros(h,1);


        for j = 1:h

            Candidates(j) = (N-j+1)*SortedP(j);
        end


        Adjusted(Order(h)) = ...
            min(1,max(Candidates));
    end

end



function ExpectFailure(Action,Description,ExpectedMessage)
% Verify invalid input rejection and, where
% specified, the expected diagnostic message.



    Rejected = false;


    try

        Action();

    catch ME

        Rejected = true;


        if ~isempty(ExpectedMessage)

            assert(contains( ...
                ME.message,ExpectedMessage, ...
                'IgnoreCase',true), ...
                ['Unexpected rejection reason for %s.\n' ...
                 'Expected: %s\nActual: %s'], ...
                Description,ExpectedMessage,ME.message);
        end


        fprintf('  Rejected: %s\n',Description);


        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was accepted: %s.',Description);

end



function [NumChecks,MaxError,Diagnostics] = ...
    CheckEmpiricalStatistics( ...
        Archives,Stats,Tolerance,ProbabilityTolerance)
% Independently verify empirical core statistics
% using historical numerical expressions.
%
% Quantify the effect of replacing the nominal
% resampling correction with the realized one.
%
% Optional empirical extensions are validated
% by the production routine, but their numerical
% expressions are not independently checked here.



    NumChecks = 0;

    MaxError = 0;


    K = [5:2:215,216]';


    R = 216;


    [AUC,AUC_K,Curves] = ...
        HistoricalPredictionStatistics(Archives,K,R);


    MeanAUC = reshape(mean(AUC,1),4,2,2,4);


    MeanAUC_K = reshape(mean(AUC_K,1),4,2,2,4);


    Error = CompareNumeric( ...
        Stats.AUC,AUC,Tolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        AUC,AUC_K,Tolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        Stats.MeanAUC,MeanAUC,Tolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        Stats.MeanCurves,Curves,Tolerance);


    MaxError = max(MaxError,Error);


    NumChecks = NumChecks ...
        +2*numel(AUC) ...
        +numel(MeanAUC) ...
        +numel(Curves);



    %% Cross-session agreement

    [AgreementChecks,AgreementError] = ...
        CheckCurveAgreement(Stats,Curves,Tolerance);


    NumChecks = NumChecks+AgreementChecks;


    MaxError = max(MaxError,AgreementError);


    for b = 1:4

        for d = 1:2

            A = reshape(MeanAUC(b,1,d,:),[],1);


            B = reshape(MeanAUC(b,2,d,:),[],1);


            Expected = corr(A,B,'Type','Spearman');


            Error = CompareNumeric( ...
                Stats.RankingRho(b,d),Expected,Tolerance);


            MaxError = max(MaxError,Error);


            NumChecks = NumChecks+1;
        end
    end



    %% Descriptive contrast effects

    M = size(AUC,1);


    Differences = nan(M,4,2,2,2);


    for c = 1:2

        Differences(:,:,:,:,c) = ...
            AUC(:,:,:,:,c+1)-AUC(:,:,:,:,1);
    end


    Error = CompareNumeric( ...
        Stats.ContrastDifferences, ...
        Differences,Tolerance);


    MaxError = max(MaxError,Error);


    EffectREST1 = reshape( ...
        mean(Differences(:,:,1,:,:),1),4,2,2);


    EffectREST2 = reshape( ...
        mean(Differences(:,:,2,:,:),1),4,2,2);


    Error = CompareNumeric( ...
        Stats.ContrastEffectREST1, ...
        EffectREST1,Tolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        Stats.ContrastEffectREST2, ...
        EffectREST2,Tolerance);


    MaxError = max(MaxError,Error);


    SameSign = ...
        (EffectREST1 > 0 & EffectREST2 > 0) | ...
        (EffectREST1 < 0 & EffectREST2 < 0);


    assert(isequal(Stats.ContrastSameSign,SameSign));


    NumChecks = NumChecks ...
        +numel(Differences) ...
        +numel(EffectREST1) ...
        +numel(EffectREST2) ...
        +numel(SameSign);



    %% Independent inference

    CognitionIndex = find(strcmpi( ...
        Stats.FactorNames,'Cognition'));


    NormalizedNames = regexprep( ...
        string(Stats.FactorNames),'[^a-zA-Z]','');


    ProcessingSpeedIndex = find(strcmpi( ...
        NormalizedNames,'ProcessingSpeed'));


    Splits = Archives{1}.PredOpts.Splits;


    NumTrain = cellfun(@numel,Splits.tt(:));


    NumTest = cellfun(@numel,Splits.leftout(:));


    D = BuildReferenceDifferences( ...
        Stats,AUC,CognitionIndex);


    [Inference,Diagnostics] = CheckInference( ...
        Stats,D,NumTrain,NumTest, ...
        Tolerance,ProbabilityTolerance);


    NumChecks = NumChecks ...
        +Inference.NumChecks ...
        +Diagnostics.NumChecks;


    MaxError = max( ...
        [MaxError, ...
         Inference.MaxError, ...
         Inference.MaxHolmError, ...
         Diagnostics.MaxError]);



    %% Historical behavioral summaries

    [SummaryChecks,SummaryError] = ...
        CheckBehavioralSummary( ...
            Stats.Summary,Curves,MeanAUC_K,K, ...
            Stats.ConfigurationFields, ...
            CognitionIndex,ProcessingSpeedIndex, ...
            Tolerance);


    NumChecks = NumChecks+SummaryChecks;


    MaxError = max(MaxError,SummaryError);



    %% Independent donor verification

    S = numel(Stats.SubjectIndices);


    [DonorChecks,~] = CheckDonors( ...
        Archives{4}.Results.DonorIndex, ...
        Splits,S,M,Stats.DonorVerification);


    NumChecks = NumChecks+DonorChecks;

end