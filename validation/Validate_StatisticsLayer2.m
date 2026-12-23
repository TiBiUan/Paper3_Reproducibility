% Validate_StatisticsLayer2
%
% Validate the integrated statistical analysis
% of Layer 2 of Paper 3.
%
% DESCRIPTION
%
%   Constructs five synthetic prediction archives
%   corresponding to the five structural
%   edge-weighting properties considered in
%   Layer 2.
%
%   Independently validates normalized AUC,
%   mean prediction curves, cross-session curve
%   agreement, property-ranking agreement,
%   primary statistical contrasts, corrected
%   resampled t-tests, Holm correction, reporting
%   criteria, and descriptive behavioral summaries.
%
%   Particular attention is given to:
%
%       - Equivalence of normalized integration
%         over K and K/R.
%
%       - Preservation of the shorter terminal
%         spectral interval.
%
%       - Replacement of the historical nominal
%         resampling correction by the realized
%         correction.
%
%       - Exact zero effects for the reference
%         structural property.
%
%       - Explicit verification of structural
%         property identity and archive pairing.
%
% OPTIONAL EXECUTION OPTIONS
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing the five migrated
%       Layer 2 prediction archives.
%
%       Default: empty, in which case empirical
%       verification is not requested.
%
% REQUIREMENTS
%
%   Paper3_StatisticsLayer2
%   Shared Paper 3 statistical utilities
%   Statistics and Machine Learning Toolbox
%
% NOTES
%
%   - Synthetic validation does not require
%     empirical imaging data.
%
%   - Synthetic effects are deliberately
%     constructed to exercise the reporting
%     criteria.
%
%   - Synthetic results have no scientific
%     interpretation.
%
%   - Structural and functional similarity
%     summaries are validated separately.
%
%   - No empirical prediction archives are
%     modified by this script.
%
% SEE ALSO
%
%   Validate_StatisticsLayer1,
%   Validate_StatisticalInputs,
%   Validate_ComputeContrastStatistics,
%   Validate_ComputeCrossSessionFindings,
%   Validate_ComputeCurveConsistency.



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


Stream = RandStream('mt19937ar','Seed',271828);


Alpha = 0.05;

MinAbsDeltaAUC = 0.01;

Tolerance = 1e-12;

ProbabilityTolerance = 1e-10;


NumTests = 14;


Passed = false(NumTests,1);

Skipped = false(NumTests,1);


S = 60;

M = 100;

J = 3;

R = 216;


K = [5:2:215,216]';

NK = numel(K);


X = K/R;


PropertyIndices = [1,3,5,6,7];


ConfigurationNames = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};


PropertyFields = { ...
    'FC','NFD','ML','MFA','MADC'};


BaselineIndex = 2;

ContrastIndices = [1,3,4,5];


RegionIndices = [1:108,136:243]';


FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};


CognitionIndex = 2;

ProcessingSpeedIndex = 3;


SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};


NumMetadataChecks = 0;

NumSpectralChecks = 0;

NumAUCChecks = 0;

NumIntegrationChecks = 0;

NumCurveChecks = 0;

NumAgreementChecks = 0;

NumRankingChecks = 0;

NumContrastChecks = 0;

NumInferentialChecks = 0;

NumCorrectionChecks = 0;

NumReportingChecks = 0;

NumPropertyEffectChecks = 0;

NumSummaryChecks = 0;

NumPairingChecks = 0;

NumRejected = 0;

NumExpectedRejected = 0;

NumEmpiricalArchives = 0;

NumEmpiricalChecks = 0;


MaxAUCError = 0;

MaxIntegrationError = 0;

MaxCurveError = 0;

MaxAgreementError = 0;

MaxRankingError = 0;

MaxContrastError = 0;

MaxInferentialError = 0;

MaxHolmError = 0;

MaxCorrectionError = 0;

MaxPropertyEffectError = 0;

MaxSummaryError = 0;

MaxEmpiricalError = 0;


fprintf('\nLayer 2 statistical validation\n');

fprintf('==============================\n\n');


fprintf('Synthetic participants: %d\n',S);

fprintf('Outer partitions: %d\n',M);

fprintf('Inner folds: %d\n',J);

fprintf('Cortical regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Structural properties: 5\n');

fprintf('Primary hypotheses: 16\n\n');



%% 2. Construct synthetic prediction archives



%% 2.1. Prediction partitions

% Singleton families are sufficient for testing
% statistical integration. Family-aware splitting
% has been validated separately.

FamilyKernel = eye(S);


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


PredOpts.FamilyKernel = FamilyKernel;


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


% Processing Speed includes positive and
% negative portions of the mean curve.

PSProfile = reshape( ...
    0.04*cos(pi*X)-0.01,NK,1,1,1,1);


Base(:,:,ProcessingSpeedIndex,:,:) = ...
    PSProfile+0.01*randn(Stream,NK,M,1,2,2);



%% 2.5. Prescribed Cognition effects

% Dimensions:
%   Property x Session x Direction
%
% Low-pass:
%   FC:   reproducible positive effect
%   NFD:  reference
%   ML:   significant but too small
%   MFA:  opposite effect directions
%   MADC: reproducible negative effect
%
% High-pass:
%   FC:   reproducible negative effect
%   NFD:  reference
%   ML:   effect in REST1 only
%   MFA:  reproducible positive effect
%   MADC: significant but too small

Effects = zeros(5,2,2);


Effects(:,:,1) = [ ...
     0.040, 0.035; ...
     0.000, 0.000; ...
     0.004, 0.005; ...
     0.030,-0.030; ...
    -0.035,-0.030];


Effects(:,:,2) = [ ...
    -0.030,-0.035; ...
     0.000, 0.000; ...
     0.030, 0.000; ...
     0.025, 0.030; ...
     0.003, 0.004];


% Centered split-specific variation introduces
% nonzero paired variance without changing
% the prescribed mean effects.

SplitVariation = randn(Stream,1,M);


SplitVariation = SplitVariation ...
    -mean(SplitVariation);


SplitVariation = SplitVariation/ ...
    std(SplitVariation,0,2);


SplitVariation = 0.001*SplitVariation;



%% 2.6. Generate the five archives

Archives = cell(1,5);


for p = 1:5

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


    % Deliberately different adjusted R2 values
    % detect accidental use of R2_Cova.

    Results.R2_Cova = Y-0.15;


    Results.LambdaOpt = ...
        ones(size(Y))*PredOpts.Lambda(10);


    Results.KValues = K(:)';


    Results.Scale = 3;

    Results.NumRegions = R;


    Results.PropertyIndex = PropertyIndices(p);

    Results.PropertyName = ConfigurationNames{p};


    Results.FactorNames = FactorNames;


    Results.SubjectIndices = (1:S)';


    Results.Completed = true(NK,1);


    Archives{p} = struct( ...
        'Results',Results, ...
        'PredOpts',PredOpts, ...
        'Cfg',Cfg);
end



%% 2.7. Execute production statistical routine

AnalysisTimer = tic;


Stats = Paper3_StatisticsLayer2( ...
    Archives,Alpha,MinAbsDeltaAUC);


fprintf('Synthetic statistical analysis: %.4f seconds\n\n', ...
    toc(AnalysisTimer));



%% 3. Test 1: Output structure and metadata

RequiredFields = { ...
    'Metadata', ...
    'ConfigurationNames', ...
    'PropertyIndices', ...
    'PropertyFields', ...
    'PropertyNames', ...
    'BaselineIndex', ...
    'BaselineProperty', ...
    'ContrastIndices', ...
    'NumRegions', ...
    'FactorNames', ...
    'SessionNames', ...
    'DirectionNames', ...
    'SubjectIndices', ...
    'KValues', ...
    'SpectralFractions', ...
    'ArchiveInfo', ...
    'AUC', ...
    'MeanAUC', ...
    'MeanCurves', ...
    'MeanPropertyEffects', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveSignedDifference', ...
    'PropertyRankingRho', ...
    'ComparisonNames', ...
    'ContrastMetadata', ...
    'Tests', ...
    'CrossSessionFindings', ...
    'Summary', ...
    'Resampling', ...
    'TestTrainRatio', ...
    'CorrectionFactor', ...
    'Alpha', ...
    'MinAbsDeltaAUC', ...
    'Notes'};


assert(isscalar(Stats));


assert(all(isfield(Stats,RequiredFields)));


NumMetadataChecks = numel(RequiredFields);


Checks = [ ...
    Stats.Metadata.Layer == 2; ...
    strcmp(Stats.Metadata.PredictionMetric,'R2'); ...
    strcmp(Stats.Metadata.PrimaryFactor,'Cognition'); ...
    Stats.Metadata.NumScientificContrasts == 4; ...
    Stats.Metadata.NumHypotheses == 16; ...
    Stats.Metadata.NumCrossSessionComparisons == 8; ...
    Stats.Metadata.PairingVerified; ...
    Stats.Metadata.AtlasScale == 3; ...
    Stats.Metadata.IsCortexOnly; ...
    Stats.Metadata.ReferencePropertyIndex == 3; ...
    strcmp(Stats.Metadata.ReferencePropertyName, ...
        'NormalizedFiberDensity'); ...
    Stats.NumRegions == R; ...
    isequal(Stats.PropertyIndices,PropertyIndices); ...
    isequal(Stats.PropertyFields,PropertyFields); ...
    isequal(Stats.ConfigurationNames,ConfigurationNames); ...
    Stats.BaselineIndex == BaselineIndex; ...
    strcmp(Stats.BaselineProperty,'NFD'); ...
    isequal(Stats.ContrastIndices,ContrastIndices); ...
    isequal(Stats.SubjectIndices,(1:S)'); ...
    isequal(Stats.FactorNames,FactorNames); ...
    isequal(Stats.SessionNames,SessionNames); ...
    isequal(Stats.DirectionNames,DirectionNames); ...
    Stats.Alpha == Alpha; ...
    Stats.MinAbsDeltaAUC == MinAbsDeltaAUC; ...
    Stats.Tests.NumContrasts == 16; ...
    numel(Stats.CrossSessionFindings) == 8; ...
    height(Stats.ContrastMetadata) == 16; ...
    isequal(size(Stats.AUC),[M,4,2,2,5]); ...
    isequal(size(Stats.MeanAUC),[4,2,2,5]); ...
    isequal(size(Stats.MeanCurves),[NK,4,2,2,5]); ...
    isequal(size(Stats.MeanPropertyEffects),[4,2,2,5]); ...
    isequal(size(Stats.CurveSpearman),[4,2,5]); ...
    isequal(size(Stats.CurvePearson),[4,2,5]); ...
    isequal(size(Stats.CurveMAD),[4,2,5]); ...
    isequal(size(Stats.CurveSignedDifference),[4,2,5]); ...
    isequal(size(Stats.PropertyRankingRho),[4,2]); ...
    isequal(size(Stats.ArchiveInfo),[1,5])];


assert(all(Checks), ...
    'Incorrect Layer 2 output metadata.');


NumMetadataChecks = NumMetadataChecks+numel(Checks);


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Metadata checks: %d\n',NumMetadataChecks);



%% 4. Test 2: Property identity and spectral support

assert(isequal(Stats.KValues,K));


assert(isequal(Stats.SpectralFractions,X));


assert(numel(K) == 107);


assert(all(diff(K(1:end-1)) == 2));


assert(K(end)-K(end-1) == 1);


assert(X(end) == 1);


assert(abs(X(end)-X(1)-211/216) ...
    <= Tolerance);


NumSpectralChecks = 7;


for p = 1:5

    I = Stats.ArchiveInfo{p};


    assert(I.PropertyIndex == PropertyIndices(p));


    assert(strcmp( ...
        I.PropertyName,ConfigurationNames{p}));


    assert(strcmp( ...
        I.PropertyField,PropertyFields{p}));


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


    NumSpectralChecks = NumSpectralChecks+10;
end


Passed(2) = true;


fprintf('Test 2 passed: property identity and support.\n');

fprintf('  Property and spectral checks: %d\n', ...
    NumSpectralChecks);

fprintf('  Integration bounds: [%.12g, %.12g]\n', ...
    X(1),X(end));



%% 5. Test 3: Historical normalized AUC

ReferenceAUC = nan(M,4,2,2,5);


ReferenceAUC_K = nan(M,4,2,2,5);


for p = 1:5

    Y = Archives{p}.Results.R2;


    for b = 1:4

        for s = 1:2

            for d = 1:2

                Current = Y(:,:,b,s,d);


                % Historical statistical script.

                A = trapz(X,Current,1)/ ...
                    (X(end)-X(1));


                % Historical summarization function.

                B = trapz(K,double(Current),1)/ ...
                    (K(end)-K(1));


                ReferenceAUC(:,b,s,d,p) = A(:);


                ReferenceAUC_K(:,b,s,d,p) = B(:);
            end
        end
    end
end


Error = abs(Stats.AUC-ReferenceAUC);


MaxAUCError = max(Error(:));


assert(MaxAUCError <= Tolerance);


ReferenceMeanAUC = reshape( ...
    mean(ReferenceAUC,1),4,2,2,5);


Error = abs(Stats.MeanAUC-ReferenceMeanAUC);


MaxAUCError = max(MaxAUCError,max(Error(:)));


assert(max(Error(:)) <= Tolerance);


NumAUCChecks = numel(ReferenceAUC)+ ...
    numel(ReferenceMeanAUC);



%% 5.1. Integration over K versus K/R

Error = abs(ReferenceAUC-ReferenceAUC_K);


MaxIntegrationError = max(Error(:));


assert(MaxIntegrationError <= Tolerance);


NumIntegrationChecks = numel(ReferenceAUC);


ReferenceMeanAUC_K = reshape( ...
    mean(ReferenceAUC_K,1),4,2,2,5);


Error = abs(ReferenceMeanAUC-ReferenceMeanAUC_K);


MaxIntegrationError = max( ...
    MaxIntegrationError,max(Error(:)));


assert(max(Error(:)) <= Tolerance);


NumIntegrationChecks = NumIntegrationChecks+ ...
    numel(ReferenceMeanAUC);



%% 5.2. Verify the terminal spectral interval

% A curve supported exclusively at K = 216
% isolates the final trapezoidal interval.

TerminalCurve = zeros(NK,1);


TerminalCurve(end) = 1;


ExpectedTerminalAUC = 1/(2*(K(end)-K(1)));


ObservedTerminalAUC = ...
    GSPTB_ComputeNormalizedAUC(X,TerminalCurve,1);


Error = abs( ...
    ObservedTerminalAUC-ExpectedTerminalAUC);


assert(Error <= Tolerance);


MaxIntegrationError = max( ...
    MaxIntegrationError,Error);


% Uniform spacing would incorrectly assign
% a two-harmonic interval to the endpoint.

UniformAUC = trapz(TerminalCurve)/(NK-1);


assert(abs(UniformAUC-ExpectedTerminalAUC) ...
    > 1e-4);


NumIntegrationChecks = NumIntegrationChecks+2;



%% 5.3. Verify use of raw R2

Y = Archives{BaselineIndex}.Results.R2_Cova;


WrongAUC = trapz(X,Y(:,:,1,1,1),1)/ ...
    (X(end)-X(1));


assert(all(abs( ...
    Stats.AUC(:,1,1,1,BaselineIndex) ...
    -WrongAUC(:)) > 0.10));


Passed(3) = true;


fprintf('Test 3 passed: historical normalized AUC.\n');

fprintf('  AUC comparisons: %d\n',NumAUCChecks);

fprintf('  Integration convention checks: %d\n', ...
    NumIntegrationChecks);

fprintf('  Maximum AUC error: %.12g\n',MaxAUCError);

fprintf('  Maximum integration error: %.12g\n', ...
    MaxIntegrationError);

fprintf('  Terminal-only AUC: %.12g\n', ...
    ObservedTerminalAUC);

fprintf('  Incorrect uniform-spacing AUC: %.12g\n', ...
    UniformAUC);



%% 6. Test 4: Historical mean prediction curves

ReferenceCurves = nan(NK,4,2,2,5);


for p = 1:5

    Y = Archives{p}.Results.R2;


    Historical1 = reshape( ...
        double(mean(Y,2)),NK,4,2,2);


    Historical2 = reshape( ...
        mean(double(Y),2,'omitnan'),NK,4,2,2);


    assert(isequal(Historical1,Historical2));


    Observed = Stats.MeanCurves(:,:,:,:,p);


    Error = max(abs( ...
        Observed(:)-Historical1(:)));


    assert(Error <= Tolerance);


    MaxCurveError = max(MaxCurveError,Error);


    NumCurveChecks = NumCurveChecks+ ...
        2*numel(Historical1);


    ReferenceCurves(:,:,:,:,p) = Historical1;
end


Passed(4) = true;


fprintf('Test 4 passed: historical mean curves.\n');

fprintf('  Mean-curve comparisons: %d\n',NumCurveChecks);

fprintf('  Maximum mean-curve error: %.12g\n', ...
    MaxCurveError);



%% 7. Test 5: Cross-session curve agreement

for p = 1:5

    for b = 1:4

        for d = 1:2

            A = ReferenceCurves(:,b,1,d,p);

            B = ReferenceCurves(:,b,2,d,p);


            Expected = [ ...
                corr(A,B,'Type','Spearman'), ...
                corr(A,B,'Type','Pearson'), ...
                mean(abs(B-A)), ...
                mean(B-A)];


            Observed = [ ...
                Stats.CurveSpearman(b,d,p), ...
                Stats.CurvePearson(b,d,p), ...
                Stats.CurveMAD(b,d,p), ...
                Stats.CurveSignedDifference(b,d,p)];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxAgreementError = max( ...
                MaxAgreementError,Error);


            NumAgreementChecks = ...
                NumAgreementChecks+4;
        end
    end
end


Passed(5) = true;


fprintf('Test 5 passed: cross-session curve agreement.\n');

fprintf('  Agreement metric checks: %d\n', ...
    NumAgreementChecks);

fprintf('  Maximum agreement error: %.12g\n', ...
    MaxAgreementError);



%% 8. Test 6: Property-ranking agreement

for b = 1:4

    for d = 1:2

        A = reshape( ...
            ReferenceMeanAUC(b,1,d,:),[],1);


        B = reshape( ...
            ReferenceMeanAUC(b,2,d,:),[],1);


        Expected = corr(A,B,'Type','Spearman');


        Observed = Stats.PropertyRankingRho(b,d);


        Error = CompareNumeric( ...
            Observed,Expected,Tolerance);


        MaxRankingError = max( ...
            MaxRankingError,Error);


        NumRankingChecks = NumRankingChecks+1;
    end
end


Passed(6) = true;


fprintf('Test 6 passed: property-ranking agreement.\n');

fprintf('  Ranking comparisons: %d\n',NumRankingChecks);

fprintf('  Maximum ranking error: %.12g\n', ...
    MaxRankingError);



%% 9. Test 7: Primary contrast construction

ExpectedNames = { ...
    'FC_minus_NFD'; ...
    'ML_minus_NFD'; ...
    'MFA_minus_NFD'; ...
    'MADC_minus_NFD'};


ExpectedDifferences = nan(M,16);


HypothesisMap = zeros(4,2,2);


T = Stats.ContrastMetadata;


for c = 1:4

    p = ContrastIndices(c);


    for s = 1:2

        for d = 1:2

            Row = find( ...
                T.ContrastIndex == c & ...
                T.SessionIndex == s & ...
                T.DirectionIndex == d);


            assert(isscalar(Row), ...
                'Missing or duplicated hypothesis.');


            HypothesisMap(c,s,d) = Row;


            assert(T.PropertyA(Row) == BaselineIndex);


            assert(T.PropertyB(Row) == p);


            assert(T.StructuralPropertyA(Row) == 3);


            assert(T.StructuralPropertyB(Row) == ...
                PropertyIndices(p));


            assert(strcmp( ...
                T.PropertyField(Row),PropertyFields{p}));


            assert(strcmp( ...
                T.Comparison(Row),ExpectedNames{c}));


            Result = Stats.Tests.Results(Row);


            assert(strcmp( ...
                Result.Comparison,ExpectedNames{c}));


            assert(strcmp( ...
                Result.Session,SessionNames{s}));


            assert(strcmp( ...
                Result.Direction,DirectionNames{d}));


            assert(isequal(Result.X(:),X));


            A = ReferenceAUC( ...
                :,CognitionIndex,s,d,BaselineIndex);


            B = ReferenceAUC( ...
                :,CognitionIndex,s,d,p);


            ExpectedDifferences(:,Row) = B-A;


            C = Result.Statistics;


            Expected = [mean(A),mean(B),mean(B-A)];


            Observed = [ ...
                C.MeanA,C.MeanB,C.MeanDifference];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxContrastError = max( ...
                MaxContrastError,Error);


            % Independently recover the prescribed
            % scientific effect.

            Error = abs( ...
                C.MeanDifference-Effects(p,s,d));


            assert(Error <= Tolerance);


            MaxContrastError = max( ...
                MaxContrastError,Error);


            NumContrastChecks = NumContrastChecks+15;
        end
    end
end


assert(numel(unique(HypothesisMap(:))) == 16);


assert(numel(unique({Stats.Tests.Results.Name})) == 16);


Passed(7) = true;


fprintf('Test 7 passed: primary contrast construction.\n');

fprintf('  Primary hypotheses: 16\n');

fprintf('  Contrast checks: %d\n',NumContrastChecks);

fprintf('  Maximum contrast error: %.12g\n', ...
    MaxContrastError);



%% 10. Test 8: Independent inferential statistics

assert(abs(Stats.CorrectionFactor- ...
    ExpectedCorrection) <= Tolerance);


assert(isequal( ...
    Stats.TestTrainRatio,NumTest./NumTrain));


ExpectedP = nan(16,1);

ExpectedDelta = nan(16,1);


NominalP = nan(16,1);


RealizedSE = nan(16,1);

NominalSE = nan(16,1);


DF = M-1;


CriticalT = tinv(1-Alpha/2,DF);


for h = 1:16

    D = ExpectedDifferences(:,h);


    Mu = sum(D)/M;


    SD = sqrt(sum((D-Mu).^2)/(M-1));


    SE = SD*sqrt(ExpectedCorrection);


    TStatistic = Mu/SE;


    % Independent two-sided Student t probability
    % calculated using the incomplete beta function.

    P = betainc( ...
        DF/(DF+TStatistic^2),DF/2,0.5);


    CI = Mu+[-1,1]*CriticalT*SE;


    ExpectedP(h) = P;

    ExpectedDelta(h) = Mu;


    C = Stats.Tests.Results(h).Statistics;


    Expected = [ ...
        Mu,SD,SD^2,ExpectedCorrection, ...
        SE,TStatistic,DF,CI];


    Observed = [ ...
        C.MeanDifference, ...
        C.StdDifference, ...
        C.VarianceDifference, ...
        C.Correction, ...
        C.SE,C.T,C.DF,C.CI(:)'];


    Error = max(abs(Observed-Expected));


    assert(all(abs(Observed-Expected) <= ...
        Tolerance*max(1,abs(Expected))));


    assert(abs(C.P-P) <= ProbabilityTolerance);


    MaxInferentialError = max( ...
        MaxInferentialError,Error);


    NumInferentialChecks = ...
        NumInferentialChecks+10;



    %% 10.1. Historical nominal correction

    SENominal = SD*sqrt(NominalCorrection);


    TNominal = Mu/SENominal;


    PNominal = betainc( ...
        DF/(DF+TNominal^2),DF/2,0.5);


    CINominal = Mu+[-1,1]*CriticalT*SENominal;


    NominalP(h) = PNominal;


    RealizedSE(h) = SE;

    NominalSE(h) = SENominal;


    ExpectedRatio = sqrt( ...
        ExpectedCorrection/NominalCorrection);


    ErrorSE = abs( ...
        C.SE/SENominal-ExpectedRatio);


    assert(ErrorSE <= Tolerance);


    % The confidence interval width must change
    % according to the same SE ratio.

    WidthRealized = C.CI(2)-C.CI(1);


    WidthNominal = CINominal(2)-CINominal(1);


    ErrorCI = abs( ...
        WidthRealized/WidthNominal-ExpectedRatio);


    assert(ErrorCI <= Tolerance);


    % Changing the correction must not change
    % the paired effect estimate.

    ErrorEffect = abs( ...
        mean(CINominal)-C.MeanDifference);


    assert(ErrorEffect <= Tolerance);


    % A smaller correction produces a smaller
    % standard error and no larger two-sided p.

    assert(C.SE < SENominal);


    assert(C.P <= PNominal+ProbabilityTolerance);


    MaxCorrectionError = max( ...
        [MaxCorrectionError, ...
         ErrorSE,ErrorCI,ErrorEffect]);


    NumCorrectionChecks = NumCorrectionChecks+5;
end



%% 10.2. Independent Holm adjustment

ExpectedHolm = IndependentHolm(ExpectedP);


NominalHolm = IndependentHolm(NominalP);


MaxHolmError = max(abs( ...
    Stats.Tests.PHolm(:)-ExpectedHolm));


assert(MaxHolmError <= ProbabilityTolerance);


assert(all(abs(Stats.Tests.P(:)-ExpectedP) ...
    <= ProbabilityTolerance));


assert(isequal( ...
    Stats.Tests.Significant(:),ExpectedHolm < Alpha));


NumInferentialChecks = NumInferentialChecks+ ...
    3*16+2;



%% 10.3. Quantify the correction change

ExpectedSEChange = 100*( ...
    sqrt(ExpectedCorrection/NominalCorrection)-1);


ObservedSEChange = ...
    100*(RealizedSE./NominalSE-1);


Error = max(abs( ...
    ObservedSEChange-ExpectedSEChange));


assert(Error <= Tolerance);


MaxCorrectionError = max( ...
    MaxCorrectionError,Error);


NumCorrectionChecks = NumCorrectionChecks+16;


MaxRawPChange = max(abs(ExpectedP-NominalP));


MaxHolmPChange = max(abs( ...
    ExpectedHolm-NominalHolm));


NumChangedDecisions = nnz( ...
    (ExpectedHolm < Alpha) ~= ...
    (NominalHolm < Alpha));


Passed(8) = true;


fprintf('Test 8 passed: independent inferential statistics.\n');

fprintf('  Inferential checks: %d\n', ...
    NumInferentialChecks);

fprintf('  Correction comparison checks: %d\n', ...
    NumCorrectionChecks);

fprintf('  Realized correction: %.12g\n', ...
    ExpectedCorrection);

fprintf('  Nominal correction: %.12g\n', ...
    NominalCorrection);

fprintf('  Relative SE change: %.8f%%\n', ...
    ExpectedSEChange);

fprintf('  Maximum raw p change: %.12g\n', ...
    MaxRawPChange);

fprintf('  Maximum Holm p change: %.12g\n', ...
    MaxHolmPChange);

fprintf('  Changed significance decisions: %d\n', ...
    NumChangedDecisions);

fprintf('  Maximum inferential error: %.12g\n', ...
    MaxInferentialError);

fprintf('  Maximum Holm error: %.12g\n', ...
    MaxHolmError);

fprintf('  Maximum correction comparison error: %.12g\n', ...
    MaxCorrectionError);



%% 11. Test 9: Cross-session reporting criteria

F = Stats.CrossSessionFindings;


ExpectedRetained = false(4,2);


ObservedRetained = false(4,2);


ExpectedReplicated = false(4,2);


for c = 1:4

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
            strcmp({F.Comparison},ExpectedNames{c}) & ...
            strcmp({F.Direction},DirectionNames{d}));


        assert(isscalar(Row));


        Current = F(Row);


        assert(abs(Current.DeltaAUC_REST1-Delta1) ...
            <= Tolerance);


        assert(abs(Current.DeltaAUC_REST2-Delta2) ...
            <= Tolerance);


        assert(Current.BothSignificant == ...
            BothSignificant);


        assert(Current.SameDirection == SameDirection);


        assert(Current.BothLargeEnough == ...
            BothLargeEnough);


        assert(Current.Replicated == Replicated);


        assert(Current.RetainInMainText == Retain);


        ObservedRetained(c,d) = ...
            Current.RetainInMainText;


        NumReportingChecks = NumReportingChecks+8;
    end
end



%% 11.1. Verify prescribed outcomes

PrescribedRetained = logical([ ...
    1,1; ...
    0,0; ...
    0,1; ...
    1,0]);


assert(isequal( ...
    ExpectedRetained,PrescribedRetained));


assert(isequal( ...
    ObservedRetained,PrescribedRetained));


% Significant but insufficiently large effects.

assert(ExpectedReplicated(2,1));

assert(~ObservedRetained(2,1));


assert(ExpectedReplicated(4,2));

assert(~ObservedRetained(4,2));


NumReportingChecks = NumReportingChecks+6;



%% 11.2. Custom reporting threshold

StrictThreshold = 0.10;


StrictStats = Paper3_StatisticsLayer2( ...
    Archives,Alpha,StrictThreshold);


assert(isequal( ...
    StrictStats.Tests.P,Stats.Tests.P));


assert(isequal( ...
    StrictStats.Tests.PHolm,Stats.Tests.PHolm));


assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));


assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Stats.CrossSessionFindings.Replicated]));


NumReportingChecks = NumReportingChecks+4;


Passed(9) = true;


fprintf('Test 9 passed: cross-session reporting criteria.\n');

fprintf('  Reporting checks: %d\n',NumReportingChecks);

fprintf('  Matched cross-session comparisons: 8\n');

fprintf('  Synthetic replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('  Synthetic retained comparisons: %d\n', ...
    nnz(ObservedRetained));



%% 12. Test 10: Descriptive property effects

for p = 1:5

    for b = 1:4

        for s = 1:2

            for d = 1:2

                A = ReferenceAUC( ...
                    :,b,s,d,BaselineIndex);


                B = ReferenceAUC(:,b,s,d,p);


                Expected = mean(B-A);


                Observed = ...
                    Stats.MeanPropertyEffects(b,s,d,p);


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxPropertyEffectError = max( ...
                    MaxPropertyEffectError,Error);


                NumPropertyEffectChecks = ...
                    NumPropertyEffectChecks+1;
            end
        end
    end
end



%% 12.1. Exact reference effects

ReferenceEffects = ...
    Stats.MeanPropertyEffects(:,:,:,BaselineIndex);


assert(all(ReferenceEffects(:) == 0));


NumPropertyEffectChecks = ...
    NumPropertyEffectChecks+numel(ReferenceEffects);



%% 12.2. Historical vectorized expression

Expected = reshape( ...
    mean(ReferenceAUC ...
        -ReferenceAUC(:,:,:,:,BaselineIndex),1), ...
    4,2,2,5);


Error = CompareNumeric( ...
    Stats.MeanPropertyEffects,Expected,Tolerance);


MaxPropertyEffectError = max( ...
    MaxPropertyEffectError,Error);


NumPropertyEffectChecks = ...
    NumPropertyEffectChecks+numel(Expected);


Passed(10) = true;


fprintf('Test 10 passed: descriptive property effects.\n');

fprintf('  Property effect checks: %d\n', ...
    NumPropertyEffectChecks);

fprintf('  Exact reference zeros: %d/%d\n', ...
    nnz(ReferenceEffects == 0), ...
    numel(ReferenceEffects));

fprintf('  Maximum property effect error: %.12g\n', ...
    MaxPropertyEffectError);



%% 13. Test 11: Behavioral summary tables

Cog = Stats.Summary.BehaviorCognition;

PS = Stats.Summary.BehaviorProcessingSpeed;

Repro = Stats.Summary.CrossSession;


assert(isequal(size(Cog),[20,6]));

assert(isequal(size(PS),[20,7]));

assert(isequal(size(Repro),[10,5]));


ExpectedCogNames = { ...
    'Property','Session','Direction', ...
    'AUC','MaxR2','KAtMax'};


ExpectedPSNames = { ...
    'Property','Session','Direction', ...
    'MaxR2','KAtMax','NumPositive','FracPositive'};


ExpectedReproNames = { ...
    'Property','Direction','Spearman','MAD','Bias'};


assert(isequal( ...
    Cog.Properties.VariableNames,ExpectedCogNames));


assert(isequal( ...
    PS.Properties.VariableNames,ExpectedPSNames));


assert(isequal( ...
    Repro.Properties.VariableNames,ExpectedReproNames));


NumSummaryChecks = 6;


for p = 1:5

    Property = PropertyFields{p};


    for d = 1:2

        for s = 1:2


            %% 13.1. Cognition summary

            Row = find( ...
                strcmp(Cog.Property,Property) & ...
                Cog.Session == s & ...
                Cog.Direction == d);


            assert(isscalar(Row));


            Curve = ReferenceCurves( ...
                :,CognitionIndex,s,d,p);


            [Peak,Index] = max(Curve);


            % Use integration over K to reproduce
            % the historical summarization routine.

            Expected = [ ...
                ReferenceMeanAUC_K( ...
                    CognitionIndex,s,d,p), ...
                Peak,K(Index)];


            Observed = [ ...
                Cog.AUC(Row), ...
                Cog.MaxR2(Row), ...
                Cog.KAtMax(Row)];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxSummaryError = max( ...
                MaxSummaryError,Error);


            NumSummaryChecks = NumSummaryChecks+4;



            %% 13.2. Processing Speed summary

            Row = find( ...
                strcmp(PS.Property,Property) & ...
                PS.Session == s & ...
                PS.Direction == d);


            assert(isscalar(Row));


            Curve = ReferenceCurves( ...
                :,ProcessingSpeedIndex,s,d,p);


            [Peak,Index] = max(Curve);


            Positive = sum(Curve > 0);


            Expected = [ ...
                Peak,K(Index),Positive,Positive/NK];


            Observed = [ ...
                PS.MaxR2(Row), ...
                PS.KAtMax(Row), ...
                PS.NumPositive(Row), ...
                PS.FracPositive(Row)];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxSummaryError = max( ...
                MaxSummaryError,Error);


            NumSummaryChecks = NumSummaryChecks+5;
        end



        %% 13.3. Cross-session summary

        Row = find( ...
            strcmp(Repro.Property,Property) & ...
            Repro.Direction == d);


        assert(isscalar(Row));


        A = ReferenceCurves(:,CognitionIndex,1,d,p);

        B = ReferenceCurves(:,CognitionIndex,2,d,p);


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


        MaxSummaryError = max( ...
            MaxSummaryError,Error);


        NumSummaryChecks = NumSummaryChecks+4;
    end
end


Passed(11) = true;


fprintf('Test 11 passed: behavioral summary tables.\n');

fprintf('  Cognition rows: %d\n',height(Cog));

fprintf('  Processing Speed rows: %d\n',height(PS));

fprintf('  Cross-session rows: %d\n',height(Repro));

fprintf('  Summary checks: %d\n',NumSummaryChecks);

fprintf('  Maximum summary error: %.12g\n', ...
    MaxSummaryError);



%% 14. Test 12: Factor ordering and archive pairing



%% 14.1. Consistent permutation of behavioral factors

Order = [4,3,1,2];


Permuted = Archives;


for p = 1:5

    Current = Permuted{p}.Results;


    Current.FactorNames = ...
        Current.FactorNames(Order);


    Current.R2 = Current.R2(:,:,Order,:,:);


    Current.R2_Cova = ...
        Current.R2_Cova(:,:,Order,:,:);


    Current.LambdaOpt = ...
        Current.LambdaOpt(:,:,Order,:,:);


    Permuted{p}.Results = Current;
end


PermutedStats = Paper3_StatisticsLayer2( ...
    Permuted,Alpha,MinAbsDeltaAUC);



%% 14.1.1. Factor ordering

assert(isequal( ...
    PermutedStats.FactorNames,FactorNames(Order)));



%% 14.1.2. Numerical invariance

% Reordering multidimensional arrays may introduce
% floating-point differences in vectorized
% numerical operations.
%
% Require numerical equivalence rather than
% bitwise identity for continuous quantities.

PermutationErrors = zeros(4,1);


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
    PermutedStats.MeanPropertyEffects, ...
    Stats.MeanPropertyEffects(Order,:,:,:), ...
    Tolerance);



%% 14.1.3. Inferential invariance

assert(isequal( ...
    PermutedStats.Tests.P,Stats.Tests.P));


assert(isequal( ...
    PermutedStats.Tests.PHolm,Stats.Tests.PHolm));


assert(isequal( ...
    PermutedStats.Tests.Significant, ...
    Stats.Tests.Significant));


assert(isequaln( ...
    PermutedStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings));



%% 14.1.4. Behavioral summary invariance

% Cognition summary: compare the continuous
% AUC and peak prediction values numerically.
%
% Require exact identity for property labels,
% sessions, directions and peak cutoff indices.

A = PermutedStats.Summary.BehaviorCognition;

B = Stats.Summary.BehaviorCognition;


assert(isequaln( ...
    A(:,{'Property','Session','Direction','KAtMax'}), ...
    B(:,{'Property','Session','Direction','KAtMax'})));


ErrorCog = CompareNumeric( ...
    A{:,{'AUC','MaxR2'}}, ...
    B{:,{'AUC','MaxR2'}},Tolerance);


% Processing Speed and cross-session summaries
% depend on the mean curves, which are unchanged.

assert(isequaln( ...
    PermutedStats.Summary.BehaviorProcessingSpeed, ...
    Stats.Summary.BehaviorProcessingSpeed));


assert(isequaln( ...
    PermutedStats.Summary.CrossSession, ...
    Stats.Summary.CrossSession));



%% 14.1.5. Record numerical discrepancies

fprintf('  Maximum factor-permutation AUC error: %.12g\n', ...
    PermutationErrors(1));


fprintf('  Maximum factor-permutation mean AUC error: %.12g\n', ...
    PermutationErrors(2));


fprintf('  Maximum factor-permutation curve error: %.12g\n', ...
    PermutationErrors(3));


fprintf('  Maximum factor-permutation effect error: %.12g\n', ...
    PermutationErrors(4));


fprintf('  Maximum factor-permutation summary error: %.12g\n', ...
    ErrorCog);


NumPairingChecks = NumPairingChecks+13;



%% 14.2. Row versus column archive orientation

ColumnStats = Paper3_StatisticsLayer2( ...
    Archives(:),Alpha,MinAbsDeltaAUC);


assert(isequaln(ColumnStats,Stats));


NumPairingChecks = NumPairingChecks+1;



%% 14.3. Default reporting options

DefaultStats = Paper3_StatisticsLayer2(Archives);


assert(isequaln(DefaultStats,Stats));


NumPairingChecks = NumPairingChecks+1;



%% 14.4. Verify all archive pairings

for p = 1:5

    I = Paper3_ValidateStatisticalInputs( ...
        Archives{BaselineIndex},Archives{p});


    assert(I.PairingVerified);


    assert(isequal(I.NumTrain,NumTrain));


    assert(isequal(I.NumTest,NumTest));


    assert(abs(I.Correction-ExpectedCorrection) ...
        <= Tolerance);


    NumPairingChecks = NumPairingChecks+4;
end


Passed(12) = true;


fprintf('Test 12 passed: factor ordering and pairing.\n');

fprintf('  Pairing and ordering checks: %d\n', ...
    NumPairingChecks);



%% 15. Test 13: Invalid archive rejection

Cases = cell(0,3);



%% 15.1. Invalid top-level inputs

Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives(1:4)), ...
    'Missing structural property', ...
    'five-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2([Archives,Archives]), ...
    'Excess structural properties', ...
    'five-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(struct()), ...
    'Noncell archive input', ...
    'five-element cell vector'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives,0), ...
    'Invalid Alpha: zero', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives,1), ...
    'Invalid Alpha: one', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives,NaN), ...
    'Invalid Alpha: NaN', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives,Alpha,-0.01), ...
    'Negative magnitude threshold', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Archives,Alpha,Inf), ...
    'Nonfinite magnitude threshold', ...
    ''};



%% 15.2. Missing or incorrect structural properties

Bad = Archives;

Bad{5} = [];


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing archive', ...
    ''};


Bad = Archives;

Bad([1,3]) = Bad([3,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Swapped structural properties', ...
    'Incorrect structural property index'};


Bad = Archives;

Bad{5} = Bad{BaselineIndex};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Duplicated reference property', ...
    'Incorrect structural property index'};


Bad = Archives;

Bad{5}.Results = rmfield( ...
    Bad{5}.Results,'PropertyIndex');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing structural property index', ...
    'Missing structural property index'};


Bad = Archives;

Bad{5}.Results = rmfield( ...
    Bad{5}.Results,'PropertyName');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing structural property name', ...
    'Missing structural property name'};


Bad = Archives;

Bad{5}.Results.PropertyName = 'MedianFA';


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect structural property name', ...
    'Incorrect structural property name'};


Bad = Archives;

Bad{5} = rmfield(Bad{5},'PredOpts');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing prediction options', ...
    ''};



%% 15.3. Incorrect atlas identity

Bad = Archives;

Bad{5}.Cfg.Atlas.Scale = 2;

Bad{5}.Results.Scale = 2;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect atlas scale', ...
    'Expected Lausanne 2018 Scale 3'};


Bad = Archives;

Bad{5}.Cfg.Atlas.IsCortexOnly = false;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect atlas coverage', ...
    'Expected cortex-only atlas coverage'};


Bad = Archives;

Bad{5}.Cfg.Atlas.RegionIndices([1,2]) = ...
    Bad{5}.Cfg.Atlas.RegionIndices([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect cortical region ordering', ...
    'Incorrect cortical region selection or ordering'};



%% 15.4. Participant and prediction incompatibility

Bad = Archives;

Bad{5}.Results.SubjectIndices([1,2]) = ...
    Bad{5}.Results.SubjectIndices([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Inconsistent participant ordering', ...
    ''};


Bad = Archives;

Bad{5}.Results.FactorNames([1,2]) = ...
    Bad{5}.Results.FactorNames([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Inconsistent factor ordering', ...
    ''};


Bad = Archives;

Bad{5}.PredOpts.Covariate_REST2(1) = ...
    Bad{5}.PredOpts.Covariate_REST2(1)+0.01;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Inconsistent motion covariate', ...
    ''};


Bad = Archives;

Bad{5}.PredOpts.IncludeIntercept = true;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Inconsistent intercept convention', ...
    ''};


Bad = Archives;


Fields = {'tt','leftout','train','test'};


for f = 1:numel(Fields)

    Name = Fields{f};


    Current = Bad{5}.PredOpts.Splits.(Name);


    Current([1,2]) = Current([2,1]);


    Bad{5}.PredOpts.Splits.(Name) = Current;
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Inconsistent outer partition ordering', ...
    ''};



%% 15.5. Invalid spectral support

Bad = Archives;

Bad{5}.Results.KValues(1) = 4;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect initial spectral cutoff', ...
    'Incorrect Layer 2 spectral cutoffs'};


Bad = Archives;


Bad{5}.Results.KValues(end) = [];


Bad{5}.Results.R2(end,:,:,:,:) = [];

Bad{5}.Results.R2_Cova(end,:,:,:,:) = [];

Bad{5}.Results.LambdaOpt(end,:,:,:,:) = [];


Bad{5}.Results.Completed(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing terminal spectral cutoff', ...
    'Expected 107 spectral cutoffs'};



%% 15.6. Invalid prediction results

Bad = Archives;

Bad{5}.Results.Completed(end) = false;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incomplete prediction archive', ...
    ''};


Bad = Archives;

Bad{5}.Results.R2(1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Nonfinite raw prediction value', ...
    'Nonfinite R2'};


Bad = Archives;

Bad{5}.Results.R2(1) = Inf;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Infinite raw prediction value', ...
    ''};


Bad = Archives;

Bad{5}.Results.R2 = single(Bad{5}.Results.R2);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Unexpected prediction precision', ...
    'Expected double-precision Layer 2 R2'};


Bad = Archives;

Bad{5}.Results.R2 = ...
    Bad{5}.Results.R2(:,1:end-1,:,:,:);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Incorrect prediction dimensions', ...
    ''};



%% 15.7. Missing Processing Speed factor

Bad = Archives;


for p = 1:5

    Bad{p}.Results.FactorNames{3} = 'OtherFactor';
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer2(Bad), ...
    'Missing Processing Speed factor', ...
    'Processing Speed factor not uniquely identified'};



%% 15.8. Execute invalid input tests

for c = 1:size(Cases,1)

    ExpectFailure( ...
        Cases{c,1},Cases{c,2},Cases{c,3});


    NumRejected = NumRejected+1;
end


NumExpectedRejected = size(Cases,1);


assert(NumRejected == NumExpectedRejected);


Passed(13) = true;


fprintf('Test 13 passed: invalid archive rejection.\n');

fprintf('  Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);



%% 16. Test 14: Optional empirical verification

if isempty(ValidationOpts.EmpiricalDataDir)

    Skipped(14) = true;


    fprintf(['Test 14 skipped: empirical verification ' ...
        'not requested.\n']);

else

    DataDir = ValidationOpts.EmpiricalDataDir;


    EmpiricalArchives = cell(1,5);


    for p = 1:5

        FileName = sprintf( ...
            'Paper3_Property_%s.mat', ...
            ConfigurationNames{p});


        FilePath = fullfile(DataDir,FileName);


        assert(isfile(FilePath), ...
            'Missing empirical archive: %s',FilePath);


        EmpiricalArchives{p} = load( ...
            FilePath,'Results','PredOpts','Cfg');


        NumEmpiricalArchives = ...
            NumEmpiricalArchives+1;
    end


    EmpiricalStats = Paper3_StatisticsLayer2( ...
        EmpiricalArchives,Alpha,MinAbsDeltaAUC);


    [NumEmpiricalChecks,MaxEmpiricalError, ...
        EmpiricalDiagnostics] = ...
        CheckEmpiricalExpressions( ...
            EmpiricalArchives,EmpiricalStats, ...
            Tolerance,ProbabilityTolerance);


    Passed(14) = true;


    fprintf('Test 14 passed: empirical verification.\n');

    fprintf('  Empirical archives: %d\n', ...
        NumEmpiricalArchives);

    fprintf('  Empirical comparisons: %d\n', ...
        NumEmpiricalChecks);

    fprintf('  Maximum empirical error: %.12g\n', ...
        MaxEmpiricalError);


    fprintf('  Empirical participants: %d\n', ...
        numel(EmpiricalStats.SubjectIndices));


    fprintf('  Empirical outer partitions: %d\n', ...
        EmpiricalStats.Tests.NumSplits);


    fprintf('  Empirical realized correction: %.12g\n', ...
        EmpiricalStats.CorrectionFactor);


    fprintf('  Empirical nominal correction: %.12g\n', ...
        EmpiricalDiagnostics.NominalCorrection);


    fprintf('  Empirical relative SE change: %.8f%%\n', ...
        EmpiricalDiagnostics.RelativeSEChange);


    fprintf('  Empirical maximum raw p change: %.12g\n', ...
        EmpiricalDiagnostics.MaxRawPChange);


    fprintf('  Empirical maximum Holm p change: %.12g\n', ...
        EmpiricalDiagnostics.MaxHolmPChange);


    fprintf('  Empirical changed significance decisions: %d\n', ...
        EmpiricalDiagnostics.NumChangedDecisions);


    fprintf('  Empirical main-text findings: %d\n', ...
        nnz([EmpiricalStats.CrossSessionFindings. ...
            RetainInMainText]));


    fprintf('\nEmpirical cross-session findings:\n');


    disp(struct2table( ...
        EmpiricalStats.CrossSessionFindings));
end



%% 17. Global validation summary

assert(all(Passed | Skipped), ...
    'One or more Layer 2 statistical tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d executed\n', ...
    nnz(Passed),NumTests-nnz(Skipped));


fprintf('Tests skipped: %d\n',nnz(Skipped));


fprintf('Metadata checks: %d\n',NumMetadataChecks);

fprintf('Property and spectral checks: %d\n', ...
    NumSpectralChecks);

fprintf('AUC comparisons: %d\n',NumAUCChecks);

fprintf('Integration convention checks: %d\n', ...
    NumIntegrationChecks);

fprintf('Mean-curve comparisons: %d\n',NumCurveChecks);

fprintf('Curve agreement checks: %d\n',NumAgreementChecks);

fprintf('Property-ranking checks: %d\n',NumRankingChecks);

fprintf('Contrast checks: %d\n',NumContrastChecks);

fprintf('Inferential checks: %d\n',NumInferentialChecks);

fprintf('Correction comparison checks: %d\n', ...
    NumCorrectionChecks);

fprintf('Reporting checks: %d\n',NumReportingChecks);

fprintf('Property effect checks: %d\n', ...
    NumPropertyEffectChecks);

fprintf('Summary checks: %d\n',NumSummaryChecks);

fprintf('Pairing and ordering checks: %d\n', ...
    NumPairingChecks);


fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);


fprintf('Empirical archives: %d\n',NumEmpiricalArchives);

fprintf('Empirical comparisons: %d\n',NumEmpiricalChecks);


fprintf('\nMaximum numerical errors\n');

fprintf('  Normalized AUC: %.12g\n',MaxAUCError);

fprintf('  Integration conventions: %.12g\n', ...
    MaxIntegrationError);

fprintf('  Mean curves: %.12g\n',MaxCurveError);

fprintf('  Curve agreement: %.12g\n',MaxAgreementError);

fprintf('  Property ranking: %.12g\n',MaxRankingError);

fprintf('  Contrast estimates: %.12g\n',MaxContrastError);

fprintf('  Inferential statistics: %.12g\n', ...
    MaxInferentialError);

fprintf('  Holm correction: %.12g\n',MaxHolmError);

fprintf('  Correction comparison: %.12g\n', ...
    MaxCorrectionError);

fprintf('  Property effects: %.12g\n', ...
    MaxPropertyEffectError);

fprintf('  Behavioral summaries: %.12g\n',MaxSummaryError);


if Passed(14)

    fprintf('  Empirical expressions: %.12g\n', ...
        MaxEmpiricalError);
end


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll executed Layer 2 statistical tests passed.\n');



%% Local functions

function Error = CompareNumeric(A,B,Tolerance)
% Compare numerical arrays while explicitly
% preserving undefined correlation values.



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
            'Numerical error exceeds tolerance.');

    else

        Error = 0;
    end

end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted
% probabilities using explicit maxima over
% preceding sorted hypotheses.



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
    CheckEmpiricalExpressions( ...
        Archives,Stats,Tolerance,ProbabilityTolerance)
% Compare migrated empirical statistics against
% direct historical-style numerical expressions.
%
% Independently compute inferential statistics
% using both the historical nominal correction
% and the migrated realized correction.



    NumChecks = 0;

    MaxError = 0;


    K = [5:2:215,216]';


    X = K/216;


    NK = numel(K);


    M = Stats.Tests.NumSplits;


    BaselineIndex = 2;


    AUC = nan(M,4,2,2,5);


    AUC_K = nan(M,4,2,2,5);



    %% 1. AUC, mean curves and curve agreement

    for p = 1:5

        Y = Archives{p}.Results.R2;


        MeanCurve = reshape( ...
            mean(double(Y),2,'omitnan'),NK,4,2,2);


        Error = CompareNumeric( ...
            Stats.MeanCurves(:,:,:,:,p), ...
            MeanCurve,Tolerance);


        MaxError = max(MaxError,Error);


        NumChecks = NumChecks+numel(MeanCurve);


        for b = 1:4

            for d = 1:2

                for s = 1:2

                    Current = Y(:,:,b,s,d);


                    Expected = trapz(X,Current,1)/ ...
                        (X(end)-X(1));


                    ExpectedK = trapz(K,double(Current),1)/ ...
                        (K(end)-K(1));


                    AUC(:,b,s,d,p) = Expected(:);


                    AUC_K(:,b,s,d,p) = ExpectedK(:);


                    Error = CompareNumeric( ...
                        Stats.AUC(:,b,s,d,p), ...
                        Expected(:),Tolerance);


                    MaxError = max(MaxError,Error);


                    Error = CompareNumeric( ...
                        Expected(:),ExpectedK(:),Tolerance);


                    MaxError = max(MaxError,Error);


                    NumChecks = NumChecks+2*M;
                end


                A = MeanCurve(:,b,1,d);

                B = MeanCurve(:,b,2,d);


                Expected = [ ...
                    corr(A,B,'Type','Spearman'), ...
                    corr(A,B,'Type','Pearson'), ...
                    mean(abs(B-A)), ...
                    mean(B-A)];


                Observed = [ ...
                    Stats.CurveSpearman(b,d,p), ...
                    Stats.CurvePearson(b,d,p), ...
                    Stats.CurveMAD(b,d,p), ...
                    Stats.CurveSignedDifference(b,d,p)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxError = max(MaxError,Error);


                NumChecks = NumChecks+4;
            end
        end
    end



    %% 2. Mean AUC and descriptive property effects

    MeanAUC = reshape(mean(AUC,1),4,2,2,5);


    Error = CompareNumeric( ...
        Stats.MeanAUC,MeanAUC,Tolerance);


    MaxError = max(MaxError,Error);


    NumChecks = NumChecks+numel(MeanAUC);


    ExpectedEffects = reshape( ...
        mean(AUC-AUC(:,:,:,:,BaselineIndex),1), ...
        4,2,2,5);


    Error = CompareNumeric( ...
        Stats.MeanPropertyEffects, ...
        ExpectedEffects,Tolerance);


    MaxError = max(MaxError,Error);


    NumChecks = NumChecks+numel(ExpectedEffects);



    %% 3. Property-ranking agreement

    for b = 1:4

        for d = 1:2

            A = reshape(MeanAUC(b,1,d,:),[],1);

            B = reshape(MeanAUC(b,2,d,:),[],1);


            Expected = corr(A,B,'Type','Spearman');


            Error = CompareNumeric( ...
                Stats.PropertyRankingRho(b,d), ...
                Expected,Tolerance);


            MaxError = max(MaxError,Error);


            NumChecks = NumChecks+1;
        end
    end



    %% 4. Independent realized correction

    Splits = Archives{BaselineIndex}.PredOpts.Splits;


    NumTrain = cellfun(@numel,Splits.tt(:));


    NumTest = cellfun(@numel,Splits.leftout(:));


    RealizedCorrection = ...
        1/M+mean(NumTest./NumTrain);


    NominalCorrection = 1/M+0.25;


    Error = abs( ...
        Stats.CorrectionFactor-RealizedCorrection);


    assert(Error <= Tolerance);


    MaxError = max(MaxError,Error);


    NumChecks = NumChecks+1;



    %% 5. Primary paired inferential statistics

    CognitionIndex = find(strcmp( ...
        Stats.FactorNames,'Cognition'));


    T = Stats.ContrastMetadata;


    NumHypotheses = height(T);


    PRealized = nan(NumHypotheses,1);

    PNominal = nan(NumHypotheses,1);


    DF = M-1;


    CriticalT = tinv(1-Stats.Alpha/2,DF);


    for h = 1:NumHypotheses

        A = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.PropertyA(h));


        B = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.PropertyB(h));


        D = B-A;


        Mu = mean(D);


        SD = std(D,0);


        if all(D == D(1))

            Mu = D(1);

            SD = 0;
        end


        SE = SD*sqrt(RealizedCorrection);


        SENominal = SD*sqrt(NominalCorrection);


        if SD == 0

            if Mu == 0

                TRealized = 0;

                PRealized(h) = 1;

                PNominal(h) = 1;

            else

                TRealized = sign(Mu)*Inf;

                PRealized(h) = 0;

                PNominal(h) = 0;
            end


            CI = [Mu,Mu];

        else

            TRealized = Mu/SE;


            TNominal = Mu/SENominal;


            PRealized(h) = betainc( ...
                DF/(DF+TRealized^2),DF/2,0.5);


            PNominal(h) = betainc( ...
                DF/(DF+TNominal^2),DF/2,0.5);


            CI = Mu+[-1,1]*CriticalT*SE;
        end


        C = Stats.Tests.Results(h).Statistics;


        Expected = [Mu,SD,SE,TRealized,CI];


        Observed = [ ...
            C.MeanDifference,C.StdDifference, ...
            C.SE,C.T,C.CI(:)'];


        % Compare t-statistics using a relative
        % tolerance when their magnitude is large.

        Scale = max(1,abs(Expected));


        Scale(~isfinite(Scale)) = 1;


        Error = CompareNumeric( ...
            Observed./Scale, ...
            Expected./Scale,Tolerance);


        MaxError = max(MaxError,Error);


        assert(abs(C.P-PRealized(h)) ...
            <= ProbabilityTolerance);


        MaxError = max( ...
            MaxError,abs(C.P-PRealized(h)));


        NumChecks = NumChecks+7;
    end



    %% 6. Independent Holm correction

    HolmRealized = IndependentHolm(PRealized);


    HolmNominal = IndependentHolm(PNominal);


    Error = CompareNumeric( ...
        Stats.Tests.P(:), ...
        PRealized,ProbabilityTolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        Stats.Tests.PHolm(:), ...
        HolmRealized,ProbabilityTolerance);


    MaxError = max(MaxError,Error);


    assert(isequal( ...
        Stats.Tests.Significant(:), ...
        HolmRealized < Stats.Alpha));


    NumChecks = NumChecks+3*NumHypotheses;



    %% 7. Historical Cognition summary AUC

    Cog = Stats.Summary.BehaviorCognition;


    for p = 1:5

        for s = 1:2

            for d = 1:2

                Row = find( ...
                    strcmp(Cog.Property, ...
                        Stats.PropertyFields{p}) & ...
                    Cog.Session == s & ...
                    Cog.Direction == d);


                assert(isscalar(Row));


                Expected = mean( ...
                    AUC_K(:,CognitionIndex,s,d,p));


                Error = CompareNumeric( ...
                    Cog.AUC(Row),Expected,Tolerance);


                MaxError = max(MaxError,Error);


                NumChecks = NumChecks+1;
            end
        end
    end



    %% 8. Diagnostics for the correction change

    Diagnostics = struct();


    Diagnostics.NominalCorrection = ...
        NominalCorrection;


    Diagnostics.RealizedCorrection = ...
        RealizedCorrection;


    Diagnostics.RelativeSEChange = 100*( ...
        sqrt(RealizedCorrection/NominalCorrection)-1);


    Diagnostics.MaxRawPChange = max(abs( ...
        PRealized-PNominal));


    Diagnostics.MaxHolmPChange = max(abs( ...
        HolmRealized-HolmNominal));


    Diagnostics.NumChangedDecisions = nnz( ...
        (HolmRealized < Stats.Alpha) ~= ...
        (HolmNominal < Stats.Alpha));

end