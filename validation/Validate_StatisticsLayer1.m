% Validate_StatisticsLayer1
%
% Validate the integrated statistical analysis
% of Layer 1 of Paper 3.
%
% DESCRIPTION
%
%   Constructs eight synthetic prediction archives
%   representing the four Lausanne 2018 scales,
%   with and without subcortical regions.
%
%   Independently validates normalized AUC,
%   mean prediction curves, cross-session curve
%   agreement, scale-ranking agreement, primary
%   statistical contrasts, corrected resampled
%   t-tests, Holm correction, reporting criteria,
%   and descriptive behavioral summary tables.
%
%   Also verifies archive compatibility checks
%   and rejection of invalid configurations.
%
% OPTIONAL EXECUTION OPTIONS
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing the eight migrated
%       Layer 1 prediction archives.
%
%       Default: empty, in which case empirical
%       verification is not requested.
%
% REQUIREMENTS
%
%   Paper3_StatisticsLayer1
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
%   - Optional empirical verification does not
%     modify the original prediction archives.
%
% SEE ALSO
%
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

NK = 40;


X = (0.025:0.025:1)';


RegionCounts = [ ...
     68,126; ...
    114,172; ...
    216,274; ...
    446,504];


CorticalIndices = { ...
    [1:34,62:95]; ...
    [1:57,85:141]; ...
    [1:108,136:243]; ...
    [1:223,251:473]};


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

NumCurveChecks = 0;

NumAgreementChecks = 0;

NumRankingChecks = 0;

NumContrastChecks = 0;

NumInferentialChecks = 0;

NumReportingChecks = 0;

NumSCEffectChecks = 0;

NumSummaryChecks = 0;

NumPairingChecks = 0;

NumRejected = 0;

NumExpectedRejected = 0;

NumEmpiricalArchives = 0;

NumEmpiricalChecks = 0;


MaxAUCError = 0;

MaxCurveError = 0;

MaxAgreementError = 0;

MaxRankingError = 0;

MaxContrastError = 0;

MaxInferentialError = 0;

MaxHolmError = 0;

MaxSCEffectError = 0;

MaxSummaryError = 0;

MaxEmpiricalError = 0;


fprintf('\nLayer 1 statistical validation\n');

fprintf('==============================\n\n');


fprintf('Synthetic participants: %d\n',S);

fprintf('Outer partitions: %d\n',M);

fprintf('Inner folds: %d\n',J);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Atlas configurations: 8\n');

fprintf('Primary hypotheses: 28\n\n');



%% 2. Construct synthetic prediction archives



%% 2.1. Prediction partitions

% Use singleton families for this synthetic test.
% Family-aware partition validation has already
% been covered by the shared input validator.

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


    % Alternate between two realized partition
    % sizes to exercise the resampling correction.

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


Cfg.Tasks.Names = SessionNames;

Cfg.Tasks.NumRuns = [2,2];

Cfg.Tasks.NumTimePoints = [1194,1194];


Cfg.Data.TR = 0.72;

Cfg.Data.ScrubbingThreshold = 0.5;


Cfg.Prediction.NumOuterSplits = M;

Cfg.Prediction.NumInnerFolds = J;

Cfg.Prediction.LeftOutFraction = 0.2;

Cfg.Prediction.Lambda = PredOpts.Lambda;



%% 2.4. Construct shared prediction profiles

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
%   Adjacent contrast x Session x Direction
%
% Low-pass:
%   Contrast 1: reproducible positive effect
%   Contrast 2: significant but too small
%   Contrast 3: opposite effect directions
%
% High-pass:
%   Contrast 1: reproducible negative effect
%   Contrast 2: effect in REST1 only
%   Contrast 3: reproducible positive effect

AdjacentEffects = zeros(3,2,2);


AdjacentEffects(:,:,1) = [ ...
     0.040, 0.035; ...
     0.004, 0.005; ...
     0.030,-0.030];


AdjacentEffects(:,:,2) = [ ...
    -0.035,-0.030; ...
     0.030, 0.000; ...
     0.025, 0.025];


% Full-atlas effects:
%   Scale x Session x Direction

FullEffects = zeros(4,2,2);


FullEffects(:,:,1) = [ ...
     0.030, 0.035; ...
    -0.030,-0.025; ...
     0.003, 0.004; ...
     0.025,-0.025];


FullEffects(:,:,2) = [ ...
     0.000, 0.000; ...
     0.025, 0.000; ...
    -0.030,-0.035; ...
     0.030, 0.025];


% Centered split-specific variation ensures
% nonzero paired variance without changing the
% prescribed mean effect.

SplitVariation = randn(Stream,1,M);


SplitVariation = SplitVariation ...
    -mean(SplitVariation);


SplitVariation = SplitVariation/ ...
    std(SplitVariation,0,2);


SplitVariation = 0.001*SplitVariation;



%% 2.6. Generate all eight archives

Archives = cell(4,2);


for v = 1:2

    for sc = 1:4

        CurrentCfg = Cfg;


        R = RegionCounts(sc,v);


        K = max(round(X*R),1);


        CurrentCfg.Atlas.Scale = sc;

        CurrentCfg.Atlas.IsCortexOnly = v == 1;

        CurrentCfg.Atlas.NumRegions = R;


        CurrentCfg.Atlas.NumRegionsFull = ...
            RegionCounts(sc,2);


        if v == 1

            CurrentCfg.Atlas.RegionIndices = ...
                CorticalIndices{sc};

        else

            CurrentCfg.Atlas.RegionIndices = 1:R;
        end


        Y = Base;


        % Introduce configuration-dependent
        % variation for all descriptive factors.

        Y = Y+0.002*randn(Stream,Dimensions);


        for s = 1:2

            for d = 1:2

                Effect = sum( ...
                    AdjacentEffects(1:sc-1,s,d));


                if v == 2

                    Effect = Effect+ ...
                        FullEffects(sc,s,d);
                end


                Variation = ...
                    (sc-1+2*(v-1))*SplitVariation;


                Y(:,:,CognitionIndex,s,d) = ...
                    Base(:,:,CognitionIndex,s,d) ...
                    +Effect+Variation;
            end
        end


        Results = struct();


        Results.R2 = Y;


        % Deliberately different adjusted R2
        % values detect accidental use of R2_Cova.

        Results.R2_Cova = Y-0.15;


        Results.LambdaOpt = ...
            ones(size(Y))*PredOpts.Lambda(10);


        Results.KValues = K(:)';


        Results.TargetSpectralFractions = X(:)';


        Results.ActualSpectralFractions = ...
            K(:)'/R;


        Results.Scale = sc;

        Results.NumRegions = R;


        Results.FactorNames = FactorNames;


        Results.SubjectIndices = (1:S)';


        Results.Completed = true(NK,1);


        Archives{sc,v} = struct( ...
            'Results',Results, ...
            'PredOpts',PredOpts, ...
            'Cfg',CurrentCfg);
    end
end



%% 2.7. Execute production statistical routine

AnalysisTimer = tic;


Stats = Paper3_StatisticsLayer1( ...
    Archives,Alpha,MinAbsDeltaAUC);


fprintf('Synthetic statistical analysis: %.4f seconds\n\n', ...
    toc(AnalysisTimer));



%% 3. Test 1: Output structure and metadata

RequiredFields = { ...
    'Metadata', ...
    'ConfigurationNames', ...
    'VariantNames', ...
    'ScaleIndices', ...
    'NumRegions', ...
    'FactorNames', ...
    'SessionNames', ...
    'DirectionNames', ...
    'SubjectIndices', ...
    'NominalFractions', ...
    'ArchiveInfo', ...
    'AUC', ...
    'MeanAUC', ...
    'Curves', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'ScaleRankingRho', ...
    'ComparisonNames', ...
    'ContrastMetadata', ...
    'Tests', ...
    'CrossSessionFindings', ...
    'SCMeanEffect', ...
    'SCEffectSameSign', ...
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
    Stats.Metadata.Layer == 1; ...
    strcmp(Stats.Metadata.PredictionMetric,'R2'); ...
    strcmp(Stats.Metadata.PrimaryFactor,'Cognition'); ...
    Stats.Metadata.NumScientificContrasts == 7; ...
    Stats.Metadata.NumHypotheses == 28; ...
    Stats.Metadata.NumCrossSessionComparisons == 14; ...
    Stats.Metadata.PairingVerified; ...
    Stats.Metadata.FullAtlasIncludesBrainstem; ...
    isequal(Stats.NumRegions,RegionCounts); ...
    isequal(Stats.ScaleIndices,1:4); ...
    isequal(Stats.SubjectIndices,(1:S)'); ...
    isequal(Stats.NominalFractions,X); ...
    isequal(Stats.FactorNames,FactorNames); ...
    isequal(Stats.SessionNames,SessionNames); ...
    isequal(Stats.DirectionNames,DirectionNames); ...
    Stats.Alpha == Alpha; ...
    Stats.MinAbsDeltaAUC == MinAbsDeltaAUC; ...
    Stats.Tests.NumContrasts == 28; ...
    numel(Stats.CrossSessionFindings) == 14; ...
    height(Stats.ContrastMetadata) == 28; ...
    isequal(size(Stats.AUC),[M,4,2,2,4,2]); ...
    isequal(size(Stats.MeanAUC),[4,2,2,4,2]); ...
    isequal(size(Stats.Curves),[4,2]); ...
    isequal(size(Stats.CurveSpearman),[4,2,4,2]); ...
    isequal(size(Stats.CurvePearson),[4,2,4,2]); ...
    isequal(size(Stats.CurveMAD),[4,2,4,2]); ...
    isequal(size(Stats.CurveBias),[4,2,4,2]); ...
    isequal(size(Stats.ScaleRankingRho),[4,2,2]); ...
    isequal(size(Stats.SCMeanEffect),[4,2,4,2]); ...
    isequal(size(Stats.SCEffectSameSign),[4,2,4])];


assert(all(Checks), ...
    'Incorrect Layer 1 output metadata.');


NumMetadataChecks = NumMetadataChecks+numel(Checks);


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Metadata checks: %d\n',NumMetadataChecks);



%% 4. Test 2: Atlas configurations and support

for v = 1:2

    for sc = 1:4

        R = RegionCounts(sc,v);


        ExpectedK = max(round(X*R),1);


        C = Stats.Curves{sc,v};


        I = Stats.ArchiveInfo{sc,v};


        assert(I.Scale == sc);

        assert(I.IsCortexOnly == (v == 1));

        assert(I.NumRegions == R);

        assert(I.NumCutoffs == NK);


        assert(isequal(C.fraction,X));


        assert(isequal( ...
            double(C.KValues(:)),ExpectedK));


        assert(max(abs( ...
            C.realizedFraction(:)-ExpectedK/R)) ...
            <= Tolerance);


        assert(C.numRegions == R);


        assert(C.KValues(end) == R);


        assert(C.realizedFraction(end) == 1);


        NumSpectralChecks = NumSpectralChecks+10;
    end
end


Passed(2) = true;


fprintf('Test 2 passed: atlas configurations and support.\n');

fprintf('  Spectral metadata checks: %d\n', ...
    NumSpectralChecks);



%% 5. Test 3: Historical normalized AUC

ReferenceAUC = nan(M,4,2,2,4,2);


for v = 1:2

    for sc = 1:4

        Y = Archives{sc,v}.Results.R2;


        for b = 1:4

            for s = 1:2

                for d = 1:2

                    Current = double(Y(:,:,b,s,d));


                    A = trapz(X,Current,1)/ ...
                        (X(end)-X(1));


                    ReferenceAUC(:,b,s,d,sc,v) = A(:);
                end
            end
        end
    end
end


Error = abs(Stats.AUC-ReferenceAUC);


MaxAUCError = max(Error(:));


assert(MaxAUCError <= Tolerance);


ReferenceMeanAUC = reshape( ...
    mean(ReferenceAUC,1),4,2,2,4,2);


Error = abs(Stats.MeanAUC-ReferenceMeanAUC);


MaxAUCError = max(MaxAUCError,max(Error(:)));


assert(max(Error(:)) <= Tolerance);


NumAUCChecks = numel(ReferenceAUC)+ ...
    numel(ReferenceMeanAUC);


% Confirm that raw R2, rather than adjusted R2,
% was used in the statistical analysis.

Y = Archives{1,1}.Results.R2_Cova;


WrongAUC = trapz(X,Y(:,:,1,1,1),1)/ ...
    (X(end)-X(1));


assert(all(abs( ...
    Stats.AUC(:,1,1,1,1,1)-WrongAUC(:)) ...
    > 0.10));


Passed(3) = true;


fprintf('Test 3 passed: historical normalized AUC.\n');

fprintf('  AUC comparisons: %d\n',NumAUCChecks);

fprintf('  Maximum AUC error: %.12g\n',MaxAUCError);



%% 6. Test 4: Historical mean prediction curves

ReferenceCurves = cell(4,2);


for v = 1:2

    for sc = 1:4

        Y = Archives{sc,v}.Results.R2;


        Historical1 = reshape( ...
            mean(Y,2),NK,4,2,2);


        Historical2 = reshape( ...
            mean(double(Y),2,'omitnan'),NK,4,2,2);


        assert(isequal(Historical1,Historical2));


        Observed = Stats.Curves{sc,v}.meanR2;


        Error = max(abs( ...
            Observed(:)-Historical1(:)));


        assert(Error <= Tolerance);


        MaxCurveError = max(MaxCurveError,Error);


        NumCurveChecks = NumCurveChecks+ ...
            2*numel(Historical1);


        ReferenceCurves{sc,v} = Historical1;
    end
end


Passed(4) = true;


fprintf('Test 4 passed: historical mean curves.\n');

fprintf('  Mean-curve comparisons: %d\n',NumCurveChecks);

fprintf('  Maximum mean-curve error: %.12g\n', ...
    MaxCurveError);



%% 7. Test 5: Cross-session curve agreement

for v = 1:2

    for sc = 1:4

        Y = ReferenceCurves{sc,v};


        for b = 1:4

            for d = 1:2

                A = Y(:,b,1,d);

                B = Y(:,b,2,d);


                Expected = [ ...
                    corr(A,B,'Type','Spearman'), ...
                    corr(A,B,'Type','Pearson'), ...
                    mean(abs(B-A)), ...
                    mean(B-A)];


                Observed = [ ...
                    Stats.CurveSpearman(b,d,sc,v), ...
                    Stats.CurvePearson(b,d,sc,v), ...
                    Stats.CurveMAD(b,d,sc,v), ...
                    Stats.CurveBias(b,d,sc,v)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxAgreementError = max( ...
                    MaxAgreementError,Error);


                NumAgreementChecks = ...
                    NumAgreementChecks+4;
            end
        end
    end
end


Passed(5) = true;


fprintf('Test 5 passed: cross-session curve agreement.\n');

fprintf('  Agreement metric checks: %d\n', ...
    NumAgreementChecks);

fprintf('  Maximum agreement error: %.12g\n', ...
    MaxAgreementError);



%% 8. Test 6: Scale-ranking agreement

for v = 1:2

    for b = 1:4

        for d = 1:2

            A = reshape( ...
                ReferenceMeanAUC(b,1,d,:,v),[],1);


            B = reshape( ...
                ReferenceMeanAUC(b,2,d,:,v),[],1);


            Expected = corr(A,B,'Type','Spearman');


            Observed = Stats.ScaleRankingRho(b,d,v);


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxRankingError = max( ...
                MaxRankingError,Error);


            NumRankingChecks = NumRankingChecks+1;
        end
    end
end


Passed(6) = true;


fprintf('Test 6 passed: scale-ranking agreement.\n');

fprintf('  Ranking comparisons: %d\n',NumRankingChecks);

fprintf('  Maximum ranking error: %.12g\n', ...
    MaxRankingError);



%% 9. Test 7: Primary contrast construction

% Independently define the seven scientific
% comparisons, rather than deriving them from
% the production contrast metadata.

ExpectedScaleA = [1,2,3,1,2,3,4];

ExpectedScaleB = [2,3,4,1,2,3,4];


ExpectedVariantA = ones(1,7);

ExpectedVariantB = [1,1,1,2,2,2,2];


ExpectedNames = { ...
    'Cortex_Scale2_minus_Scale1'; ...
    'Cortex_Scale3_minus_Scale2'; ...
    'Cortex_Scale4_minus_Scale3'; ...
    'SubcortexEffect_Scale1'; ...
    'SubcortexEffect_Scale2'; ...
    'SubcortexEffect_Scale3'; ...
    'SubcortexEffect_Scale4'};


ExpectedDifferences = nan(M,28);


ExpectedMeanA = nan(28,1);

ExpectedMeanB = nan(28,1);


HypothesisMap = zeros(7,2,2);


T = Stats.ContrastMetadata;


for c = 1:7

    for s = 1:2

        for d = 1:2

            Row = find( ...
                T.ContrastIndex == c & ...
                T.SessionIndex == s & ...
                T.DirectionIndex == d);


            assert(isscalar(Row), ...
                'Missing or duplicated hypothesis.');


            HypothesisMap(c,s,d) = Row;


            assert(T.ScaleA(Row) == ExpectedScaleA(c));

            assert(T.ScaleB(Row) == ExpectedScaleB(c));


            assert(T.VariantA(Row) == ...
                ExpectedVariantA(c));


            assert(T.VariantB(Row) == ...
                ExpectedVariantB(c));


            assert(strcmp( ...
                T.Comparison(Row),ExpectedNames{c}));


            Result = Stats.Tests.Results(Row);


            assert(strcmp(Result.Session,SessionNames{s}));


            assert(strcmp( ...
                Result.Direction,DirectionNames{d}));


            assert(isequal(Result.X(:),X));


            A = ReferenceAUC( ...
                :,CognitionIndex,s,d, ...
                ExpectedScaleA(c),ExpectedVariantA(c));


            B = ReferenceAUC( ...
                :,CognitionIndex,s,d, ...
                ExpectedScaleB(c),ExpectedVariantB(c));


            ExpectedDifferences(:,Row) = B-A;


            ExpectedMeanA(Row) = mean(A);

            ExpectedMeanB(Row) = mean(B);


            C = Result.Statistics;


            Expected = [mean(A),mean(B),mean(B-A)];


            Observed = [ ...
                C.MeanA,C.MeanB,C.MeanDifference];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxContrastError = max( ...
                MaxContrastError,Error);


            NumContrastChecks = NumContrastChecks+12;
        end
    end
end


assert(numel(unique(HypothesisMap(:))) == 28);


assert(numel(unique({Stats.Tests.Results.Name})) == 28);


Passed(7) = true;


fprintf('Test 7 passed: primary contrast construction.\n');

fprintf('  Primary hypotheses: 28\n');

fprintf('  Contrast checks: %d\n',NumContrastChecks);

fprintf('  Maximum contrast error: %.12g\n', ...
    MaxContrastError);



%% 10. Test 8: Independent inferential statistics

assert(abs(Stats.CorrectionFactor- ...
    ExpectedCorrection) <= Tolerance);


assert(isequal( ...
    Stats.TestTrainRatio,NumTest./NumTrain));


ExpectedP = nan(28,1);

ExpectedDelta = nan(28,1);


DF = M-1;


CriticalT = tinv(1-Alpha/2,DF);


for h = 1:28

    D = ExpectedDifferences(:,h);


    Mu = sum(D)/M;


    SD = sqrt(sum((D-Mu).^2)/(M-1));


    SE = SD*sqrt(ExpectedCorrection);


    TStatistic = Mu/SE;


    % Independent two-sided Student t probability
    % computed using the incomplete beta function.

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


    % Scale the tolerance for large t-statistics.

    Error = max(abs(Observed-Expected));


    assert(all(abs(Observed-Expected) <= ...
        Tolerance*max(1,abs(Expected))));


    assert(abs(C.P-P) <= ProbabilityTolerance);


    MaxInferentialError = max( ...
        MaxInferentialError,Error);


    NumInferentialChecks = ...
        NumInferentialChecks+10;
end



%% 10.1. Independent Holm adjustment

[SortedP,Order] = sort(ExpectedP,'ascend');


ExpectedHolm = zeros(28,1);


% Explicit maximum over all preceding sorted
% hypotheses, independently of cummax.

for h = 1:28

    Candidates = zeros(h,1);


    for j = 1:h

        Candidates(j) = (28-j+1)*SortedP(j);
    end


    ExpectedHolm(Order(h)) = ...
        min(1,max(Candidates));
end


MaxHolmError = max(abs( ...
    Stats.Tests.PHolm(:)-ExpectedHolm));


assert(MaxHolmError <= ProbabilityTolerance);


assert(all(abs(Stats.Tests.P(:)-ExpectedP) ...
    <= ProbabilityTolerance));


assert(isequal( ...
    Stats.Tests.Significant(:),ExpectedHolm < Alpha));


NumInferentialChecks = NumInferentialChecks+ ...
    3*28+2;


Passed(8) = true;


fprintf('Test 8 passed: independent inferential statistics.\n');

fprintf('  Inferential checks: %d\n', ...
    NumInferentialChecks);

fprintf('  Realized correction: %.12g\n', ...
    ExpectedCorrection);

fprintf('  Nominal correction: %.12g\n',1/M+0.25);

fprintf('  Maximum inferential error: %.12g\n', ...
    MaxInferentialError);

fprintf('  Maximum Holm error: %.12g\n',MaxHolmError);



%% 11. Test 9: Cross-session reporting criteria

F = Stats.CrossSessionFindings;


ExpectedRetained = false(7,2);


ObservedRetained = false(7,2);


ExpectedReplicated = false(7,2);


for c = 1:7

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



%% 11.1. Verify prescribed scientific outcomes

PrescribedRetained = logical([ ...
    1,1; ...
    0,0; ...
    0,1; ...
    1,0; ...
    1,0; ...
    0,1; ...
    0,1]);


assert(isequal( ...
    ExpectedRetained,PrescribedRetained));


assert(isequal( ...
    ObservedRetained,PrescribedRetained));


% Significant but insufficiently large effects
% must not be retained.

assert(ExpectedReplicated(2,1));

assert(~ObservedRetained(2,1));


assert(ExpectedReplicated(6,1));

assert(~ObservedRetained(6,1));


NumReportingChecks = NumReportingChecks+6;



%% 11.2. Custom reporting threshold

StrictThreshold = 0.10;


StrictStats = Paper3_StatisticsLayer1( ...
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

fprintf('  Matched cross-session comparisons: 14\n');

fprintf('  Synthetic replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('  Synthetic retained comparisons: %d\n', ...
    nnz(ObservedRetained));



%% 12. Test 10: Descriptive full-atlas effects

for b = 1:4

    for d = 1:2

        for sc = 1:4

            Expected = zeros(2,1);


            for s = 1:2

                A = ReferenceAUC(:,b,s,d,sc,1);

                B = ReferenceAUC(:,b,s,d,sc,2);


                Expected(s) = mean(B-A);


                Observed = Stats.SCMeanEffect(b,d,sc,s);


                Error = CompareNumeric( ...
                    Observed,Expected(s),Tolerance);


                MaxSCEffectError = max( ...
                    MaxSCEffectError,Error);


                NumSCEffectChecks = NumSCEffectChecks+1;
            end


            ExpectedSameSign = ...
                all(Expected > 0) || all(Expected < 0);


            assert(Stats.SCEffectSameSign(b,d,sc) == ...
                ExpectedSameSign);


            NumSCEffectChecks = NumSCEffectChecks+1;
        end
    end
end


Passed(10) = true;


fprintf('Test 10 passed: descriptive full-atlas effects.\n');

fprintf('  Full-atlas effect checks: %d\n', ...
    NumSCEffectChecks);

fprintf('  Maximum effect error: %.12g\n', ...
    MaxSCEffectError);



%% 13. Test 11: Behavioral summary tables

Cog = Stats.Summary.BehaviorCognition;

PS = Stats.Summary.BehaviorProcessingSpeed;

Repro = Stats.Summary.CrossSession;


assert(height(Cog) == 32);

assert(height(PS) == 32);

assert(height(Repro) == 16);


NumSummaryChecks = 3;


for v = 1:2

    for sc = 1:4

        Y = ReferenceCurves{sc,v};


        R = RegionCounts(sc,v);


        K = max(round(X*R),1);


        Variant = Stats.VariantNames{v};


        for d = 1:2

            for s = 1:2


                %% 13.1. Cognition summary

                Row = find( ...
                    Cog.Scale == sc & ...
                    strcmp(Cog.Subcortex,Variant) & ...
                    Cog.Session == s & ...
                    Cog.Direction == d);


                assert(isscalar(Row));


                Curve = Y(:,CognitionIndex,s,d);


                [Peak,Index] = max(Curve);


                Expected = [ ...
                    ReferenceMeanAUC( ...
                        CognitionIndex,s,d,sc,v), ...
                    Peak,K(Index),K(Index)/R,X(Index)];


                Observed = [ ...
                    Cog.AUC(Row), ...
                    Cog.MaxR2(Row), ...
                    Cog.KAtMax(Row), ...
                    Cog.FractionAtMax(Row), ...
                    Cog.NominalFractionAtMax(Row)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxSummaryError = max( ...
                    MaxSummaryError,Error);


                NumSummaryChecks = NumSummaryChecks+6;



                %% 13.2. Processing Speed summary

                Row = find( ...
                    PS.Scale == sc & ...
                    strcmp(PS.Subcortex,Variant) & ...
                    PS.Session == s & ...
                    PS.Direction == d);


                assert(isscalar(Row));


                Curve = Y(:,ProcessingSpeedIndex,s,d);


                [Peak,Index] = max(Curve);


                Positive = sum(Curve > 0);


                Expected = [ ...
                    Peak,K(Index),K(Index)/R,X(Index), ...
                    Positive,Positive/NK];


                Observed = [ ...
                    PS.MaxR2(Row), ...
                    PS.KAtMax(Row), ...
                    PS.FractionAtMax(Row), ...
                    PS.NominalFractionAtMax(Row), ...
                    PS.NumPositive(Row), ...
                    PS.FracPositive(Row)];


                Error = CompareNumeric( ...
                    Observed,Expected,Tolerance);


                MaxSummaryError = max( ...
                    MaxSummaryError,Error);


                NumSummaryChecks = NumSummaryChecks+7;
            end



            %% 13.3. Cross-session summary

            Row = find( ...
                Repro.Scale == sc & ...
                strcmp(Repro.Subcortex,Variant) & ...
                Repro.Direction == d);


            assert(isscalar(Row));


            A = Y(:,CognitionIndex,1,d);

            B = Y(:,CognitionIndex,2,d);


            Expected = [ ...
                corr(A,B,'Type','Spearman'), ...
                mean(abs(B-A)), ...
                mean(B-A),NK,NK];


            Observed = [ ...
                Repro.Spearman(Row), ...
                Repro.MAD(Row), ...
                Repro.Bias(Row), ...
                Repro.NumValidSpans(Row), ...
                Repro.NumSpans(Row)];


            Error = CompareNumeric( ...
                Observed,Expected,Tolerance);


            MaxSummaryError = max( ...
                MaxSummaryError,Error);


            NumSummaryChecks = NumSummaryChecks+6;
        end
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



%% 14. Test 12: Factor ordering and pairing



%% 14.1. Consistent permutation of behavioral factors

Order = [4,3,1,2];


Permuted = Archives;


for v = 1:2

    for sc = 1:4

        R = Permuted{sc,v}.Results;


        R.FactorNames = R.FactorNames(Order);


        R.R2 = R.R2(:,:,Order,:,:);

        R.R2_Cova = R.R2_Cova(:,:,Order,:,:);

        R.LambdaOpt = R.LambdaOpt(:,:,Order,:,:);


        Permuted{sc,v}.Results = R;
    end
end


PermutedStats = Paper3_StatisticsLayer1( ...
    Permuted,Alpha,MinAbsDeltaAUC);


assert(isequal( ...
    PermutedStats.FactorNames,FactorNames(Order)));


assert(isequal( ...
    PermutedStats.AUC,Stats.AUC(:,Order,:,:,:,:)));


assert(isequal( ...
    PermutedStats.MeanAUC,Stats.MeanAUC(Order,:,:,:,:)));


assert(isequal( ...
    PermutedStats.Tests.P,Stats.Tests.P));


assert(isequal( ...
    PermutedStats.Tests.PHolm,Stats.Tests.PHolm));


assert(isequaln( ...
    PermutedStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings));


assert(isequaln( ...
    PermutedStats.Summary,Stats.Summary));


NumPairingChecks = NumPairingChecks+7;



%% 14.2. Verify all archive pairings

for v = 1:2

    for sc = 1:4

        I = Paper3_ValidateStatisticalInputs( ...
            Archives{1,1},Archives{sc,v});


        assert(I.PairingVerified);


        assert(isequal(I.NumTrain,NumTrain));

        assert(isequal(I.NumTest,NumTest));


        assert(abs(I.Correction-ExpectedCorrection) ...
            <= Tolerance);


        NumPairingChecks = NumPairingChecks+4;
    end
end


Passed(12) = true;


fprintf('Test 12 passed: factor ordering and pairing.\n');

fprintf('  Pairing and ordering checks: %d\n', ...
    NumPairingChecks);



%% 15. Test 13: Invalid archive rejection

Cases = cell(0,3);



%% 15.1. Invalid top-level inputs

Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives(:,1)), ...
    'Missing full-atlas configurations', ...
    '4-by-2'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives'), ...
    'Transposed archive array', ...
    '4-by-2'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(struct()), ...
    'Noncell archive input', ...
    '4-by-2'};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives,0), ...
    'Invalid Alpha: zero', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives,1), ...
    'Invalid Alpha: one', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives,NaN), ...
    'Invalid Alpha: NaN', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives,Alpha,-0.01), ...
    'Negative magnitude threshold', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Archives,Alpha,Inf), ...
    'Nonfinite magnitude threshold', ...
    ''};



%% 15.2. Missing and misplaced configurations

Bad = Archives;

Bad{4,2} = [];


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Missing archive', ...
    ''};


Bad = Archives;

Bad([2,3],1) = Bad([3,2],1);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Swapped atlas scales', ...
    'Incorrect atlas scale'};


Bad = Archives;

Bad{2,2} = Bad{2,1};


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Duplicated cortical archive', ...
    'Incorrect atlas coverage'};


Bad = Archives;

Bad{4,2} = rmfield(Bad{4,2},'PredOpts');


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Missing prediction options', ...
    ''};



%% 15.3. Participant and prediction incompatibility

Bad = Archives;

Bad{4,2}.Results.SubjectIndices([1,2]) = ...
    Bad{4,2}.Results.SubjectIndices([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Inconsistent participant ordering', ...
    ''};


Bad = Archives;

Bad{4,2}.Results.FactorNames([1,2]) = ...
    Bad{4,2}.Results.FactorNames([2,1]);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Inconsistent factor ordering', ...
    ''};


Bad = Archives;

Bad{4,2}.PredOpts.Covariate_REST1(1) = ...
    Bad{4,2}.PredOpts.Covariate_REST1(1)+0.01;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Inconsistent motion covariate', ...
    ''};


Bad = Archives;

Bad{4,2}.PredOpts.IncludeIntercept = true;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Inconsistent intercept convention', ...
    ''};


Bad = Archives;


% Exchange two complete outer partitions,
% including their corresponding inner folds.

Fields = {'tt','leftout','train','test'};


for f = 1:numel(Fields)

    Name = Fields{f};


    Current = Bad{4,2}.PredOpts.Splits.(Name);


    Current([1,2]) = Current([2,1]);


    Bad{4,2}.PredOpts.Splits.(Name) = Current;
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Inconsistent outer partition ordering', ...
    ''};



%% 15.4. Invalid spectral support

Bad = Archives;

Bad{4,2}.Results.TargetSpectralFractions(1) = 0.02;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Incorrect nominal spectral grid', ...
    'Incorrect nominal spectral fraction grid'};


Bad = Archives;

Bad{4,2}.Results.KValues(1) = ...
    Bad{4,2}.Results.KValues(1)+1;


Bad{4,2}.Results.ActualSpectralFractions = ...
    Bad{4,2}.Results.KValues/RegionCounts(4,2);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Incorrect rounded cutoff', ...
    'Incorrect rounded spectral cutoffs'};


Bad = Archives;

Bad{4,2}.Results.ActualSpectralFractions(1) = ...
    Bad{4,2}.Results.ActualSpectralFractions(1)+0.001;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Incorrect realized spectral fraction', ...
    ''};



%% 15.5. Invalid prediction results

Bad = Archives;

Bad{4,2}.Results.Completed(end) = false;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Incomplete prediction archive', ...
    ''};


Bad = Archives;

Bad{4,2}.Results.R2(1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Nonfinite raw prediction value', ...
    'Nonfinite R2'};


Bad = Archives;

Bad{4,2}.Results.R2(1) = Inf;


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Infinite raw prediction value', ...
    ''};


Bad = Archives;

Bad{4,2}.Results.R2 = single( ...
    Bad{4,2}.Results.R2);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Unexpected prediction precision', ...
    'Expected double-precision Layer 1 R2'};


Bad = Archives;

Bad{4,2}.Results.R2 = ...
    Bad{4,2}.Results.R2(:,1:end-1,:,:,:);


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Incorrect prediction dimensions', ...
    ''};



%% 15.6. Missing Processing Speed factor

Bad = Archives;


for v = 1:2

    for sc = 1:4

        Bad{sc,v}.Results.FactorNames{3} = ...
            'OtherFactor';
    end
end


Cases(end+1,:) = { ...
    @() Paper3_StatisticsLayer1(Bad), ...
    'Missing Processing Speed factor', ...
    'Processing Speed factor not uniquely identified'};



%% 15.7. Execute invalid input tests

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


    EmpiricalArchives = cell(4,2);


    for v = 1:2

        for sc = 1:4

            if v == 1

                FileName = sprintf( ...
                    'Paper3_Scale%d.mat',sc);

            else

                FileName = sprintf( ...
                    'Paper3_Scale%d_WithSC.mat',sc);
            end


            FilePath = fullfile(DataDir,FileName);


            assert(isfile(FilePath), ...
                'Missing empirical archive: %s',FilePath);


            EmpiricalArchives{sc,v} = load( ...
                FilePath,'Results','PredOpts','Cfg');


            NumEmpiricalArchives = ...
                NumEmpiricalArchives+1;
        end
    end


    EmpiricalStats = Paper3_StatisticsLayer1( ...
        EmpiricalArchives,Alpha,MinAbsDeltaAUC);


    [NumEmpiricalChecks,MaxEmpiricalError] = ...
        CheckEmpiricalExpressions( ...
            EmpiricalArchives,EmpiricalStats,Tolerance);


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


    fprintf('  Empirical resampling correction: %.12g\n', ...
        EmpiricalStats.CorrectionFactor);


    fprintf('  Empirical main-text findings: %d\n', ...
        nnz([EmpiricalStats.CrossSessionFindings. ...
            RetainInMainText]));


    fprintf('\nEmpirical cross-session findings:\n');


    disp(struct2table( ...
        EmpiricalStats.CrossSessionFindings));
end



%% 17. Global validation summary

assert(all(Passed | Skipped), ...
    'One or more Layer 1 statistical tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d executed\n', ...
    nnz(Passed),NumTests-nnz(Skipped));


fprintf('Tests skipped: %d\n',nnz(Skipped));


fprintf('Metadata checks: %d\n',NumMetadataChecks);

fprintf('Spectral metadata checks: %d\n',NumSpectralChecks);

fprintf('AUC comparisons: %d\n',NumAUCChecks);

fprintf('Mean-curve comparisons: %d\n',NumCurveChecks);

fprintf('Curve agreement checks: %d\n',NumAgreementChecks);

fprintf('Scale-ranking checks: %d\n',NumRankingChecks);

fprintf('Contrast checks: %d\n',NumContrastChecks);

fprintf('Inferential checks: %d\n',NumInferentialChecks);

fprintf('Reporting checks: %d\n',NumReportingChecks);

fprintf('Full-atlas effect checks: %d\n',NumSCEffectChecks);

fprintf('Summary checks: %d\n',NumSummaryChecks);

fprintf('Pairing and ordering checks: %d\n',NumPairingChecks);


fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);


fprintf('Empirical archives: %d\n',NumEmpiricalArchives);

fprintf('Empirical comparisons: %d\n',NumEmpiricalChecks);


fprintf('\nMaximum numerical errors\n');

fprintf('  Normalized AUC: %.12g\n',MaxAUCError);

fprintf('  Mean curves: %.12g\n',MaxCurveError);

fprintf('  Curve agreement: %.12g\n',MaxAgreementError);

fprintf('  Scale ranking: %.12g\n',MaxRankingError);

fprintf('  Contrast estimates: %.12g\n',MaxContrastError);

fprintf('  Inferential statistics: %.12g\n', ...
    MaxInferentialError);

fprintf('  Holm correction: %.12g\n',MaxHolmError);

fprintf('  Full-atlas effects: %.12g\n',MaxSCEffectError);

fprintf('  Behavioral summaries: %.12g\n',MaxSummaryError);


if Passed(14)

    fprintf('  Empirical expressions: %.12g\n', ...
        MaxEmpiricalError);
end


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll executed Layer 1 statistical tests passed.\n');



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



function [NumChecks,MaxError] = ...
    CheckEmpiricalExpressions(Archives,Stats,Tolerance)
% Compare migrated empirical statistics against
% direct historical-style numerical expressions.



    NumChecks = 0;

    MaxError = 0;


    X = (0.025:0.025:1)';


    M = Stats.Tests.NumSplits;


    AUC = nan(M,4,2,2,4,2);



    %% 1. AUC, mean curves and curve agreement

    for v = 1:2

        for sc = 1:4

            Y = Archives{sc,v}.Results.R2;


            MeanCurve = reshape( ...
                mean(double(Y),2,'omitnan'),40,4,2,2);


            Error = CompareNumeric( ...
                Stats.Curves{sc,v}.meanR2, ...
                MeanCurve,Tolerance);


            MaxError = max(MaxError,Error);


            NumChecks = NumChecks+numel(MeanCurve);


            for b = 1:4

                for d = 1:2

                    for s = 1:2

                        Current = double(Y(:,:,b,s,d));


                        Expected = trapz(X,Current,1)/ ...
                            (X(end)-X(1));


                        Expected = Expected(:);


                        AUC(:,b,s,d,sc,v) = Expected;


                        Observed = ...
                            Stats.AUC(:,b,s,d,sc,v);


                        Error = CompareNumeric( ...
                            Observed,Expected,Tolerance);


                        MaxError = max(MaxError,Error);


                        NumChecks = NumChecks+M;
                    end


                    A = MeanCurve(:,b,1,d);

                    B = MeanCurve(:,b,2,d);


                    Expected = [ ...
                        corr(A,B,'Type','Spearman'), ...
                        corr(A,B,'Type','Pearson'), ...
                        mean(abs(B-A)), ...
                        mean(B-A)];


                    Observed = [ ...
                        Stats.CurveSpearman(b,d,sc,v), ...
                        Stats.CurvePearson(b,d,sc,v), ...
                        Stats.CurveMAD(b,d,sc,v), ...
                        Stats.CurveBias(b,d,sc,v)];


                    Error = CompareNumeric( ...
                        Observed,Expected,Tolerance);


                    MaxError = max(MaxError,Error);


                    NumChecks = NumChecks+4;
                end
            end
        end
    end



    %% 2. Mean AUC and full-atlas effects

    MeanAUC = reshape(mean(AUC,1),4,2,2,4,2);


    Error = CompareNumeric( ...
        Stats.MeanAUC,MeanAUC,Tolerance);


    MaxError = max(MaxError,Error);


    NumChecks = NumChecks+numel(MeanAUC);


    for b = 1:4

        for d = 1:2

            for sc = 1:4

                for s = 1:2

                    Expected = mean( ...
                        AUC(:,b,s,d,sc,2) ...
                        -AUC(:,b,s,d,sc,1));


                    Error = CompareNumeric( ...
                        Stats.SCMeanEffect(b,d,sc,s), ...
                        Expected,Tolerance);


                    MaxError = max(MaxError,Error);


                    NumChecks = NumChecks+1;
                end
            end
        end
    end



    %% 3. Scale-ranking agreement

    for v = 1:2

        for b = 1:4

            for d = 1:2

                A = reshape(MeanAUC(b,1,d,:,v),[],1);

                B = reshape(MeanAUC(b,2,d,:,v),[],1);


                Expected = corr(A,B,'Type','Spearman');


                Error = CompareNumeric( ...
                    Stats.ScaleRankingRho(b,d,v), ...
                    Expected,Tolerance);


                MaxError = max(MaxError,Error);


                NumChecks = NumChecks+1;
            end
        end
    end



    %% 4. Primary paired effect estimates

    CognitionIndex = find(strcmp( ...
        Stats.FactorNames,'Cognition'));


    T = Stats.ContrastMetadata;


    for h = 1:height(T)

        A = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.ScaleA(h),T.VariantA(h));


        B = AUC(:,CognitionIndex, ...
            T.SessionIndex(h),T.DirectionIndex(h), ...
            T.ScaleB(h),T.VariantB(h));


        Expected = mean(B-A);


        Observed = ...
            Stats.Tests.Results(h).Statistics.MeanDifference;


        Error = CompareNumeric( ...
            Observed,Expected,Tolerance);


        MaxError = max(MaxError,Error);


        NumChecks = NumChecks+1;
    end

end