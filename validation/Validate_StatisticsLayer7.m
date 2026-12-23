% VALIDATE_STATISTICSLAYER7
%
% Description:
%   Validate the statistical analysis of Layer 7 of Paper 3,
%   concerning the influence of output feature representations
%   on behavioral prediction.
%
%   The validation independently reconstructs normalized AUCs,
%   matched-support FC references, paired contrasts, corrected
%   resampled inference, Holm correction, cross-session
%   reporting and descriptive behavioral summaries.
%
%   Particular attention is given to:
%       - Structural missingness of joint features.
%       - Full versus restricted spectral integration support.
%       - Joint-feature reference identities.
%       - Historical Pearson-versus-cosine comparisons.
%       - Native and double-precision integration conventions.
%
% Usage:
%   Validate_StatisticsLayer7
%
% Optional empirical verification:
%   ValidationOpts.EmpiricalDataDir = '/path/to/results';
%   Validate_StatisticsLayer7
%
%   The empirical directory must contain Paper3_Layer7.mat.
%
% Dependencies:
%   Paper3_StatisticsLayer7
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
% Notes:
%   Synthetic validation does not require empirical data.
%   The optional empirical test is not counted among the
%   mandatory validation tests.



%% 1. Initialization

clearvars -except ValidationOpts;

clc;

TotalTimer = tic;

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(Root,'src')));


if ~exist('ValidationOpts','var')

    ValidationOpts = struct();
end

if ~isfield(ValidationOpts,'EmpiricalDataDir')

    ValidationOpts.EmpiricalDataDir = '';
end


Stream = RandStream('mt19937ar','Seed',271828);

Tol = 1e-12;

TolInference = 1e-10;

TolSingle = 1e-7;

Alpha = 0.05;

MinAbsDeltaAUC = 0.01;


TestNames = { ...
    'Output structure and metadata'; ...
    'Canonical feature identification'; ...
    'Atlas and spectral support'; ...
    'Structural missingness'; ...
    'Independent normalized AUC'; ...
    'Historical integration conventions'; ...
    'Full and restricted FC references'; ...
    'Mean prediction curves'; ...
    'Cross-session curve agreement'; ...
    'Direction-specific paired contrasts'; ...
    'Joint-feature paired contrasts'; ...
    'Joint-reference algebraic identities'; ...
    'Independent inference and Holm correction'; ...
    'Realized resampling correction'; ...
    'Cross-session reporting'; ...
    'Descriptive kernel differences'; ...
    'Historical behavioral summaries'; ...
    'Configuration and factor ordering invariance'; ...
    'Native and double prediction precision'; ...
    'Invalid inputs and archive validation'; ...
    'Optional empirical verification'};


Passed = false(21,1);

Executed = false(21,1);

NumChecks = zeros(21,1);

MaxError = zeros(21,1);



%% 2. Synthetic validation dimensions

S = 60;

M = 100;

J = 3;

R = 216;

K = [5:2:215,216]';

X = K/R;

NK = numel(K);

Restricted = 1:NK-1;

XR = X(Restricted);


NumFactors = 4;

NumSessions = 2;

NumDirections = 2;

NumFeatures = 13;


FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};

SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};

Cog = 2;

PS = 3;


FeatureLabels = { ...
    'FC', ...
    'Cov_off', ...
    'Cov_full', ...
    'Variance_Pearson', ...
    'Variance_Cosine', ...
    'Energy_Pearson', ...
    'Energy_Cosine', ...
    'LogSDI_Pearson', ...
    'LogSDI_Cosine', ...
    'CrossRegional_Pearson', ...
    'CrossRegional_Cosine', ...
    'CrossOff', ...
    'CrossFull'};


IsJoint = [false(1,7),true(1,6)];

IsCosine = false(1,13);

IsCosine([5,7,9,11]) = true;


NumEdges = R*(R-1)/2;

FeatureDimension = [ ...
    NumEdges, ...
    NumEdges, ...
    NumEdges+R, ...
    repmat(R,1,8), ...
    R*(R-1), ...
    R^2];


KernelPairs = [4,5;6,7;8,9;10,11];

SubjectIndices = (1:S)';

RegionIndices = [1:108,136:243];

Lambda = logspace(-4,4,25);


Support = false(NK,2,13);

Support(:,:,1:7) = true;

Support(Restricted,1,8:13) = true;


fprintf('\nLayer 7 statistical validation\n');

fprintf('Participants: %d\n',S);

fprintf('Outer partitions: %d\n',M);

fprintf('Inner folds: %d\n',J);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Restricted spectral cutoffs: %d\n',NK-1);

fprintf('Feature configurations: %d\n',NumFeatures);

fprintf('Direction-specific features: 7\n');

fprintf('Joint features: 6\n');

fprintf('Primary hypotheses: 48\n\n');



%% 3. Synthetic prediction partitions


%% 3.1. Outer and inner partitions

Splits = struct();

Splits.tt = cell(1,M);

Splits.leftout = cell(1,M);

Splits.train = cell(1,M);

Splits.test = cell(1,M);


NumTrain = zeros(M,1);

NumTest = zeros(M,1);


for m = 1:M

    NumTest(m) = 11+mod(m,2);

    NumTrain(m) = S-NumTest(m);


    Order = randperm(Stream,S);

    OuterTest = sort(Order(1:NumTest(m)));

    OuterTrain = sort(Order(NumTest(m)+1:end));


    Splits.tt{m} = OuterTrain;

    Splits.leftout{m} = OuterTest;


    Splits.train{m} = cell(1,J);

    Splits.test{m} = cell(1,J);


    InnerOrder = OuterTrain( ...
        randperm(Stream,NumTrain(m)));


    for j = 1:J

        InnerTest = sort(InnerOrder(j:J:end));

        InnerTrain = setdiff(OuterTrain,InnerTest);


        Splits.train{m}{j} = InnerTrain;

        Splits.test{m}{j} = InnerTest;
    end
end


%% 3.2. Prediction options

PredOpts = struct();

PredOpts.NumOuterSplits = M;

PredOpts.NumInnerFolds = J;

PredOpts.LeftOutFraction = 0.2;

PredOpts.Lambda = Lambda;

PredOpts.FamilyKernel = eye(S);

PredOpts.IncludeIntercept = false;

PredOpts.Covariate_REST1 = ...
    0.1+0.05*rand(Stream,S,1);

PredOpts.Covariate_REST2 = ...
    0.1+0.05*rand(Stream,S,1);

PredOpts.Splits = Splits;


%% 3.3. Configuration

Cfg = struct();

Cfg.Atlas = struct();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.NumRegions = R;

Cfg.Atlas.RegionIndices = RegionIndices;


Cfg.Tasks = struct();

Cfg.Tasks.Names = SessionNames;

Cfg.Tasks.NumRuns = [2,2];

Cfg.Tasks.NumTimePoints = [1194,1194];


Cfg.Data = struct();

Cfg.Data.TR = 0.72;

Cfg.Data.ScrubbingThreshold = 0.5;


Cfg.Prediction = struct();

Cfg.Prediction.NumOuterSplits = M;

Cfg.Prediction.NumInnerFolds = J;

Cfg.Prediction.LeftOutFraction = 0.2;

Cfg.Prediction.Lambda = Lambda;



%% 4. Construct synthetic prediction arrays


%% 4.1. Reference FC curves

Y = nan(NK,M,4,2,2,13);


for b = 1:4

    for s = 1:2

        for d = 1:2

            SplitNoise = ...
                0.015*randn(Stream,1,M);

            SpectralNoise = ...
                0.003*randn(Stream,NK,M);


            Curve = 0.025+ ...
                0.01*b+ ...
                0.004*(s-1)+ ...
                0.015*(d-1)+ ...
                0.04*sin(pi*X);


            if b == PS

                Curve = ...
                    0.04*cos(pi*X)-0.01;
            end


            Current = ...
                Curve+SplitNoise+SpectralNoise;


            % Deliberately accentuate the terminal cutoff.
            % This makes full and restricted FC integration
            % numerically distinguishable.

            Current(end,:) = Current(end,:)+ ...
                0.6*(-1)^(d+1);


            Y(:,:,b,s,d,1) = Current;
        end
    end
end


%% 4.2. Prescribed direction-specific effects

% Dimensions:
%   [Feature alternative, Session, Direction].
%
% Effects include:
%   - Replicated positive and negative effects.
%   - Replicated but practically small effects.
%   - Opposite effects across sessions.
%   - Exact and near equivalence.

Effects = zeros(6,2,2);


Effects(:,:,1) = [ ...
     0.025, 0.030; ...
    -0.025,-0.030; ...
     0.004, 0.005; ...
     0.025,-0.025; ...
     0.000, 0.000; ...
     1e-9,  1e-9];


Effects(:,:,2) = [ ...
    -0.030,-0.025; ...
     0.025, 0.030; ...
     0.005, 0.004; ...
    -0.025, 0.025; ...
     0.000, 0.000; ...
     1e-9,  1e-9];


for f = 2:7

    for b = 1:4

        for s = 1:2

            for d = 1:2

                Base = Y(:,:,b,s,d,1);


                if b == Cog

                    Effect = Effects(f-1,s,d);

                else

                    Effect = ...
                        0.002*(f-4)+ ...
                        0.001*(b-2)- ...
                        0.002*(d-1);
                end


                if b == Cog && f == 6

                    Current = Base;

                elseif b == Cog && f == 7

                    Current = Base+Effect;

                else

                    Noise = randn(Stream,1,M);

                    Noise = Noise-mean(Noise);

                    Noise = ...
                        0.001*Noise/std(Noise,0);


                    Shape = ...
                        0.003*sin(f*pi*X);

                    Shape = Shape- ...
                        IndependentAUC(X,Shape);


                    Current = ...
                        Base+Effect+Noise+Shape;
                end


                Y(:,:,b,s,d,f) = Current;
            end
        end
    end
end


%% 4.3. Prescribed joint-feature effects

% Joint representations have no intrinsic low/high
% direction. Construct them relative to restricted
% low-pass FC, then independently compare them
% against both restricted FC references.

JointEffects = [ ...
     0.035, 0.030; ...
     0.005, 0.006; ...
    -0.025,-0.030; ...
     0.025,-0.025; ...
     0.000, 0.000; ...
     1e-9,  1e-9];


for f = 8:13

    for b = 1:4

        for s = 1:2

            Base = ...
                Y(Restricted,:,b,s,1,1);


            if b == Cog

                Effect = JointEffects(f-7,s);

            else

                Effect = ...
                    0.003*(f-10)+ ...
                    0.002*(b-2);
            end


            if b == Cog && f == 12

                Current = Base;

            elseif b == Cog && f == 13

                Current = Base+Effect;

            else

                Noise = randn(Stream,1,M);

                Noise = Noise-mean(Noise);

                Noise = ...
                    0.001*Noise/std(Noise,0);


                Shape = ...
                    0.004*cos(f*pi*XR);

                Shape = Shape- ...
                    IndependentAUC(XR,Shape);


                Current = ...
                    Base+Effect+Noise+Shape;
            end


            Y(Restricted,:,b,s,1,f) = Current;
        end
    end
end


%% 4.4. Assemble prediction archive

Archive = struct();

Archive.PredOpts = PredOpts;

Archive.Cfg = Cfg;


F = struct();

F.Layer = '7';

F.R2 = Y;

F.R2_Cova = Y-0.15;

F.LambdaOpt = ...
    nan(size(Y));

F.LambdaOpt(isfinite(Y)) = Lambda(10);


F.KValues = K(:)';

F.ActualSpectralFractions = X(:)';

F.Scale = 3;

F.NumRegions = R;

F.FactorNames = FactorNames;

F.SubjectIndices = SubjectIndices;

F.Completed = true(NK,1);


F.FeatureLabels = FeatureLabels;

F.FeatureDimension = FeatureDimension;

F.FeatureIsJoint = IsJoint;

F.FeatureIsCosine = IsCosine;

F.DirectionLabels = DirectionNames;

F.JointDirectionIndex = 1;


Archive.Results = F;



%% 5. Initial statistical analysis

AnalysisTimer = tic;


Stats = Paper3_StatisticsLayer7( ...
    Archive,Alpha,MinAbsDeltaAUC);


InitialAnalysisTime = toc(AnalysisTimer);


fprintf('Initial statistical analysis: %.4f seconds\n\n', ...
    InitialAnalysisTime);



%% 6. Test 1: Output structure and metadata

t = 1;

Executed(t) = true;


RequiredFields = { ...
    'Metadata', ...
    'FeatureLabels', ...
    'FeatureDimension', ...
    'FeatureIsJoint', ...
    'FeatureIsCosine', ...
    'ConfigurationMetadata', ...
    'ReferenceIndex', ...
    'DirectionSpecificIndices', ...
    'JointFeatureIndices', ...
    'JointDirectionIndex', ...
    'ContrastIndices', ...
    'KernelPairs', ...
    'NumRegions', ...
    'FactorNames', ...
    'SessionNames', ...
    'DirectionNames', ...
    'SubjectIndices', ...
    'KValues', ...
    'SpectralFractions', ...
    'SpectralSupport', ...
    'ValidSupport', ...
    'FeatureNumCutoffs', ...
    'FeatureDirectionValid', ...
    'StructuralMissingness', ...
    'ArchiveInfo', ...
    'AUC', ...
    'MeanAUC', ...
    'MeanCurves', ...
    'ReferenceAUCFull', ...
    'ReferenceAUCRestricted', ...
    'MeanReferenceAUCFull', ...
    'MeanReferenceAUCRestricted', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'ComparisonNames', ...
    'ContrastMetadata', ...
    'ContrastDifferences', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2', ...
    'ContrastSameSign', ...
    'Tests', ...
    'CrossSessionFindings', ...
    'KernelAUCDifferences', ...
    'MeanKernelAUCDifferences', ...
    'KernelDifferences', ...
    'AUCMeans', ...
    'CurveConsistency', ...
    'Summary', ...
    'Resampling', ...
    'TestTrainRatio', ...
    'CorrectionFactor', ...
    'Alpha', ...
    'MinAbsDeltaAUC', ...
    'Notes'};


assert(all(isfield(Stats,RequiredFields)));


Metadata = Stats.Metadata;


assert(Metadata.Layer == 7);

assert(Metadata.NumConfigurations == 13);

assert(Metadata.NumDirectionSpecificConfigurations == 7);

assert(Metadata.NumJointConfigurations == 6);

assert(Metadata.NumScientificContrasts == 12);

assert(Metadata.NumHypotheses == 48);

assert(Metadata.NumCrossSessionComparisons == 24);

assert(Metadata.NumKernelPairs == 4);

assert(Metadata.NumDescriptiveKernelComparisons == 12);

assert(Metadata.AtlasScale == 3);

assert(Metadata.IsCortexOnly);

assert(Metadata.StructuralMissingnessVerified);

assert(Metadata.SingleArchive);

assert(strcmp(Metadata.PrimaryFactor,'Cognition'));

assert(strcmp(Metadata.ReferenceFeature,'FC'));

assert(strcmp(Metadata.PredictionMetric,'R2'));

assert(strcmp(Metadata.PredictionIntegrationPrecision, ...
    'double'));

assert(strcmp(Metadata.ContrastPrecision,'double'));

assert(strcmp(Metadata.SummaryPrecision,'double'));


assert(isequal(size(Stats.AUC),[M,4,2,2,13]));

assert(isequal(size(Stats.MeanAUC),[4,2,2,13]));

assert(isequal(size(Stats.MeanCurves),[NK,4,2,2,13]));

assert(isequal(size(Stats.ValidSupport),[NK,2,13]));

assert(isequal(size(Stats.ReferenceAUCFull),[M,4,2,2]));

assert(isequal(size(Stats.ReferenceAUCRestricted), ...
    [M,4,2,2]));

assert(isequal(size(Stats.ContrastDifferences), ...
    [M,4,2,2,12]));

assert(isequal(size(Stats.KernelAUCDifferences), ...
    [M,4,2,2,4]));

assert(isequal(size(Stats.AUCMeans),[13,2,2]));

assert(height(Stats.ConfigurationMetadata) == 13);

assert(height(Stats.ContrastMetadata) == 48);

assert(numel(Stats.CrossSessionFindings) == 24);

assert(Stats.Tests.NumContrasts == 48);


NumChecks(t) = numel(RequiredFields)+32;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 7. Test 2: Canonical feature identification

t = 2;

Executed(t) = true;


assert(isequal(Stats.FeatureLabels,FeatureLabels));

assert(isequal(Stats.FeatureDimension,FeatureDimension));

assert(isequal(Stats.FeatureIsJoint,IsJoint));

assert(isequal(Stats.FeatureIsCosine,IsCosine));

assert(Stats.ReferenceIndex == 1);

assert(Stats.JointDirectionIndex == 1);

assert(isequal(Stats.DirectionSpecificIndices,1:7));

assert(isequal(Stats.JointFeatureIndices,8:13));

assert(isequal(Stats.ContrastIndices,2:13));

assert(isequal(Stats.KernelPairs,KernelPairs));


T = Stats.ConfigurationMetadata;


assert(isequal(T.FeatureIndex,(1:13)'));

assert(isequal(string(T.FeatureLabel), ...
    string(FeatureLabels(:))));

assert(isequal(T.FeatureDimension,FeatureDimension(:)));

assert(isequal(T.IsJoint,IsJoint(:)));

assert(isequal(T.IsCosine,IsCosine(:)));

assert(isequal(T.IsReference,(1:13)' == 1));


NumChecks(t) = 10+6*13;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 8. Test 3: Atlas and spectral support

t = 3;

Executed(t) = true;


assert(Stats.NumRegions == R);

assert(isequal(Stats.KValues,K));

assert(isequal(Stats.SubjectIndices,SubjectIndices));

assert(isequal(Stats.SpectralFractions,X));

assert(isequal(Stats.ValidSupport,Support));


SS = Stats.SpectralSupport;


assert(isequal(SS.FullIndices,(1:NK)'));

assert(isequal(SS.RestrictedIndices,Restricted(:)));

assert(isequal(SS.FullSpectralFractions,X));

assert(isequal(SS.RestrictedSpectralFractions,XR));

assert(SS.NumFullCutoffs == 107);

assert(SS.NumRestrictedCutoffs == 106);


ExpectedCounts = [ ...
    107*ones(1,7),106*ones(1,6); ...
    107*ones(1,7),zeros(1,6)];


assert(isequal(Stats.FeatureNumCutoffs,ExpectedCounts));

assert(isequal(Stats.FeatureDirectionValid, ...
    ExpectedCounts > 0));


MaxError(t) = max([ ...
    CompareNumeric(SS.FullIntegrationBounds, ...
        [5/R,1],Tol), ...
    CompareNumeric(SS.RestrictedIntegrationBounds, ...
        [5/R,215/R],Tol), ...
    CompareNumeric(SS.FullIntegrationRange,211/R,Tol), ...
    CompareNumeric(SS.RestrictedIntegrationRange, ...
        210/R,Tol)]);


fprintf('Full integration bounds: [%.12g, %.12g]\n', ...
    SS.FullIntegrationBounds);

fprintf('Restricted integration bounds: [%.12g, %.12g]\n', ...
    SS.RestrictedIntegrationBounds);


NumChecks(t) = numel(Support)+numel(ExpectedCounts)+15;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 9. Test 4: Structural missingness

t = 4;

Executed(t) = true;


ExpectedDefined = ...
    (7*2*107+6*106)*M*4*2;

ExpectedUndefined = ...
    6*(107+1)*M*4*2;


assert(ExpectedDefined == 1707200);

assert(ExpectedUndefined == 518400);


SM = Stats.StructuralMissingness;


assert(SM.Verified);

assert(SM.NumDefinedR2 == ExpectedDefined);

assert(SM.NumUndefinedR2 == ExpectedUndefined);

assert(SM.NumUndefinedR2_Cova == ExpectedUndefined);

assert(SM.NumUndefinedLambdaOpt == ExpectedUndefined);

assert(nnz(isfinite(Y)) == ExpectedDefined);

assert(nnz(isnan(Y)) == ExpectedUndefined);


C = 9;


for f = 1:13

    for d = 1:2

        I = find(Support(:,d,f));

        U = find(~Support(:,d,f));


        Current = Stats.MeanCurves(I,:,:,d,f);

        assert(all(isfinite(Current(:))));


        Current = Stats.MeanCurves(U,:,:,d,f);

        assert(all(isnan(Current(:))));


        Current = Stats.AUC(:,:,:,d,f);


        if isempty(I)

            assert(all(isnan(Current(:))));

            Current = Stats.MeanAUC(:,:,d,f);

            assert(all(isnan(Current(:))));

            Current = Stats.CurveSpearman(:,d,f);

            assert(all(isnan(Current(:))));

            Current = Stats.CurvePearson(:,d,f);

            assert(all(isnan(Current(:))));

            Current = Stats.CurveMAD(:,d,f);

            assert(all(isnan(Current(:))));

            Current = Stats.CurveBias(:,d,f);

            assert(all(isnan(Current(:))));

            C = C+6;

        else

            assert(all(isfinite(Current(:))));

            C = C+1;
        end


        C = C+2;
    end
end


fprintf('Defined prediction entries: %d\n',ExpectedDefined);

fprintf('Structurally undefined entries: %d\n', ...
    ExpectedUndefined);


NumChecks(t) = C;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 10. Test 5: Independent normalized AUC

t = 5;

Executed(t) = true;


ExpectedAUC = nan(M,4,2,2,13);

ExpectedMeanAUC = nan(4,2,2,13);


for f = 1:13

    for d = 1:2

        I = find(Support(:,d,f));


        if isempty(I)

            continue;
        end


        for s = 1:2

            for b = 1:4

                Current = reshape( ...
                    Y(I,:,b,s,d,f),numel(I),M);


                A = IndependentAUC(X(I),Current);


                ExpectedAUC(:,b,s,d,f) = A(:);

                ExpectedMeanAUC(b,s,d,f) = mean(A);
            end
        end
    end
end


MaxError(t) = max([ ...
    CompareNumeric(Stats.AUC,ExpectedAUC,Tol), ...
    CompareNumeric(Stats.MeanAUC,ExpectedMeanAUC,Tol)]);


NumChecks(t) = ...
    numel(ExpectedAUC)+numel(ExpectedMeanAUC);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 11. Test 6: Historical integration conventions

t = 6;

Executed(t) = true;


HistoricalAUC = HistoricalNativeAUC(Y,K,R,Support);

HistoricalKAUC = nan(size(HistoricalAUC));


for f = 1:13

    for d = 1:2

        I = find(Support(:,d,f));


        if isempty(I)

            continue;
        end


        for s = 1:2

            for b = 1:4

                Current = reshape( ...
                    Y(I,:,b,s,d,f),numel(I),M);


                A = trapz(K(I),Current,1)/ ...
                    (K(I(end))-K(I(1)));


                HistoricalKAUC(:,b,s,d,f) = A(:);
            end
        end
    end
end


ErrorFraction = CompareNumeric( ...
    Stats.AUC,HistoricalAUC,Tol);

ErrorK = CompareNumeric( ...
    Stats.AUC,HistoricalKAUC,Tol);


TerminalOnly = zeros(NK,1);

TerminalOnly(end) = 1;


ActualTerminalAUC = ...
    IndependentAUC(X,TerminalOnly);

UniformTerminalAUC = ...
    IndependentAUC(linspace(X(1),X(end),NK)', ...
    TerminalOnly);


ExpectedTerminalAUC = 1/(2*211);


ErrorTerminal = CompareNumeric( ...
    ActualTerminalAUC,ExpectedTerminalAUC,Tol);


assert(abs(ActualTerminalAUC-UniformTerminalAUC) ...
    > 1e-3);


fprintf('Historical K/216 integration error: %.12g\n', ...
    ErrorFraction);

fprintf('Historical K integration error: %.12g\n', ...
    ErrorK);

fprintf('Terminal-only actual AUC: %.12g\n', ...
    ActualTerminalAUC);

fprintf('Terminal-only uniform AUC: %.12g\n', ...
    UniformTerminalAUC);


MaxError(t) = max([ ...
    ErrorFraction,ErrorK,ErrorTerminal]);

NumChecks(t) = 2*numel(HistoricalAUC)+2;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 12. Test 7: Full and restricted FC references

t = 7;

Executed(t) = true;


ExpectedFull = ExpectedAUC(:,:,:,:,1);

ExpectedRestricted = nan(M,4,2,2);


for b = 1:4

    for s = 1:2

        for d = 1:2

            Current = reshape( ...
                Y(Restricted,:,b,s,d,1),NK-1,M);


            A = IndependentAUC(XR,Current);


            ExpectedRestricted(:,b,s,d) = A(:);
        end
    end
end


ExpectedMeanFull = reshape( ...
    mean(ExpectedFull,1),4,2,2);

ExpectedMeanRestricted = reshape( ...
    mean(ExpectedRestricted,1),4,2,2);


MaxError(t) = max([ ...
    CompareNumeric(Stats.ReferenceAUCFull, ...
        ExpectedFull,Tol), ...
    CompareNumeric(Stats.ReferenceAUCRestricted, ...
        ExpectedRestricted,Tol), ...
    CompareNumeric(Stats.MeanReferenceAUCFull, ...
        ExpectedMeanFull,Tol), ...
    CompareNumeric(Stats.MeanReferenceAUCRestricted, ...
        ExpectedMeanRestricted,Tol)]);


SupportDifference = ...
    abs(ExpectedFull-ExpectedRestricted);


assert(min(SupportDifference(:)) > 1e-4);


fprintf('Minimum full/restricted FC difference: %.12g\n', ...
    min(SupportDifference(:)));

fprintf('Maximum full/restricted FC difference: %.12g\n', ...
    max(SupportDifference(:)));


% Perturb only the terminal FC cutoff.
% Restricted references and joint contrasts must
% remain exactly unchanged.

Modified = Archive;

Modified.Results.R2(end,:,:,:,:,1) = ...
    Modified.Results.R2(end,:,:,:,:,1)+2;


ModifiedStats = Paper3_StatisticsLayer7(Modified);


assert(isequaln( ...
    ModifiedStats.ReferenceAUCRestricted, ...
    Stats.ReferenceAUCRestricted));

assert(isequaln( ...
    ModifiedStats.ContrastDifferences(:,:,:,:,7:12), ...
    Stats.ContrastDifferences(:,:,:,:,7:12)));


ExpectedChange = 2*ExpectedTerminalAUC;


ErrorChange = CompareNumeric( ...
    ModifiedStats.ReferenceAUCFull- ...
    Stats.ReferenceAUCFull, ...
    ExpectedChange*ones(size(ExpectedFull)),Tol);


MaxError(t) = max(MaxError(t),ErrorChange);


fprintf('Terminal perturbation: joint contrasts unchanged.\n');

fprintf('Terminal perturbation: full FC change %.12g\n', ...
    ExpectedChange);


NumChecks(t) = ...
    3*numel(ExpectedFull)+ ...
    2*numel(ExpectedMeanFull)+ ...
    numel(Stats.ContrastDifferences(:,:,:,:,7:12))+3;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 13. Test 8: Mean prediction curves

t = 8;

Executed(t) = true;


ExpectedCurves = reshape(mean(Y,2),NK,4,2,2,13);


MaxError(t) = CompareNumeric( ...
    Stats.MeanCurves,ExpectedCurves,0);


assert(strcmp(class(Stats.MeanCurves),'double'));


NumChecks(t) = numel(ExpectedCurves)+1;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 14. Test 9: Cross-session curve agreement

t = 9;

Executed(t) = true;


ExpectedSpearman = nan(4,2,13);

ExpectedPearson = nan(4,2,13);

ExpectedMAD = nan(4,2,13);

ExpectedBias = nan(4,2,13);


for f = 1:13

    for d = 1:2

        I = find(Support(:,d,f));


        if isempty(I)

            continue;
        end


        for b = 1:4

            A = ExpectedCurves(I,b,1,d,f);

            B = ExpectedCurves(I,b,2,d,f);


            ExpectedSpearman(b,d,f) = ...
                corr(tiedrank(A),tiedrank(B), ...
                'Type','Pearson');

            ExpectedPearson(b,d,f) = ...
                corr(A,B,'Type','Pearson');

            ExpectedMAD(b,d,f) = mean(abs(B-A));

            ExpectedBias(b,d,f) = mean(B-A);
        end
    end
end


MaxError(t) = max([ ...
    CompareNumeric(Stats.CurveSpearman, ...
        ExpectedSpearman,Tol), ...
    CompareNumeric(Stats.CurvePearson, ...
        ExpectedPearson,Tol), ...
    CompareNumeric(Stats.CurveMAD, ...
        ExpectedMAD,Tol), ...
    CompareNumeric(Stats.CurveBias, ...
        ExpectedBias,Tol)]);


% Explicitly verify undefined correlation for
% constant prediction curves.

ConstantArchive = Archive;

ConstantArchive.Results.R2(:,:,1,1,1,2) = 0.02;

ConstantArchive.Results.R2(:,:,1,2,1,2) = 0.03;


ConstantStats = Paper3_StatisticsLayer7( ...
    ConstantArchive);


assert(isnan(ConstantStats.CurveSpearman(1,1,2)));

assert(isnan(ConstantStats.CurvePearson(1,1,2)));


MaxError(t) = max([ ...
    MaxError(t), ...
    CompareNumeric(ConstantStats.CurveMAD(1,1,2), ...
        0.01,Tol), ...
    CompareNumeric(ConstantStats.CurveBias(1,1,2), ...
        0.01,Tol)]);


NumChecks(t) = 4*numel(ExpectedSpearman)+4;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 15. Test 10: Direction-specific paired contrasts

t = 10;

Executed(t) = true;


ExpectedDifferences = nan(M,4,2,2,12);

C = 0;

E = 0;


for f = 2:7

    c = f-1;


    for d = 1:2

        for s = 1:2

            A = ExpectedFull(:,:,s,d);

            B = ExpectedAUC(:,:,s,d,f);


            ExpectedDifferences(:,:,s,d,c) = B-A;


            h = FindContrast( ...
                Stats.ContrastMetadata,f,s,d);


            T = Stats.ContrastMetadata(h,:);

            H = Stats.Tests.Results(h);


            assert(~T.FeatureIsJoint);

            assert(T.FeatureDirectionIndex == d);

            assert(T.FCReferenceDirectionIndex == d);

            assert(T.NumCutoffs == 107);

            assert(H.NumCutoffs == 107);

            assert(isequal(H.X,X));


            E = max([E, ...
                CompareNumeric(H.AUCA,A(:,Cog),Tol), ...
                CompareNumeric(H.AUCB,B(:,Cog),Tol), ...
                CompareNumeric(H.Difference, ...
                    B(:,Cog)-A(:,Cog),Tol)]);


            C = C+3*M+6;
        end
    end
end


E = max(E,CompareNumeric( ...
    Stats.ContrastDifferences(:,:,:,:,1:6), ...
    ExpectedDifferences(:,:,:,:,1:6),Tol));


NumChecks(t) = C+numel( ...
    ExpectedDifferences(:,:,:,:,1:6));

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 16. Test 11: Joint-feature paired contrasts

t = 11;

Executed(t) = true;


C = 0;

E = 0;


for f = 8:13

    c = f-1;


    for d = 1:2

        for s = 1:2

            A = ExpectedRestricted(:,:,s,d);

            B = ExpectedAUC(:,:,s,1,f);


            ExpectedDifferences(:,:,s,d,c) = B-A;


            h = FindContrast( ...
                Stats.ContrastMetadata,f,s,d);


            T = Stats.ContrastMetadata(h,:);

            H = Stats.Tests.Results(h);


            assert(T.FeatureIsJoint);

            assert(T.FeatureDirectionIndex == 1);

            assert(T.FCReferenceDirectionIndex == d);

            assert(T.NumCutoffs == 106);

            assert(H.NumCutoffs == 106);

            assert(isequal(H.X,XR));


            E = max([E, ...
                CompareNumeric(H.AUCA,A(:,Cog),Tol), ...
                CompareNumeric(H.AUCB,B(:,Cog),Tol), ...
                CompareNumeric(H.Difference, ...
                    B(:,Cog)-A(:,Cog),Tol)]);


            % The joint feature must not be compared
            % against the full-support FC reference.

            Incorrect = ...
                B(:,Cog)-ExpectedFull(:,Cog,s,d);


            assert(max(abs(H.Difference-Incorrect)) ...
                > 1e-4);


            C = C+3*M+7;
        end
    end
end


E = max(E,CompareNumeric( ...
    Stats.ContrastDifferences(:,:,:,:,7:12), ...
    ExpectedDifferences(:,:,:,:,7:12),Tol));


Current = Stats.ContrastDifferences(:,:,:,:,7:12);

assert(all(isfinite(Current(:))));


NumChecks(t) = C+2*numel(Current);

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 17. Test 12: Joint-reference algebraic identities

t = 12;

Executed(t) = true;


C = 0;

E = 0;


ReferenceDifference = ...
    Stats.ReferenceAUCRestricted(:,:,:,2)- ...
    Stats.ReferenceAUCRestricted(:,:,:,1);


for f = 8:13

    c = f-1;


    Low = Stats.ContrastDifferences(:,:,:,1,c);

    High = Stats.ContrastDifferences(:,:,:,2,c);


    Current = Low-High;


    E = max(E,CompareNumeric( ...
        Current,ReferenceDifference,Tol));


    C = C+numel(Current);


    % Recover the joint AUC independently from
    % each of its two reference contrasts.

    RecoveredLow = Low+ ...
        Stats.ReferenceAUCRestricted(:,:,:,1);

    RecoveredHigh = High+ ...
        Stats.ReferenceAUCRestricted(:,:,:,2);


    JointAUC = Stats.AUC(:,:,:,1,f);


    E = max([E, ...
        CompareNumeric(RecoveredLow,JointAUC,Tol), ...
        CompareNumeric(RecoveredHigh,JointAUC,Tol)]);


    C = C+2*numel(JointAUC);
end


% The difference between two joint-feature contrasts
% must be independent of the FC reference direction.

for f1 = 8:12

    for f2 = f1+1:13

        DifferenceLow = ...
            Stats.ContrastDifferences(:,:,:,1,f2-1)- ...
            Stats.ContrastDifferences(:,:,:,1,f1-1);

        DifferenceHigh = ...
            Stats.ContrastDifferences(:,:,:,2,f2-1)- ...
            Stats.ContrastDifferences(:,:,:,2,f1-1);


        DirectDifference = ...
            Stats.AUC(:,:,:,1,f2)- ...
            Stats.AUC(:,:,:,1,f1);


        E = max([E, ...
            CompareNumeric(DifferenceLow, ...
                DirectDifference,Tol), ...
            CompareNumeric(DifferenceHigh, ...
                DirectDifference,Tol)]);


        C = C+2*numel(DirectDifference);
    end
end


fprintf('Joint-reference identity maximum error: %.12g\n',E);


NumChecks(t) = C;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 18. Test 13: Independent inference and Holm correction

t = 13;

Executed(t) = true;


Correction = 1/M+mean(NumTest./NumTrain);


ExpectedP = zeros(48,1);

E = 0;

C = 0;


for h = 1:48

    T = Stats.ContrastMetadata(h,:);

    H = Stats.Tests.Results(h);


    f = T.FeatureIndex;

    s = T.SessionIndex;

    d = T.FCReferenceDirectionIndex;


    D = ExpectedDifferences(:,Cog,s,d,f-1);


    % First establish agreement with independently
    % integrated differences. Then use the stored
    % differences for inference reconstruction to
    % preserve exact and near-equivalence arithmetic.

    E = max(E,CompareNumeric(H.Difference,D,Tol));


    Independent = IndependentInference( ...
        H.Difference,Correction,Alpha);


    ExpectedP(h) = Independent.P;


    E = max(E,CompareInference( ...
        H.Statistics,Independent,TolInference));


    C = C+M+10;
end


ExpectedPHolm = IndependentHolm(ExpectedP);


ErrorP = CompareNumeric( ...
    Stats.Tests.P(:),ExpectedP,TolInference);

ErrorHolm = CompareNumeric( ...
    Stats.Tests.PHolm(:),ExpectedPHolm,TolInference);


assert(isequal(Stats.Tests.Significant(:), ...
    ExpectedPHolm < Alpha));

assert(strcmp(Stats.Tests.CorrectionMethod,'Holm'));


fprintf('Independent raw p-value error: %.12g\n',ErrorP);

fprintf('Independent Holm p-value error: %.12g\n',ErrorHolm);

fprintf('Holm correction family size: 48\n');


MaxError(t) = max([E,ErrorP,ErrorHolm]);

NumChecks(t) = C+3*48+1;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 19. Test 14: Realized resampling correction

t = 14;

Executed(t) = true;


Ratios = NumTest./NumTrain;

RealizedCorrection = 1/M+mean(Ratios);

NominalCorrection = 1/M+0.2/0.8;


E = max([ ...
    CompareNumeric(Stats.Resampling.NumTrain(:), ...
        NumTrain,0), ...
    CompareNumeric(Stats.Resampling.NumTest(:), ...
        NumTest,0), ...
    CompareNumeric(Stats.Resampling.TestTrainRatios(:), ...
        Ratios,Tol), ...
    CompareNumeric(Stats.TestTrainRatio,mean(Ratios),Tol), ...
    CompareNumeric(Stats.CorrectionFactor, ...
        RealizedCorrection,Tol)]);


NominalP = zeros(48,1);


for h = 1:48

    H = Stats.Tests.Results(h);


    Actual = IndependentInference( ...
        H.Difference,RealizedCorrection,Alpha);

    Nominal = IndependentInference( ...
        H.Difference,NominalCorrection,Alpha);


    E = max(E,CompareInference( ...
        H.Statistics,Actual,TolInference));


    NominalP(h) = Nominal.P;


    if Nominal.SE > 0

        E = max(E,CompareNumeric( ...
            Actual.SE/Nominal.SE, ...
            sqrt(RealizedCorrection/NominalCorrection), ...
            Tol));
    end
end


NominalPHolm = IndependentHolm(NominalP);


RelativeSEChange = 100*( ...
    sqrt(RealizedCorrection/NominalCorrection)-1);


ChangedDecisions = nnz( ...
    (NominalPHolm < Alpha) ~= ...
    Stats.Tests.Significant(:));


fprintf('Realized test/train ratio: %.12g\n',mean(Ratios));

fprintf('Nominal correction: %.12g\n',NominalCorrection);

fprintf('Realized correction: %.12g\n',RealizedCorrection);

fprintf('Relative SE change: %.8f %%\n',RelativeSEChange);

fprintf('Maximum raw p-value change: %.12g\n', ...
    max(abs(NominalP-Stats.Tests.P(:))));

fprintf('Maximum Holm p-value change: %.12g\n', ...
    max(abs(NominalPHolm-Stats.Tests.PHolm(:))));

fprintf('Changed significance decisions: %d\n', ...
    ChangedDecisions);


% The sensitivity to nominal correction is recorded,
% rather than requiring that significance decisions
% remain unchanged for arbitrary synthetic effects.

NumChecks(t) = 3*M+2+48*10;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 20. Test 15: Cross-session reporting


%% 20.1. Independently reconstruct reporting criteria

t = 15;

Executed(t) = true;


C = 0;

E = 0;

NumReplicated = 0;

NumRetained = 0;

NumNearZero = 0;


for f = 2:13

    Comparison = sprintf('%s_minus_FC', ...
        FeatureLabels{f});


    for d = 1:2

        h1 = FindContrast( ...
            Stats.ContrastMetadata,f,1,d);

        h2 = FindContrast( ...
            Stats.ContrastMetadata,f,2,d);


        H1 = Stats.Tests.Results(h1);

        H2 = Stats.Tests.Results(h2);


        D1 = mean(ExpectedDifferences(:,Cog,1,d,f-1));

        D2 = mean(ExpectedDifferences(:,Cog,2,d,f-1));


        StoredD1 = H1.Statistics.MeanDifference;

        StoredD2 = H2.Statistics.MeanDifference;


        E = max([E, ...
            CompareNumeric(StoredD1,D1,Tol), ...
            CompareNumeric(StoredD2,D2,Tol)]);


        if abs(D1) > Tol && abs(D2) > Tol

            assert(sign(StoredD1) == sign(D1));

            assert(sign(StoredD2) == sign(D2));

        else

            NumNearZero = NumNearZero+1;
        end


        BothSignificant = ...
            H1.PHolm < Alpha && H2.PHolm < Alpha;

        SameDirection = ...
            sign(StoredD1) == sign(StoredD2) && ...
            StoredD1 ~= 0;

        BothLargeEnough = ...
            abs(StoredD1) >= MinAbsDeltaAUC && ...
            abs(StoredD2) >= MinAbsDeltaAUC;


        Replicated = BothSignificant && SameDirection;

        Retained = Replicated && BothLargeEnough;


        Index = FindCrossSession( ...
            Stats.CrossSessionFindings, ...
            Comparison,DirectionNames{d});


        Finding = Stats.CrossSessionFindings(Index);


        assert(Finding.BothSignificant == BothSignificant);

        assert(Finding.SameDirection == SameDirection);

        assert(Finding.BothLargeEnough == BothLargeEnough);

        assert(Finding.Replicated == Replicated);

        assert(Finding.RetainInMainText == Retained);


        E = max([E, ...
            CompareNumeric(Finding.DeltaAUC_REST1,D1,Tol), ...
            CompareNumeric(Finding.DeltaAUC_REST2,D2,Tol), ...
            CompareNumeric(Finding.PHolm_REST1,H1.PHolm,0), ...
            CompareNumeric(Finding.PHolm_REST2,H2.PHolm,0)]);


        NumReplicated = NumReplicated+Replicated;

        NumRetained = NumRetained+Retained;


        C = C+11;
    end
end


%% 20.2. Verify prescribed direction-specific outcomes

ExpectedRetention = logical([ ...
    1,1; ...
    1,1; ...
    0,0; ...
    0,0; ...
    0,0; ...
    0,0]);


for f = 2:7

    Comparison = sprintf('%s_minus_FC', ...
        FeatureLabels{f});


    for d = 1:2

        Index = FindCrossSession( ...
            Stats.CrossSessionFindings, ...
            Comparison,DirectionNames{d});


        Finding = Stats.CrossSessionFindings(Index);


        assert(Finding.RetainInMainText == ...
            ExpectedRetention(f-1,d));


        C = C+1;
    end
end


%% 20.3. Exact and near equivalence

NumExact = 0;

NumNear = 0;


for f = [6,7,12,13]

    for s = 1:2

        if IsJoint(f)

            Directions = 1;

        else

            Directions = 1:2;
        end


        for d = Directions

            h = FindContrast( ...
                Stats.ContrastMetadata,f,s,d);


            H = Stats.Tests.Results(h);


            if ismember(f,[6,12])

                assert(all(H.Difference == 0));

                assert(H.Statistics.T == 0);

                assert(H.P == 1);

                assert(H.PHolm == 1);


                NumExact = NumExact+1;

                C = C+4;

            else

                E = max(E,CompareNumeric( ...
                    H.Statistics.MeanDifference,1e-9,Tol));


                assert(abs(H.Statistics.MeanDifference) ...
                    < MinAbsDeltaAUC);


                NumNear = NumNear+1;

                C = C+2;
            end
        end
    end
end


%% 20.4. Reporting threshold independence

StrictStats = Paper3_StatisticsLayer7(Archive,Alpha,1);


assert(isequaln(StrictStats.Tests,Stats.Tests));

assert(isequaln(StrictStats.AUC,Stats.AUC));

assert(isequaln(StrictStats.ContrastDifferences, ...
    Stats.ContrastDifferences));

assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Stats.CrossSessionFindings.Replicated]));

assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));


fprintf('Comparisons involving near-zero effects: %d\n', ...
    NumNearZero);

fprintf('Matched cross-session comparisons: 24\n');

fprintf('Replicated comparisons: %d\n',NumReplicated);

fprintf('Retained comparisons: %d\n',NumRetained);

fprintf('Exact-equivalence hypotheses: %d\n',NumExact);

fprintf('Near-equivalence hypotheses: %d\n',NumNear);


for f = 2:13

    Comparison = sprintf('%s_minus_FC', ...
        FeatureLabels{f});


    i1 = FindCrossSession( ...
        Stats.CrossSessionFindings,Comparison,'low');

    i2 = FindCrossSession( ...
        Stats.CrossSessionFindings,Comparison,'high');


    fprintf('  %-36s Low: %d | High: %d\n', ...
        Comparison, ...
        Stats.CrossSessionFindings(i1).RetainInMainText, ...
        Stats.CrossSessionFindings(i2).RetainInMainText);
end


NumChecks(t) = C+5;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 21. Test 16: Descriptive kernel differences

t = 16;

Executed(t) = true;


[C,E,KernelAgreement] = CheckKernelDifferences( ...
    Stats,Y,X,Support,KernelPairs,Cog, ...
    FeatureLabels,Tol);


fprintf('Pearson/cosine feature pairs: 4\n');

fprintf('Descriptive kernel comparisons: 12\n');

fprintf('AUC-first versus curve-first error: %.12g\n', ...
    KernelAgreement);


assert(Stats.Tests.NumContrasts == 48);


NumChecks(t) = C+1;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 22. Test 17: Historical behavioral summaries

t = 17;

Executed(t) = true;


[C,E] = CheckBehavioralSummary( ...
    Stats,Y,K,R,Support,FeatureLabels,IsJoint, ...
    Cog,PS,Tol);


ExpectedAUCMeans = permute( ...
    reshape(ExpectedMeanAUC(Cog,:,:,:),2,2,13), ...
    [3,1,2]);


E = max(E,CompareNumeric( ...
    Stats.AUCMeans,ExpectedAUCMeans,Tol));


C = C+numel(ExpectedAUCMeans);


fprintf('Cognition summary rows: %d\n', ...
    height(Stats.Summary.BehaviorCognition));

fprintf('Processing Speed summary rows: %d\n', ...
    height(Stats.Summary.BehaviorProcessingSpeed));

fprintf('Cross-session summary rows: %d\n', ...
    height(Stats.Summary.CrossSession));

fprintf('Kernel summary rows: %d\n', ...
    height(Stats.Summary.KernelDifferences));


NumChecks(t) = C;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 23. Test 18: Configuration and factor ordering


%% 23.1. Configuration permutations

t = 18;

Executed(t) = true;


NumPermutations = 20;

C = 0;

E = 0;


for p = 1:NumPermutations

    Order = randperm(Stream,13);


    Permuted = PermuteFeatures(Archive,Order);


    PermutedStats = Paper3_StatisticsLayer7( ...
        Permuted,Alpha,MinAbsDeltaAUC);


    assert(isequaln(PermutedStats,Stats), ...
        'Configuration permutation changed outputs.');


    C = C+numel(fieldnames(Stats));
end


%% 23.2. Column metadata orientation

ColumnArchive = Archive;


ColumnArchive.Results.FeatureLabels = ...
    FeatureLabels(:);

ColumnArchive.Results.FeatureDimension = ...
    FeatureDimension(:);

ColumnArchive.Results.FeatureIsJoint = IsJoint(:);

ColumnArchive.Results.FeatureIsCosine = IsCosine(:);


ColumnStats = Paper3_StatisticsLayer7(ColumnArchive);


assert(isequaln(ColumnStats,Stats));


%% 23.3. Default arguments

DefaultStats = Paper3_StatisticsLayer7(Archive);

EmptyStats = Paper3_StatisticsLayer7(Archive,[],[]);


assert(isequaln(DefaultStats,Stats));

assert(isequaln(EmptyStats,Stats));


C = C+3*numel(fieldnames(Stats));


%% 23.4. Behavioral factor permutation

FactorOrder = [4,3,1,2];

[~,InverseOrder] = sort(FactorOrder);


Permuted = Archive;


Permuted.Results.FactorNames = FactorNames(FactorOrder);


Fields = {'R2','R2_Cova','LambdaOpt'};


for i = 1:numel(Fields)

    Field = Fields{i};

    Current = Permuted.Results.(Field);

    Permuted.Results.(Field) = ...
        Current(:,:,FactorOrder,:,:,:);
end


PermutedStats = Paper3_StatisticsLayer7(Permuted);


FieldsDim1 = { ...
    'MeanAUC', ...
    'MeanReferenceAUCFull', ...
    'MeanReferenceAUCRestricted', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2', ...
    'MeanKernelAUCDifferences'};


FieldsDim2 = { ...
    'AUC', ...
    'MeanCurves', ...
    'ReferenceAUCFull', ...
    'ReferenceAUCRestricted', ...
    'ContrastDifferences', ...
    'KernelAUCDifferences'};


for i = 1:numel(FieldsDim1)

    Field = FieldsDim1{i};


    Current = PermuteDimension( ...
        PermutedStats.(Field),1,InverseOrder);


    E = max(E,CompareNumeric( ...
        Current,Stats.(Field),Tol));


    C = C+numel(Current);
end


for i = 1:numel(FieldsDim2)

    Field = FieldsDim2{i};


    Current = PermuteDimension( ...
        PermutedStats.(Field),2,InverseOrder);


    E = max(E,CompareNumeric( ...
        Current,Stats.(Field),Tol));


    C = C+numel(Current);
end


assert(isequaln(PermutedStats.Tests,Stats.Tests));

assert(isequaln(PermutedStats.CrossSessionFindings, ...
    Stats.CrossSessionFindings));

assert(isequaln(PermutedStats.Summary,Stats.Summary));

assert(isequaln(PermutedStats.KernelDifferences, ...
    Stats.KernelDifferences));

assert(isequaln(PermutedStats.AUCMeans,Stats.AUCMeans));


fprintf('Feature permutations verified: %d\n', ...
    NumPermutations);

fprintf('Feature permutations: exact agreement\n');

fprintf('Column metadata orientation: exact agreement\n');

fprintf('Default arguments: exact agreement\n');

fprintf('Factor permutation maximum error: %.12g\n',E);


NumChecks(t) = C+5;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 24. Test 19: Native and double prediction precision


%% 24.1. Construct precision-specific archives

t = 19;

Executed(t) = true;


SingleArchive = ConvertPrecision(Archive,'single');

ConvertedArchive = ConvertPrecision( ...
    SingleArchive,'double');


SingleStats = Paper3_StatisticsLayer7(SingleArchive);

ConvertedStats = Paper3_StatisticsLayer7(ConvertedArchive);


assert(strcmp(class(SingleStats.MeanCurves),'single'));

assert(strcmp(class(ConvertedStats.MeanCurves),'double'));

assert(strcmp(class(SingleStats.AUC),'double'));

assert(strcmp( ...
    SingleStats.Metadata.PredictionIntegrationPrecision, ...
    'single'));

assert(strcmp( ...
    ConvertedStats.Metadata.PredictionIntegrationPrecision, ...
    'double'));


%% 24.2. Independently reconstruct native integration

SingleY = SingleArchive.Results.R2;


ExpectedSingleAUC = HistoricalNativeAUC( ...
    SingleY,K,R,Support);


ExpectedSingleCurves = reshape( ...
    mean(SingleY,2),NK,4,2,2,13);


ExpectedSingleMeanAUC = nan(4,2,2,13);


for f = 1:13

    for d = 1:2

        if ~any(Support(:,d,f))

            continue;
        end


        for b = 1:4

            for s = 1:2

                Current = single( ...
                    ExpectedSingleAUC(:,b,s,d,f));


                ExpectedSingleMeanAUC(b,s,d,f) = ...
                    double(mean(Current));
            end
        end
    end
end


E = max([ ...
    CompareNumeric(SingleStats.AUC,ExpectedSingleAUC,0), ...
    CompareNumeric(SingleStats.MeanCurves, ...
        ExpectedSingleCurves,0), ...
    CompareNumeric(SingleStats.MeanAUC, ...
        ExpectedSingleMeanAUC,0)]);


C = numel(ExpectedSingleAUC)+ ...
    numel(ExpectedSingleCurves)+ ...
    numel(ExpectedSingleMeanAUC)+5;


%% 24.3. Independently reconstruct restricted references

ExpectedSingleRestricted = nan(M,4,2,2);

ExpectedSingleMeanRestricted = nan(4,2,2);


for b = 1:4

    for s = 1:2

        for d = 1:2

            Current = reshape( ...
                SingleY(Restricted,:,b,s,d,1), ...
                NK-1,M);


            A = trapz(XR,Current,1)/ ...
                (XR(end)-XR(1));


            ExpectedSingleRestricted(:,b,s,d) = ...
                double(A(:));


            ExpectedSingleMeanRestricted(b,s,d) = ...
                double(mean(A));
        end
    end
end


E = max([E, ...
    CompareNumeric(SingleStats.ReferenceAUCRestricted, ...
        ExpectedSingleRestricted,0), ...
    CompareNumeric( ...
        SingleStats.MeanReferenceAUCRestricted, ...
        ExpectedSingleMeanRestricted,0)]);


C = C+numel(ExpectedSingleRestricted)+ ...
    numel(ExpectedSingleMeanRestricted);


%% 24.4. Verify double-precision inferential subtraction

for h = 1:48

    T = SingleStats.ContrastMetadata(h,:);

    H = SingleStats.Tests.Results(h);


    f = T.FeatureIndex;

    s = T.SessionIndex;

    d = T.FCReferenceDirectionIndex;


    if IsJoint(f)

        A = ExpectedSingleRestricted(:,Cog,s,d);

        B = ExpectedSingleAUC(:,Cog,s,1,f);

    else

        A = ExpectedSingleAUC(:,Cog,s,d,1);

        B = ExpectedSingleAUC(:,Cog,s,d,f);
    end


    assert(strcmp(class(H.Difference),'double'));


    E = max(E,CompareNumeric(H.Difference,B-A,0));


    C = C+M+1;
end


%% 24.5. Historical double-precision summaries

assert(isequaln( ...
    SingleStats.Summary,ConvertedStats.Summary));


[CurrentC,CurrentE] = CheckBehavioralSummary( ...
    SingleStats,double(SingleY),K,R,Support, ...
    FeatureLabels,IsJoint,Cog,PS,Tol);


C = C+CurrentC;

E = max(E,CurrentE);


[CurrentC,CurrentE] = CheckKernelDifferences( ...
    SingleStats,SingleY,X,Support,KernelPairs,Cog, ...
    FeatureLabels,Tol);


C = C+CurrentC;

E = max(E,CurrentE);


%% 24.6. Quantify precision effects

InputQuantization = MaximumFiniteDifference( ...
    double(SingleY),Y);


AUCQuantization = MaximumFiniteDifference( ...
    ConvertedStats.AUC,Stats.AUC);


NativeIntegrationDifference = MaximumFiniteDifference( ...
    SingleStats.AUC,ConvertedStats.AUC);


NativeCurveDifference = MaximumFiniteDifference( ...
    SingleStats.MeanCurves,ConvertedStats.MeanCurves);


NativeContrastDifference = MaximumFiniteDifference( ...
    SingleStats.ContrastDifferences, ...
    ConvertedStats.ContrastDifferences);


% Verify native integration and contrast discrepancies.

assert(NativeIntegrationDifference <= TolSingle);

assert(NativeContrastDifference <= 2*TolSingle);


% Verify native mean-curve discrepancies using a
% precision-aware floating-point accumulation bound.
%
% The bound accounts for summation over the outer
% partitions and the subsequent division.

UnitRoundoff = double(eps('single'))/2;

Gamma = (M*UnitRoundoff)/(1-M*UnitRoundoff);


MeanAbsoluteInput = reshape( ...
    mean(abs(double(SingleY)),2), ...
    NK,4,2,2,13);


CurveErrorBound = Gamma*MeanAbsoluteInput;


CurveDifference = abs( ...
    double(SingleStats.MeanCurves)- ...
    double(ConvertedStats.MeanCurves));


Valid = isfinite(CurveDifference);


assert(all(CurveDifference(Valid) <= ...
    CurveErrorBound(Valid)+Tol), ...
    'Native mean-curve error exceeds its numerical bound.');


% Quantify the observed fraction of the theoretical
% error bound.

PositiveBound = Valid & CurveErrorBound > 0;


RelativeBound = CurveDifference(PositiveBound)./ ...
    CurveErrorBound(PositiveBound);


fprintf('Maximum mean-curve error bound: %.12g\n', ...
    max(CurveErrorBound(Valid)));

fprintf('Maximum fraction of error bound: %.12g\n', ...
    max(RelativeBound));


% Native integration is deliberately not required
% to equal integration after explicit conversion.

fprintf('Maximum input quantization: %.12g\n', ...
    InputQuantization);

fprintf('Double-integration AUC quantization: %.12g\n', ...
    AUCQuantization);

fprintf('Native versus double integration: %.12g\n', ...
    NativeIntegrationDifference);

fprintf('Native versus double mean curves: %.12g\n', ...
    NativeCurveDifference);

fprintf('Native versus double contrasts: %.12g\n', ...
    NativeContrastDifference);

fprintf('Double-precision summaries: exact agreement\n');


NumChecks(t) = C+4;

MaxError(t) = E;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 25. Test 20: Invalid inputs and archive validation


%% 25.1. Invalid top-level inputs

t = 20;

Executed(t) = true;


NumInvalid = 0;


InvalidAlpha = {0,1,-0.05,NaN,Inf,[0.01,0.05],1i};


for i = 1:numel(InvalidAlpha)

    Current = InvalidAlpha{i};


    ExpectFailure(@() Paper3_StatisticsLayer7( ...
        Archive,Current));


    NumInvalid = NumInvalid+1;
end


InvalidThreshold = {-1,NaN,Inf,[0.01,0.02],1i};


for i = 1:numel(InvalidThreshold)

    Current = InvalidThreshold{i};


    ExpectFailure(@() Paper3_StatisticsLayer7( ...
        Archive,Alpha,Current));


    NumInvalid = NumInvalid+1;
end


ExpectFailure(@() Paper3_StatisticsLayer7([]));

ExpectFailure(@() Paper3_StatisticsLayer7(struct()));

ExpectFailure(@() Paper3_StatisticsLayer7({Archive}));


NumInvalid = NumInvalid+3;


%% 25.2. Missing required metadata

Required = { ...
    'Layer', ...
    'FeatureLabels', ...
    'FeatureDimension', ...
    'FeatureIsJoint', ...
    'FeatureIsCosine', ...
    'DirectionLabels', ...
    'JointDirectionIndex'};


for i = 1:numel(Required)

    Invalid = Archive;

    Invalid.Results = rmfield( ...
        Invalid.Results,Required{i});


    ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


    NumInvalid = NumInvalid+1;
end


%% 25.3. Invalid feature metadata

Invalid = Archive;

Invalid.Results.Layer = '6A';

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureLabels{2} = 'FC';

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureLabels{13} = 'Unknown';

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureLabels = FeatureLabels(1:12);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureDimension(3) = ...
    FeatureDimension(3)+1;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureDimension(8) = 0;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureDimension(8) = NaN;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsJoint(8) = false;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsJoint(1) = true;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsJoint = double(IsJoint);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsCosine(5) = false;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsCosine(4) = true;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FeatureIsCosine = double(IsCosine);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.JointDirectionIndex = 2;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.DirectionLabels = {'high','low'};

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


NumInvalid = NumInvalid+15;


%% 25.4. Invalid atlas and spectral support

Invalid = Archive;

Invalid.Cfg.Atlas.IsCortexOnly = false;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Cfg.Atlas.Scale = 2;

Invalid.Results.Scale = 2;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Cfg.Atlas.RegionIndices = ...
    fliplr(RegionIndices);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.KValues(1) = 4;

Invalid.Results.ActualSpectralFractions(1) = 4/R;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.KValues(end) = 215;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.ActualSpectralFractions(2) = ...
    X(2)+0.001;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


NumInvalid = NumInvalid+6;


%% 25.5. Invalid predictions on defined support

for f = [1,4,7,8,10,13]

    for Value = [NaN,Inf,-Inf]

        Invalid = Archive;

        Invalid.Results.R2(1,1,1,1,1,f) = Value;


        ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


        NumInvalid = NumInvalid+1;
    end
end


Invalid = Archive;

Invalid.Results.R2(end,1,1,1,2,1) = NaN;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


NumInvalid = NumInvalid+1;


%% 25.6. Unexpected predictions on undefined support

Fields = {'R2','R2_Cova','LambdaOpt'};


for i = 1:numel(Fields)

    Field = Fields{i};


    for f = 8:13

        % Joint feature at terminal cutoff.

        Invalid = Archive;

        Invalid.Results.(Field)(end,1,1,1,1,f) = 0;


        ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


        % Joint feature at second direction.

        Invalid = Archive;

        Invalid.Results.(Field)(1,1,1,1,2,f) = 0;


        ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


        NumInvalid = NumInvalid+2;
    end
end


%% 25.7. Invalid completion and partition metadata

Invalid = Archive;

Invalid.Results.Completed(10) = false;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.SubjectIndices(2) = ...
    Invalid.Results.SubjectIndices(1);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.PredOpts.Splits.leftout{1}(1) = ...
    Invalid.PredOpts.Splits.tt{1}(1);

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.PredOpts.FamilyKernel(1,2) = 1;

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


Invalid = Archive;

Invalid.Results.FactorNames{3} = 'Unknown';

ExpectFailure(@() Paper3_StatisticsLayer7(Invalid));


NumInvalid = NumInvalid+5;


%% 25.8. Valid missingness in ancillary predictions

% Defined entries in ancillary prediction arrays may
% remain NaN under the shared statistical validator.
% Their structurally undefined entries must be NaN.

Ancillary = Archive;


Ancillary.Results.R2_Cova(1,1,1,1,1,1) = NaN;

Ancillary.Results.LambdaOpt(1,1,1,1,1,1) = NaN;


AncillaryStats = Paper3_StatisticsLayer7(Ancillary);


assert(isequaln(AncillaryStats.AUC,Stats.AUC));

assert(isequaln(AncillaryStats.Tests,Stats.Tests));

assert(isequaln(AncillaryStats.Summary,Stats.Summary));

assert(isequaln(AncillaryStats.StructuralMissingness, ...
    Stats.StructuralMissingness));


fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalid,NumInvalid);

fprintf('Valid ancillary missingness accepted.\n');


NumChecks(t) = NumInvalid+4;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 26. Test 21: Optional empirical verification

t = 21;

NumEmpiricalArchives = 0;


if isempty(ValidationOpts.EmpiricalDataDir)

    fprintf('\nTest 21 skipped: no empirical directory supplied.\n');

else

    Executed(t) = true;


    File = fullfile( ...
        ValidationOpts.EmpiricalDataDir, ...
        'Paper3_Layer7.mat');


    assert(isfile(File), ...
        'Missing empirical Layer 7 prediction archive.');


    Empirical = load(File,'Results','PredOpts','Cfg');


    EmpiricalStats = Paper3_StatisticsLayer7( ...
        Empirical,Alpha,MinAbsDeltaAUC);


    % Independently reconstruct the historical
    % statistical quantities from the empirical
    % archive, after canonical feature ordering.

    [Found,Order] = ismember( ...
        FeatureLabels, ...
        cellstr(string(Empirical.Results.FeatureLabels)));


    assert(all(Found));


    EmpiricalY = Empirical.Results.R2(:,:,:,:,:,Order);

    EmpiricalK = double(Empirical.Results.KValues(:));

    EmpiricalX = EmpiricalK/R;

    EmpiricalM = size(EmpiricalY,2);


    EmpiricalCog = find(strcmpi( ...
        Empirical.Results.FactorNames,'Cognition'));


    NormalizedNames = regexprep( ...
        string(Empirical.Results.FactorNames), ...
        '[ _-]','');


    EmpiricalPS = find(strcmpi( ...
        NormalizedNames,'ProcessingSpeed'));


    assert(isscalar(EmpiricalCog));

    assert(isscalar(EmpiricalPS));


    Historical = HistoricalNativeAUC( ...
        EmpiricalY,EmpiricalK,R,Support);


    E = CompareNumeric( ...
        EmpiricalStats.AUC,Historical,0);


    C = numel(Historical);


    for f = 2:13

        for d = 1:2

            for s = 1:2

                if IsJoint(f)

                    Current = reshape( ...
                        EmpiricalY(Restricted,:, ...
                        EmpiricalCog,s,d,1), ...
                        NK-1,EmpiricalM);


                    A = trapz(EmpiricalX(Restricted), ...
                        Current,1)/ ...
                        (EmpiricalX(NK-1)-EmpiricalX(1));


                    A = double(A(:));

                    B = Historical(:,EmpiricalCog,s,1,f);

                else

                    A = Historical(:,EmpiricalCog,s,d,1);

                    B = Historical(:,EmpiricalCog,s,d,f);
                end


                h = FindContrast( ...
                    EmpiricalStats.ContrastMetadata,f,s,d);


                H = EmpiricalStats.Tests.Results(h);


                E = max([E, ...
                    CompareNumeric(H.AUCA,A,Tol), ...
                    CompareNumeric(H.AUCB,B,Tol), ...
                    CompareNumeric(H.Difference,B-A,Tol)]);


                C = C+3*EmpiricalM;
            end
        end
    end


    [CurrentC,CurrentE] = CheckBehavioralSummary( ...
        EmpiricalStats,double(EmpiricalY), ...
        EmpiricalK,R,Support,FeatureLabels,IsJoint, ...
        EmpiricalCog,EmpiricalPS,Tol);


    C = C+CurrentC;

    E = max(E,CurrentE);


    [CurrentC,CurrentE] = CheckKernelDifferences( ...
        EmpiricalStats,EmpiricalY,EmpiricalX, ...
        Support,KernelPairs,EmpiricalCog, ...
        FeatureLabels,Tol);


    C = C+CurrentC;

    E = max(E,CurrentE);


    % Quantify the effect of the realized rather
    % than nominal resampling correction.

    NominalCorrection = 1/EmpiricalM+ ...
        Empirical.PredOpts.LeftOutFraction/ ...
        (1-Empirical.PredOpts.LeftOutFraction);


    NominalP = zeros(48,1);


    for h = 1:48

        H = EmpiricalStats.Tests.Results(h);


        Nominal = IndependentInference( ...
            H.Difference,NominalCorrection,Alpha);


        NominalP(h) = Nominal.P;
    end


    NominalPHolm = IndependentHolm(NominalP);


    ChangedDecisions = nnz( ...
        (NominalPHolm < Alpha) ~= ...
        EmpiricalStats.Tests.Significant(:));


    fprintf('\nEmpirical archive verified: %s\n',File);

    fprintf('Empirical prediction precision: %s\n', ...
        class(EmpiricalY));

    fprintf('Empirical outer partitions: %d\n',EmpiricalM);

    fprintf('Empirical realized correction: %.12g\n', ...
        EmpiricalStats.CorrectionFactor);

    fprintf('Empirical nominal correction: %.12g\n', ...
        NominalCorrection);

    fprintf('Empirical changed significance decisions: %d\n', ...
        ChangedDecisions);

    fprintf('Empirical replicated comparisons: %d\n', ...
        nnz([EmpiricalStats.CrossSessionFindings.Replicated]));

    fprintf('Empirical retained comparisons: %d\n', ...
        nnz([EmpiricalStats.CrossSessionFindings. ...
        RetainInMainText]));


    NumEmpiricalArchives = 1;

    NumChecks(t) = C;

    MaxError(t) = E;

    Passed(t) = true;


    ReportPass(t,TestNames,NumChecks,MaxError);
end



%% 27. Global validation summary

TotalExecutionTime = toc(TotalTimer);


ValidationSummary = table( ...
    (1:21)', ...
    string(TestNames), ...
    Executed, ...
    Passed, ...
    NumChecks, ...
    MaxError, ...
    'VariableNames',{ ...
    'Test', ...
    'Description', ...
    'Executed', ...
    'Passed', ...
    'NumChecks', ...
    'MaxError'});


fprintf('\n');

fprintf('=============================================\n');

fprintf('Layer 7 statistical validation summary\n');

fprintf('=============================================\n\n');


disp(ValidationSummary);


fprintf('Mandatory tests passed: %d/20\n', ...
    nnz(Passed(1:20)));

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Passed & Executed),nnz(Executed));

fprintf('Skipped tests: %d\n',nnz(~Executed));

fprintf('Total recorded checks: %d\n',sum(NumChecks));

fprintf('Maximum numerical error: %.12g\n',max(MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalid,NumInvalid);

fprintf('Empirical archives verified: %d\n', ...
    NumEmpiricalArchives);

fprintf('Initial analysis time: %.4f seconds\n', ...
    InitialAnalysisTime);

fprintf('Total execution time: %.4f seconds\n', ...
    TotalExecutionTime);


assert(all(Passed(1:20)), ...
    'One or more mandatory validation tests failed.');

assert(all(Passed(Executed)), ...
    'One or more executed validation tests failed.');


fprintf('\nAll executed Layer 7 validation tests passed.\n');



%% Local functions

function A = IndependentAUC(X,Y)
% Independently reconstruct normalized trapezoidal
% integration using explicit interval widths.

    X = double(X(:));

    Y = double(Y);


    assert(size(Y,1) == numel(X));


    Width = diff(X);

    Midpoint = ...
        (Y(1:end-1,:)+Y(2:end,:))/2;


    A = sum(Width.*Midpoint,1)/ ...
        (X(end)-X(1));

end



function AUC = HistoricalNativeAUC(Y,K,R,Support)
% Reconstruct the historical native-precision
% normalized AUC implementation.

    X = double(K(:))/R;

    M = size(Y,2);

    NumFactors = size(Y,3);


    AUC = nan(M,NumFactors,2,2,13);


    for f = 1:13

        for d = 1:2

            I = find(Support(:,d,f));


            if isempty(I)

                continue;
            end


            for b = 1:NumFactors

                for s = 1:2

                    Current = reshape( ...
                        Y(I,:,b,s,d,f),numel(I),M);


                    A = trapz(X(I),Current,1)/ ...
                        (X(I(end))-X(I(1)));


                    AUC(:,b,s,d,f) = double(A(:));
                end
            end
        end
    end

end



function E = CompareNumeric(A,B,Tol)
% Compare numerical arrays, including matching
% undefined entries and signed infinities.

    assert(isequal(size(A),size(B)), ...
        'Numerical array dimensions differ.');


    A = double(A);

    B = double(B);


    assert(isequal(isnan(A),isnan(B)), ...
        'NaN patterns differ.');

    assert(isequal(isinf(A),isinf(B)), ...
        'Inf patterns differ.');


    InfMask = isinf(A);


    assert(isequal(A(InfMask),B(InfMask)), ...
        'Signed infinities differ.');


    Valid = isfinite(A) & isfinite(B);


    if any(Valid(:))

        E = max(abs(A(Valid)-B(Valid)));

    else

        E = 0;
    end


    assert(E <= Tol, ...
        'Numerical discrepancy %.12g exceeds %.12g.', ...
        E,Tol);

end



function E = MaximumFiniteDifference(A,B)
% Quantify differences without imposing a tolerance.

    assert(isequal(size(A),size(B)));


    A = double(A);

    B = double(B);


    assert(isequal(isnan(A),isnan(B)));

    assert(isequal(isinf(A),isinf(B)));


    Valid = isfinite(A) & isfinite(B);


    if any(Valid(:))

        E = max(abs(A(Valid)-B(Valid)));

    else

        E = 0;
    end

end



function Out = IndependentInference(D,Correction,Alpha)
% Independently reconstruct corrected resampled
% inference using explicit sample variance and the
% regularized incomplete beta function.

    D = double(D(:));

    N = numel(D);

    DF = N-1;


    if all(D == D(1))

        MeanDifference = D(1);

        Variance = 0;

    else

        MeanDifference = sum(D)/N;

        Variance = sum( ...
            (D-MeanDifference).^2)/DF;
    end


    SD = sqrt(Variance);

    SE = sqrt(Correction*Variance);


    if Variance == 0

        if MeanDifference == 0

            T = 0;

            P = 1;

        else

            T = sign(MeanDifference)*Inf;

            P = 0;
        end


        CI = [MeanDifference,MeanDifference];

    else

        T = MeanDifference/SE;


        P = betainc(DF/(DF+T^2),DF/2,0.5);


        Critical = tinv(1-Alpha/2,DF);


        CI = MeanDifference+[-1,1]*Critical*SE;
    end


    Out = struct( ...
        'MeanDifference',MeanDifference, ...
        'VarianceDifference',Variance, ...
        'StdDifference',SD, ...
        'Correction',Correction, ...
        'SE',SE, ...
        'T',T, ...
        'DF',DF, ...
        'P',P, ...
        'CI',CI);

end



function E = CompareInference(Actual,Expected,Tol)
% Compare independently reconstructed inference
% quantities, including degenerate cases.

    Fields = { ...
        'MeanDifference', ...
        'VarianceDifference', ...
        'StdDifference', ...
        'Correction', ...
        'SE', ...
        'T', ...
        'DF', ...
        'P', ...
        'CI'};


    E = 0;


    for i = 1:numel(Fields)

        Field = Fields{i};

        A = Actual.(Field);

        B = Expected.(Field);


        if strcmp(Field,'CI')

            A = A(:);

            B = B(:);
        end


        if strcmp(Field,'T') && ...
                isfinite(A) && isfinite(B)

            % Near-equivalence scenarios may produce
            % very large t statistics. Compare them
            % relative to their numerical magnitude.

            Scale = max([1,abs(A),abs(B)]);

            Current = abs(A-B)/Scale;


            assert(Current <= Tol, ...
                'Relative t-statistic discrepancy.');

        else

            Current = CompareNumeric(A,B,Tol);
        end


        E = max(E,Current);
    end

end



function Adjusted = IndependentHolm(P)
% Independently reconstruct Holm correction using
% explicit ordered cumulative maxima.

    P = double(P(:));

    N = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    SortedAdjusted = zeros(N,1);


    for i = 1:N

        Candidates = zeros(i,1);


        for j = 1:i

            Candidates(j) = ...
                (N-j+1)*Sorted(j);
        end


        SortedAdjusted(i) = min(1,max(Candidates));
    end


    Adjusted = zeros(N,1);

    Adjusted(Order) = SortedAdjusted;

end



function Index = FindContrast(T,Feature,Session,Direction)
% Identify one contrast using its scientific metadata.

    Index = find( ...
        T.FeatureIndex == Feature & ...
        T.SessionIndex == Session & ...
        T.FCReferenceDirectionIndex == Direction);


    assert(isscalar(Index), ...
        'Contrast could not be identified uniquely.');

end



function Index = FindCrossSession(Findings,Comparison,Direction)
% Identify a matched cross-session comparison.

    Index = find( ...
        strcmp({Findings.Comparison},Comparison) & ...
        strcmp({Findings.Direction},Direction));


    assert(isscalar(Index), ...
        'Cross-session finding not uniquely identified.');

end



function Archive = PermuteFeatures(Archive,Order)
% Apply a consistent permutation to all feature-
% dependent metadata and prediction arrays.

    F = Archive.Results;


    F.FeatureLabels = F.FeatureLabels(Order);

    F.FeatureDimension = F.FeatureDimension(Order);

    F.FeatureIsJoint = F.FeatureIsJoint(Order);

    F.FeatureIsCosine = F.FeatureIsCosine(Order);


    F.R2 = F.R2(:,:,:,:,:,Order);

    F.R2_Cova = F.R2_Cova(:,:,:,:,:,Order);

    F.LambdaOpt = F.LambdaOpt(:,:,:,:,:,Order);


    Archive.Results = F;

end



function Y = PermuteDimension(X,Dim,Order)
% Apply an indexing permutation along one dimension.

    Indices = repmat({':'},1,max(ndims(X),Dim));

    Indices{Dim} = Order;


    Y = X(Indices{:});

end



function Archive = ConvertPrecision(Archive,Precision)
% Convert prediction arrays without changing their
% metadata or structural missingness.

    Fields = {'R2','R2_Cova','LambdaOpt'};


    for i = 1:numel(Fields)

        Field = Fields{i};


        Archive.Results.(Field) = cast( ...
            Archive.Results.(Field),Precision);
    end

end



function [C,E,AgreementError] = CheckKernelDifferences( ...
    Stats,Y,X,Support,KernelPairs,Cog,FeatureLabels,Tol)
% Independently verify both historical descriptive
% Pearson-versus-cosine formulations.
%
% The primary statistical table preserves native
% AUC subtraction for Cognition.
%
% The supplementary summary integrates the
% difference of double-precision prediction curves.



%% A. Initialize expected quantities

    M = size(Y,2);

    NumFactors = size(Y,3);


    Expected = nan(M,NumFactors,2,2,4);


    TPrimary = Stats.KernelDifferences;

    TSummary = Stats.Summary.KernelDifferences;


    assert(height(TPrimary) == 12);

    assert(height(TSummary) == 12);


    C = 2;

    E = 0;

    AgreementError = 0;



%% B. Reconstruct all valid kernel differences

    for p = 1:4

        f1 = KernelPairs(p,1);

        f2 = KernelPairs(p,2);


        for s = 1:2

            for d = 1:2

                I = find(Support(:,d,f1));


                if isempty(I)

                    continue;
                end


                XX = X(I);


                for b = 1:NumFactors

                    A = reshape( ...
                        Y(I,:,b,s,d,f1),numel(I),M);

                    B = reshape( ...
                        Y(I,:,b,s,d,f2),numel(I),M);


                    AUCA = trapz(XX,A,1)/ ...
                        (XX(end)-XX(1));

                    AUCB = trapz(XX,B,1)/ ...
                        (XX(end)-XX(1));


                    Expected(:,b,s,d,p) = ...
                        double(AUCB(:))-double(AUCA(:));


                    if b == Cog

                        NativeDifference = AUCB-AUCA;


                        PrimaryMean = ...
                            double(mean(NativeDifference));

                        PrimarySD = ...
                            double(std(NativeDifference,0));


                        DoubleA = double(A);

                        DoubleB = double(B);


                        CurveFirst = mean( ...
                            IndependentAUC( ...
                            XX,DoubleB-DoubleA));


                        AUCFirst = mean( ...
                            IndependentAUC(XX,DoubleB)- ...
                            IndependentAUC(XX,DoubleA));


                        AgreementError = max( ...
                            AgreementError, ...
                            abs(CurveFirst-AUCFirst));


                        i1 = find( ...
                            string(TPrimary.CosineFeature) == ...
                            string(FeatureLabels{f2}) & ...
                            TPrimary.Session == s & ...
                            TPrimary.Direction == d);


                        i2 = find( ...
                            string(TSummary.PearsonFeature) == ...
                            string(FeatureLabels{f1}) & ...
                            string(TSummary.CosineFeature) == ...
                            string(FeatureLabels{f2}) & ...
                            TSummary.Session == s & ...
                            TSummary.Direction == d);


                        assert(isscalar(i1));

                        assert(isscalar(i2));


                        assert(TSummary.Joint(i2) == ...
                            (f1 >= 8));


                        E = max([E, ...
                            CompareNumeric( ...
                                TPrimary. ...
                                MeanCosineMinusPearson(i1), ...
                                PrimaryMean,Tol), ...
                            CompareNumeric( ...
                                TPrimary.SplitSD(i1), ...
                                PrimarySD,Tol), ...
                            CompareNumeric( ...
                                TSummary. ...
                                CosineMinusPearsonAUC(i2), ...
                                CurveFirst,Tol)]);


                        C = C+6;
                    end
                end
            end
        end
    end



%% C. Compare complete kernel arrays

    E = max(E,CompareNumeric( ...
        Stats.KernelAUCDifferences,Expected,Tol));


    ExpectedMean = reshape( ...
        mean(Expected,1),NumFactors,2,2,4);


    E = max(E,CompareNumeric( ...
        Stats.MeanKernelAUCDifferences,ExpectedMean,Tol));


    assert(AgreementError <= Tol);


    C = C+numel(Expected)+numel(ExpectedMean)+1;

end



function [C,E] = CheckBehavioralSummary( ...
    Stats,Y,K,R,Support,FeatureLabels,IsJoint,Cog,PS,Tol)
% Independently reconstruct historical behavioral
% summaries using double-precision prediction arrays.



%% A. Initialize

    Y = double(Y);

    X = double(K(:))/R;

    M = size(Y,2);


    TC = Stats.Summary.BehaviorCognition;

    TP = Stats.Summary.BehaviorProcessingSpeed;

    TS = Stats.Summary.CrossSession;


    assert(height(TC) == 40);

    assert(height(TP) == 40);

    assert(height(TS) == 20);


    C = 3;

    E = 0;



%% B. Behavioral summary rows

    for f = 1:13

        for d = 1:2

            I = find(Support(:,d,f));


            if isempty(I)

                continue;
            end


            for s = 1:2

                iC = find( ...
                    string(TC.Feature) == ...
                    string(FeatureLabels{f}) & ...
                    TC.Session == s & ...
                    TC.Direction == d);


                iP = find( ...
                    string(TP.Feature) == ...
                    string(FeatureLabels{f}) & ...
                    TP.Session == s & ...
                    TP.Direction == d);


                assert(isscalar(iC));

                assert(isscalar(iP));

                assert(TC.Joint(iC) == IsJoint(f));

                assert(TP.Joint(iP) == IsJoint(f));


                YC = reshape( ...
                    Y(I,:,Cog,s,d,f),numel(I),M);


                YP = reshape( ...
                    Y(I,:,PS,s,d,f),numel(I),M);


                CurveC = mean(YC,2);

                CurveP = mean(YP,2);


                AUC = mean(IndependentAUC(X(I),YC));


                [PeakC,PeakIndexC] = max(CurveC);

                [PeakP,PeakIndexP] = max(CurveP);


                NumPositive = nnz(CurveP > 0);


                ExpectedC = [ ...
                    AUC, ...
                    PeakC, ...
                    K(I(PeakIndexC)), ...
                    X(I(PeakIndexC))];


                ActualC = [ ...
                    TC.AUC(iC), ...
                    TC.MaxR2(iC), ...
                    TC.KAtMax(iC), ...
                    TC.FractionAtMax(iC)];


                ExpectedP = [ ...
                    PeakP, ...
                    K(I(PeakIndexP)), ...
                    X(I(PeakIndexP)), ...
                    NumPositive, ...
                    NumPositive/numel(I)];


                ActualP = [ ...
                    TP.MaxR2(iP), ...
                    TP.KAtMax(iP), ...
                    TP.FractionAtMax(iP), ...
                    TP.NumPositive(iP), ...
                    TP.FracPositive(iP)];


                E = max([E, ...
                    CompareNumeric(ActualC,ExpectedC,Tol), ...
                    CompareNumeric(ActualP,ExpectedP,Tol)]);


                C = C+13;
            end



%% C. Cross-session summaries

            iS = find( ...
                string(TS.Feature) == ...
                string(FeatureLabels{f}) & ...
                TS.Direction == d);


            assert(isscalar(iS));

            assert(TS.Joint(iS) == IsJoint(f));


            A = mean(reshape( ...
                Y(I,:,Cog,1,d,f),numel(I),M),2);

            B = mean(reshape( ...
                Y(I,:,Cog,2,d,f),numel(I),M),2);


            Expected = [ ...
                corr(tiedrank(A),tiedrank(B), ...
                    'Type','Pearson'), ...
                mean(abs(B-A)), ...
                mean(B-A)];


            Actual = [ ...
                TS.Spearman(iS), ...
                TS.MAD(iS), ...
                TS.Bias(iS)];


            E = max(E,CompareNumeric( ...
                Actual,Expected,Tol));


            C = C+5;
        end
    end

end



function ExpectFailure(F)
% Require rejection of an invalid input.

    Failed = false;


    try

        F();

    catch

        Failed = true;
    end


    assert(Failed, ...
        'An invalid input was unexpectedly accepted.');

end



function ReportPass(t,TestNames,NumChecks,MaxError)
% Report successful completion of a validation test.

    fprintf('Test %02d passed: %s\n',t,TestNames{t});

    fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
        NumChecks(t),MaxError(t));

end