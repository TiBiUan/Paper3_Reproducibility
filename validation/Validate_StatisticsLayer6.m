%% Validate_StatisticsLayer6
%
% Validate Paper3_StatisticsLayer6 using synthetic
% prediction archives for rectangular and smooth
% spectral filtering configurations.
%
% VALIDATION COVERAGE
%
%   1. Output structure and metadata
%   2. Canonical configuration identification
%   3. Atlas and spectral support
%   4. Independent normalized AUC
%   5. Historical integration conventions
%   6. Mean prediction curves
%   7. Cross-session curve agreement
%   8. Configuration-ranking agreement
%   9. Paired baseline contrasts
%  10. Paired within-layer contrasts
%  11. Algebraic contrast identities
%  12. Independent inference and Holm correction
%  13. Realized resampling correction
%  14. Cross-session reporting
%  15. Calibration preservation and independence
%  16. Descriptive behavioral summaries
%  17. Configuration and factor ordering invariance
%  18. Prediction precision
%  19. Invalid inputs and archive pairing
%  20. Optional empirical verification
%
% OPTIONAL INPUT
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing the migrated reference
%       and Layer 6A prediction archives.
%
%       Default: '', skipping empirical validation.
%
% NOTES
%
%   - Synthetic data are generated using a local
%     random stream.
%
%   - The global random state is not modified.
%
%   - All five filtering configurations and eight
%     scientific contrasts are represented.
%
%   - Within-layer contrasts are derived from the
%     prescribed baseline effects.
%
%   - Algebraic consistency is verified across
%     all splits, factors, sessions and directions.
%
%   - EffectiveK and RetainedPower are verified
%     independently of the prediction statistics.
%
%   - Near-zero effects and floating-point ranking
%     sensitivity are handled without rounding
%     production quantities.
%
%   - Empirical verification reconstructs historical
%     statistical expressions without modifying
%     the prediction archives.
%
% DEPENDENCIES
%
%   Paper3_StatisticsLayer6
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
% SEE ALSO
%
%   Validate_StatisticsLayer5,
%   Validate_ComputeAUCContrastStatistics.



%% 1. Initialize validation

TotalTimer = tic;

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(Root,'src')));
addpath(fullfile(Root,'config'));

if ~exist('ValidationOpts','var')
    ValidationOpts = struct();
end

if ~isfield(ValidationOpts,'EmpiricalDataDir')
    ValidationOpts.EmpiricalDataDir = '';
end

Stream = RandStream('mt19937ar','Seed',271828);

Tol = 1e-12;
TolInference = 1e-10;

Alpha = 0.05;
MinAbsDeltaAUC = 0.01;

Passed = false(20,1);
Executed = false(20,1);
NumChecks = zeros(20,1);
MaxError = zeros(20,1);

TestNames = { ...
    'Output structure and metadata'; ...
    'Canonical configuration identification'; ...
    'Atlas and spectral support'; ...
    'Independent normalized AUC'; ...
    'Historical integration conventions'; ...
    'Mean prediction curves'; ...
    'Cross-session curve agreement'; ...
    'Configuration-ranking agreement'; ...
    'Paired baseline contrasts'; ...
    'Paired within-layer contrasts'; ...
    'Algebraic contrast identities'; ...
    'Independent inference and Holm correction'; ...
    'Realized resampling correction'; ...
    'Cross-session reporting'; ...
    'Calibration preservation and independence'; ...
    'Descriptive behavioral summaries'; ...
    'Configuration and factor ordering invariance'; ...
    'Prediction precision'; ...
    'Invalid inputs and archive pairing'; ...
    'Optional empirical verification'};



%% 2. Define synthetic validation dimensions

S = 60;
M = 100;
J = 3;

R = 216;

K = [5:2:215,216]';
X = K/R;

NK = numel(K);

NumConfigurations = 5;
NumSmoothConfigurations = 4;
NumContrasts = 8;
NumHypotheses = 32;

FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};

SessionNames = {'REST1','REST2'};
DirectionNames = {'low','high'};

Cog = 2;
PS = 3;

SubjectIndices = (1:S)';
RegionIndices = [1:108,136:243];

Lambda = logspace(-4,4,25);

FilterMethods = { ...
    'heat','heat','regularized','regularized'};

FilterCriteria = { ...
    'indices','power','indices','power'};

FilterLabels = { ...
    'Heat_Indices', ...
    'Heat_Power', ...
    'Regularized_Indices', ...
    'Regularized_Power'};

ExpectedFields = [{'Rectangular_NFD'},FilterLabels];

ExpectedNames = { ...
    'Rectangular NFD', ...
    'Heat Indices', ...
    'Heat Power', ...
    'Regularized Indices', ...
    'Regularized Power'};

ExpectedIdentifiers = { ...
    'NormalizedFiberDensity','Layer6A'};

ExpectedPairs = [ ...
    1,2; ...
    1,3; ...
    1,4; ...
    1,5; ...
    2,3; ...
    4,5; ...
    2,4; ...
    3,5];

ExpectedComparisons = cell(1,NumContrasts);

for c = 1:NumContrasts

    ExpectedComparisons{c} = sprintf('%s_minus_%s', ...
        ExpectedFields{ExpectedPairs(c,2)}, ...
        ExpectedFields{ExpectedPairs(c,1)});

end

fprintf('\nLayer 6 statistical validation\n');
fprintf('Participants: %d\n',S);
fprintf('Outer partitions: %d\n',M);
fprintf('Inner folds: %d\n',J);
fprintf('Regions: %d\n',R);
fprintf('Spectral cutoffs: %d\n',NK);
fprintf('Prediction archives: 2\n');
fprintf('Filtering configurations: %d\n',NumConfigurations);
fprintf('Scientific contrasts: %d\n',NumContrasts);
fprintf('Primary hypotheses: %d\n\n',NumHypotheses);



%% 3. Construct synthetic prediction partitions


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


%% 3.3. Configuration metadata

Cfg = struct();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.NumRegions = R;

Cfg.Atlas.NumRegionsFull = 274;

Cfg.Atlas.RegionIndices = RegionIndices;

Cfg.Tasks.Names = SessionNames;

Cfg.Tasks.NumRuns = [2,2];

Cfg.Tasks.NumTimePoints = [1194,1194];

Cfg.Data.TR = 0.72;

Cfg.Data.ScrubbingThreshold = 0.5;

Cfg.Prediction.NumOuterSplits = M;

Cfg.Prediction.NumInnerFolds = J;

Cfg.Prediction.LeftOutFraction = 0.2;

Cfg.Prediction.Lambda = Lambda;



%% 4. Construct synthetic prediction archives


%% 4.1. Rectangular reference prediction curves

YReference = 0.04 ...
    +0.025*randn(Stream,NK,M,4,2,2);

YReference = YReference+reshape( ...
    0.05*sin(pi*X),NK,1,1,1,1);

YReference(:,:,PS,:,:) = ...
    reshape(0.04*cos(pi*X)-0.01,NK,1,1,1,1) ...
    +0.01*randn(Stream,NK,M,1,2,2);

YReference(:,:,:,2,1) = ...
    YReference(:,:,:,2,1)+0.006;

YReference(:,:,:,1,2) = ...
    YReference(:,:,:,1,2)-0.004;


%% 4.2. Prescribe baseline effects

% Dimensions:
%
%   Configuration x Session x Direction.
%
% Configuration 1 is the rectangular reference.

PrescribedEffects = zeros(5,2,2);

% Low-pass effects.

PrescribedEffects(:,:,1) = [ ...
    0.000, 0.000; ...
    0.030, 0.025; ...
    0.045, 0.040; ...
    0.005, 0.006; ...
    0.025,-0.015];

% High-pass effects.

PrescribedEffects(:,:,2) = [ ...
     0.000, 0.000; ...
    -0.020,-0.025; ...
    -0.015,-0.020; ...
     0.025, 0.030; ...
     0.040, 0.045];

% Derive the eight scientific contrast effects
% from the five configuration-level effects.

PrescribedContrastEffects = zeros(8,2,2);

for c = 1:8

    a = ExpectedPairs(c,1);

    b = ExpectedPairs(c,2);

    PrescribedContrastEffects(c,:,:) = ...
        PrescribedEffects(b,:,:) ...
        -PrescribedEffects(a,:,:);

end

PrescribedRetained = logical([ ...
    1,1; ...
    1,1; ...
    0,1; ...
    0,1; ...
    1,0; ...
    0,1; ...
    1,1; ...
    1,1]);

PrescribedReplicated = logical([ ...
    1,1; ...
    1,1; ...
    1,1; ...
    0,1; ...
    1,1; ...
    0,1; ...
    1,1; ...
    1,1]);


%% 4.3. Construct smooth filtering predictions

YFilter = zeros(NK,M,4,2,2,4);

for p = 1:4

    Y = YReference;

    % Non-Cognition prediction curves.

    for b = [1,3,4]

        for s = 1:2

            for d = 1:2

                Offset = ...
                    0.002*b*p ...
                    -0.003*d ...
                    +0.001*s;

                Shape = ...
                    0.003*p*sin(p*pi*X/2);

                Noise = ...
                    0.002*randn(Stream,NK,M);

                Y(:,:,b,s,d) = ...
                    YReference(:,:,b,s,d) ...
                    +Offset+Shape+Noise;

            end

        end

    end

    % Cognition prediction curves.

    for s = 1:2

        for d = 1:2

            Shape = sin(p*pi*X/2);

            Shape = Shape ...
                -IndependentAUC(X,Shape);

            Shape = 0.004*p*Shape;

            Noise = randn(Stream,1,M);

            Noise = Noise-mean(Noise);

            Noise = 0.001*Noise/std(Noise);

            Y(:,:,Cog,s,d) = ...
                YReference(:,:,Cog,s,d) ...
                +PrescribedEffects(p+1,s,d) ...
                +Shape+Noise;

        end

    end

    YFilter(:,:,:,:,:,p) = Y;

end


%% 4.4. Construct descriptive calibration arrays

% Synthetic calibration quantities are deliberately
% distinct across configurations, sessions and
% directions.
%
% These arrays are not intended to reproduce the
% physical calibration of the production filters.

EffectiveK = zeros(NK,2,2,4);

RetainedPower = zeros(NK,2,2,4);

for p = 1:4

    for s = 1:2

        for d = 1:2

            ExponentK = ...
                0.8+0.15*p+0.03*s+0.02*d;

            ExponentPower = ...
                0.5+0.20*p+0.04*s+0.03*d;

            if d == 1

                Coordinate = X;

            else

                Coordinate = 1-X;

            end

            EffectiveK(:,s,d,p) = ...
                R*Coordinate.^ExponentK;

            RetainedPower(:,s,d,p) = ...
                Coordinate.^ExponentPower;

        end

    end

end


%% 4.5. Assemble the reference archive

ReferenceArchive = BuildArchive( ...
    YReference,PredOpts,Cfg,K, ...
    FactorNames,SubjectIndices);

ReferenceArchive.Results.PropertyIndex = 3;

ReferenceArchive.Results.PropertyName = ...
    'NormalizedFiberDensity';


%% 4.6. Assemble the smooth filter archive

FilterArchive = BuildArchive( ...
    YFilter,PredOpts,Cfg,K, ...
    FactorNames,SubjectIndices);

FilterArchive.Results.Layer = '6A';

FilterArchive.Results.FilterMethods = FilterMethods;

FilterArchive.Results.FilterCriteria = FilterCriteria;

FilterArchive.Results.FilterLabels = FilterLabels;

FilterArchive.Results.EffectiveK = EffectiveK;

FilterArchive.Results.RetainedPower = RetainedPower;



%% 5. Execute the production function

AnalysisTimer = tic;

Stats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,FilterArchive, ...
    Alpha,MinAbsDeltaAUC);

AnalysisTime = toc(AnalysisTimer);

fprintf('Initial statistical analysis: %.4f seconds\n\n', ...
    AnalysisTime);



%% 6. Test 1: Output structure and metadata

t = 1;
Executed(t) = true;

RequiredFields = { ...
    'Metadata', ...
    'ConfigurationFields', ...
    'ConfigurationNames', ...
    'ArchiveIdentifiers', ...
    'ConfigurationMetadata', ...
    'ReferenceIndex', ...
    'ReferencePropertyIndex', ...
    'ReferencePropertyName', ...
    'SmoothConfigurationIndices', ...
    'FilterMethods', ...
    'FilterCriteria', ...
    'FilterLabels', ...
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
    'ReferenceAUC', ...
    'FilterAUC', ...
    'EffectiveK', ...
    'RetainedPower', ...
    'ContrastPairs', ...
    'ContrastDifferences', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2', ...
    'ContrastSameSign', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'RankingRho', ...
    'ComparisonNames', ...
    'ContrastNames', ...
    'ContrastTypes', ...
    'ContrastUnits', ...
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

assert(isstruct(Stats) && isscalar(Stats));

assert(all(isfield(Stats,RequiredFields)));

ExpectedMetadata = struct( ...
    'FormatVersion',1, ...
    'Layer',6, ...
    'LayerName', ...
        'Spectral filter shape and bandwidth matching', ...
    'PredictionMetric','R2', ...
    'PrimaryFactor','Cognition', ...
    'NumArchives',2, ...
    'NumConfigurations',5, ...
    'NumSmoothConfigurations',4, ...
    'NumScientificContrasts',8, ...
    'NumBaselineContrasts',4, ...
    'NumWithinLayerContrasts',4, ...
    'NumHypotheses',32, ...
    'NumCrossSessionComparisons',16, ...
    'IntegrationConvention', ...
        'Nominal spectral fractions', ...
    'PredictionIntegrationPrecision','double', ...
    'CalibrationUsedForIntegration',false, ...
    'CalibrationUsedForInference',false, ...
    'CalibrationConfigurationIndices',2:5, ...
    'AtlasScale',3, ...
    'IsCortexOnly',true, ...
    'ReferencePropertyIndex',3, ...
    'ReferencePropertyName','NormalizedFiberDensity', ...
    'ReferenceConfiguration','Rectangular_NFD', ...
    'PairingVerified',true, ...
    'Alpha',Alpha, ...
    'MinAbsDeltaAUC',MinAbsDeltaAUC);

Fields = fieldnames(ExpectedMetadata);

for f = 1:numel(Fields)

    Field = Fields{f};

    assert(isequal( ...
        Stats.Metadata.(Field), ...
        ExpectedMetadata.(Field)));

end

DimensionChecks = { ...
    'AUC',[M,4,2,2,5]; ...
    'MeanAUC',[4,2,2,5]; ...
    'MeanCurves',[NK,4,2,2,5]; ...
    'ReferenceAUC',[M,4,2,2]; ...
    'FilterAUC',[M,4,2,2,4]; ...
    'EffectiveK',[NK,2,2,4]; ...
    'RetainedPower',[NK,2,2,4]; ...
    'ContrastPairs',[8,2]; ...
    'ContrastDifferences',[M,4,2,2,8]; ...
    'ContrastEffectREST1',[4,2,8]; ...
    'ContrastEffectREST2',[4,2,8]; ...
    'ContrastSameSign',[4,2,8]; ...
    'CurveSpearman',[4,2,5]; ...
    'CurvePearson',[4,2,5]; ...
    'CurveMAD',[4,2,5]; ...
    'CurveBias',[4,2,5]; ...
    'RankingRho',[4,2]};

for f = 1:size(DimensionChecks,1)

    Field = DimensionChecks{f,1};

    ExpectedSize = DimensionChecks{f,2};

    assert(isequal( ...
        size(Stats.(Field)),ExpectedSize));

end

assert(isequal(Stats.FactorNames,FactorNames));

assert(isequal(Stats.SessionNames,SessionNames));

assert(isequal(Stats.DirectionNames,DirectionNames));

assert(isequal(Stats.SubjectIndices,SubjectIndices));

assert(Stats.Tests.NumContrasts == 32);

assert(numel(Stats.CrossSessionFindings) == 16);

assert(height(Stats.ContrastMetadata) == 32);

assert(numel(Stats.ArchiveInfo) == 2);

assert(Stats.Alpha == Alpha);

assert(Stats.MinAbsDeltaAUC == MinAbsDeltaAUC);

NumChecks(t) = numel(RequiredFields) ...
    +numel(Fields)+size(DimensionChecks,1)+11;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 7. Test 2: Canonical configuration identification

t = 2;
Executed(t) = true;

assert(isequal( ...
    Stats.ConfigurationFields,ExpectedFields));

assert(isequal( ...
    Stats.ConfigurationNames,ExpectedNames));

assert(isequal( ...
    Stats.ArchiveIdentifiers,ExpectedIdentifiers));

assert(isequal(Stats.FilterMethods,FilterMethods));

assert(isequal(Stats.FilterCriteria,FilterCriteria));

assert(isequal(Stats.FilterLabels,FilterLabels));

assert(Stats.ReferenceIndex == 1);

assert(isequal(Stats.SmoothConfigurationIndices,2:5));

assert(isequal(Stats.ContrastPairs,ExpectedPairs));

assert(isequal( ...
    Stats.ComparisonNames,ExpectedComparisons));

ExpectedTypes = [ ...
    repmat({'Baseline'},1,4), ...
    repmat({'WithinLayer'},1,4)];

assert(isequal(Stats.ContrastTypes,ExpectedTypes));

assert(isequal(Stats.ContrastUnits, ...
    repmat({'Normalized AUC'},1,8)));

T = Stats.ConfigurationMetadata;

assert(height(T) == 5);

assert(isequal(T.ConfigurationIndex,(1:5)'));

assert(isequal( ...
    T.ConfigurationField,string(ExpectedFields(:))));

assert(isequal( ...
    T.ConfigurationName,string(ExpectedNames(:))));

assert(isequal(T.IsReference,[true;false(4,1)]));

assert(isequal(T.ArchiveIndex,[1;2;2;2;2]));

assert(isequal(T.ArchiveIdentifier,string({ ...
    'NormalizedFiberDensity'; ...
    'Layer6A';'Layer6A';'Layer6A';'Layer6A'})));

assert(isequal(T.PropertyIndex,3*ones(5,1)));

assert(isequal(T.FilterMethod,string( ...
    [{'rectangular'},FilterMethods]')));

assert(isequal(T.FilterCriterion,string( ...
    [{'indices'},FilterCriteria]')));

assert(isequal(T.CalibrationIndex,[0;1;2;3;4]));

NumChecks(t) = 23;

A = Stats.ArchiveInfo{1};

B = Stats.ArchiveInfo{2};

assert(A.IsReference);

assert(~B.IsReference);

assert(A.NumConfigurations == 1);

assert(B.NumConfigurations == 4);

assert(A.PropertyIndex == 3);

assert(B.PropertyIndex == 3);

assert(strcmp(A.PropertyName,'NormalizedFiberDensity'));

assert(strcmp(B.PropertyName,'NormalizedFiberDensity'));

assert(strcmp(A.ArchiveIdentifier,ExpectedIdentifiers{1}));

assert(strcmp(B.ArchiveIdentifier,ExpectedIdentifiers{2}));

assert(strcmp(B.Layer,'6A'));

assert(isequal(A.ConfigurationFields,ExpectedFields(1)));

assert(isequal(B.ConfigurationFields,FilterLabels));

assert(isequal(A.ConfigurationNames,ExpectedNames(1)));

assert(isequal(B.ConfigurationNames,ExpectedNames(2:5)));

assert(isequal(B.FilterMethods,FilterMethods));

assert(isequal(B.FilterCriteria,FilterCriteria));

assert(isequal(B.FilterLabels,FilterLabels));

NumChecks(t) = NumChecks(t)+18;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 8. Test 3: Atlas and spectral support

t = 3;
Executed(t) = true;

assert(Stats.NumRegions == R);

assert(Stats.ReferencePropertyIndex == 3);

assert(strcmp(Stats.ReferencePropertyName, ...
    'NormalizedFiberDensity'));

assert(isequal(Stats.KValues,K));

assert(isequal(Stats.SpectralFractions,X));

assert(numel(X) == 107);

assert(X(1) == 5/216);

assert(X(end) == 1);

assert(all(diff(K(1:end-1)) == 2));

assert(K(end)-K(end-1) == 1);

NumChecks(t) = 10;

for p = 1:2

    A = Stats.ArchiveInfo{p};

    assert(A.Scale == 3);

    assert(A.IsCortexOnly);

    assert(A.NumRegions == R);

    assert(A.NumCutoffs == NK);

    assert(isequal( ...
        double(A.RegionIndices(:)), ...
        double(RegionIndices(:))));

    assert(isequal(double(A.KValues(:)),K));

    E = CompareNumeric( ...
        double(A.ActualSpectralFractions(:)),X,Tol);

    MaxError(t) = max(MaxError(t),E);

    NumChecks(t) = NumChecks(t)+7;

end

fprintf('Spectral integration bounds: [%.12g, %.12g]\n', ...
    X(1),X(end));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 9. Test 4: Independent normalized AUC

t = 4;
Executed(t) = true;

YAll = cat(6,YReference,YFilter);

ExpectedAUC = zeros(M,4,2,2,5);

for p = 1:5

    for b = 1:4

        for s = 1:2

            for d = 1:2

                ExpectedAUC(:,b,s,d,p) = ...
                    IndependentAUC( ...
                        X,YAll(:,:,b,s,d,p))';

            end

        end

    end

end

ExpectedMeanAUC = reshape( ...
    sum(ExpectedAUC,1)/M,4,2,2,5);

E1 = CompareNumeric( ...
    Stats.AUC,ExpectedAUC,Tol);

E2 = CompareNumeric( ...
    Stats.MeanAUC,ExpectedMeanAUC,Tol);

E3 = CompareNumeric( ...
    Stats.ReferenceAUC,ExpectedAUC(:,:,:,:,1),Tol);

E4 = CompareNumeric( ...
    Stats.FilterAUC,ExpectedAUC(:,:,:,:,2:5),Tol);

MaxError(t) = max([E1,E2,E3,E4]);

NumChecks(t) = numel(ExpectedAUC) ...
    +numel(ExpectedMeanAUC) ...
    +numel(Stats.ReferenceAUC) ...
    +numel(Stats.FilterAUC);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 10. Test 5: Historical integration conventions

t = 5;
Executed(t) = true;

HistoricalReferenceAUC = reshape( ...
    trapz(X,double(YReference),1)/(X(end)-X(1)), ...
    M,4,2,2);

HistoricalFilterAUC = reshape( ...
    trapz(X,double(YFilter),1)/(X(end)-X(1)), ...
    M,4,2,2,4);

HistoricalAUC = cat(5, ...
    HistoricalReferenceAUC,HistoricalFilterAUC);

HistoricalKAUC = reshape( ...
    trapz(K,double(YAll),1)/(K(end)-K(1)), ...
    M,4,2,2,5);

E1 = CompareNumeric( ...
    Stats.AUC,HistoricalAUC,Tol);

E2 = CompareNumeric( ...
    Stats.AUC,HistoricalKAUC,Tol);

% Verify the nonuniform terminal spectral step.

TerminalOnly = zeros(NK,1);

TerminalOnly(end) = 1;

ActualTerminalAUC = IndependentAUC(X,TerminalOnly);

ExpectedTerminalAUC = ...
    (X(end)-X(end-1))/(2*(X(end)-X(1)));

UniformTerminalAUC = IndependentAUC( ...
    linspace(X(1),X(end),NK)',TerminalOnly);

E3 = CompareNumeric( ...
    ActualTerminalAUC,ExpectedTerminalAUC,Tol);

assert(abs( ...
    ActualTerminalAUC-UniformTerminalAUC)>1e-4);

MaxError(t) = max([E1,E2,E3]);

NumChecks(t) = 2*numel(HistoricalAUC)+2;

fprintf('Historical K/216 integration error: %.12g\n',E1);

fprintf('Historical K integration error: %.12g\n',E2);

fprintf('Terminal-only actual AUC: %.12g\n', ...
    ActualTerminalAUC);

fprintf('Terminal-only uniform AUC: %.12g\n', ...
    UniformTerminalAUC);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 11. Test 6: Mean prediction curves

t = 6;
Executed(t) = true;

ExpectedCurves = reshape( ...
    mean(double(YAll),2),NK,4,2,2,5);

MaxError(t) = CompareNumeric( ...
    Stats.MeanCurves,ExpectedCurves,Tol);

NumChecks(t) = numel(ExpectedCurves);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 12. Test 7: Cross-session curve agreement

t = 7;
Executed(t) = true;

ExpectedSpearman = nan(4,2,5);

ExpectedPearson = nan(4,2,5);

ExpectedMAD = nan(4,2,5);

ExpectedBias = nan(4,2,5);

for b = 1:4

    for d = 1:2

        for p = 1:5

            A = ExpectedCurves(:,b,1,d,p);

            B = ExpectedCurves(:,b,2,d,p);

            ExpectedSpearman(b,d,p) = corr( ...
                A,B,'Type','Spearman');

            ExpectedPearson(b,d,p) = corr( ...
                A,B,'Type','Pearson');

            ExpectedMAD(b,d,p) = mean(abs(B-A));

            ExpectedBias(b,d,p) = mean(B-A);

        end

    end

end

MaxError(t) = max([ ...
    CompareNumeric( ...
        Stats.CurveSpearman,ExpectedSpearman,Tol), ...
    CompareNumeric( ...
        Stats.CurvePearson,ExpectedPearson,Tol), ...
    CompareNumeric( ...
        Stats.CurveMAD,ExpectedMAD,Tol), ...
    CompareNumeric( ...
        Stats.CurveBias,ExpectedBias,Tol)]);

NumChecks(t) = 4*numel(ExpectedSpearman);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 13. Test 8: Configuration-ranking agreement


%% 13.1. Independently reconstruct ranking correlations

t = 8;
Executed(t) = true;

ExpectedRanking = nan(4,2);

for b = 1:4

    for d = 1:2

        A = reshape(Stats.MeanAUC(b,1,d,:),[],1);

        B = reshape(Stats.MeanAUC(b,2,d,:),[],1);

        ExpectedRanking(b,d) = ...
            IndependentRanking(A,B);

    end

end

MaxError(t) = CompareNumeric( ...
    Stats.RankingRho,ExpectedRanking,Tol);

NumChecks(t) = numel(ExpectedRanking);


%% 13.2. Exact ties between configurations

TiedArchive = FilterArchive;

TiedArchive.Results.R2(:,:,:,:,:,2) = ...
    TiedArchive.Results.R2(:,:,:,:,:,1);

TiedStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,TiedArchive, ...
    Alpha,MinAbsDeltaAUC);

NumTiedVectors = 0;

for b = 1:4

    for d = 1:2

        A = reshape(TiedStats.MeanAUC(b,1,d,:),[],1);

        B = reshape(TiedStats.MeanAUC(b,2,d,:),[],1);

        assert(A(2) == A(3));

        assert(B(2) == B(3));

        RankA = tiedrank(A);

        RankB = tiedrank(B);

        assert(RankA(2) == RankA(3));

        assert(RankB(2) == RankB(3));

        E = CompareNumeric( ...
            TiedStats.RankingRho(b,d), ...
            IndependentRanking(A,B),Tol);

        MaxError(t) = max(MaxError(t),E);

        NumTiedVectors = NumTiedVectors+2;

        NumChecks(t) = NumChecks(t)+5;

    end

end


%% 13.3. Constant configuration-ranking vectors

ConstantArchive = FilterArchive;

ConstantArchive.Results.R2 = ...
    repmat(YReference,[1,1,1,1,1,4]);

ConstantStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,ConstantArchive, ...
    Alpha,MinAbsDeltaAUC);

assert(all(isnan(ConstantStats.RankingRho(:))));

assert(all(ConstantStats.Tests.P == 1));

assert(all(ConstantStats.Tests.PHolm == 1));

assert(~any( ...
    [ConstantStats.CrossSessionFindings.Replicated]));

assert(~any( ...
    [ConstantStats.CrossSessionFindings.RetainInMainText]));

NumChecks(t) = NumChecks(t)+104;

fprintf('Ranking vectors with prescribed ties: %d\n', ...
    NumTiedVectors);

fprintf('Constant ranking vectors correctly undefined: 8\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 14. Test 9: Paired baseline contrasts

t = 9;
Executed(t) = true;

ExpectedDifferences = zeros(M,4,2,2,8);

for c = 1:8

    a = ExpectedPairs(c,1);

    b = ExpectedPairs(c,2);

    ExpectedDifferences(:,:,:,:,c) = ...
        ExpectedAUC(:,:,:,:,b) ...
        -ExpectedAUC(:,:,:,:,a);

end

MaxError(t) = CompareNumeric( ...
    Stats.ContrastDifferences(:,:,:,:,1:4), ...
    ExpectedDifferences(:,:,:,:,1:4),Tol);

NumChecks(t) = numel( ...
    ExpectedDifferences(:,:,:,:,1:4));

[C,E] = CheckContrastMetadata( ...
    Stats,ExpectedAUC,ExpectedDifferences, ...
    ExpectedPairs,ExpectedComparisons,1:4,Tol);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max(MaxError(t),E);

fprintf('Baseline scientific contrasts: 4\n');

fprintf('Baseline hypotheses: 16\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 15. Test 10: Paired within-layer contrasts

t = 10;
Executed(t) = true;

MaxError(t) = CompareNumeric( ...
    Stats.ContrastDifferences(:,:,:,:,5:8), ...
    ExpectedDifferences(:,:,:,:,5:8),Tol);

NumChecks(t) = numel( ...
    ExpectedDifferences(:,:,:,:,5:8));

[C,E] = CheckContrastMetadata( ...
    Stats,ExpectedAUC,ExpectedDifferences, ...
    ExpectedPairs,ExpectedComparisons,5:8,Tol);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max(MaxError(t),E);

fprintf('Within-layer scientific contrasts: 4\n');

fprintf('Within-layer hypotheses: 16\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 16. Test 11: Algebraic contrast identities


%% 16.1. Split-wise algebraic identities

t = 11;
Executed(t) = true;

D = Stats.ContrastDifferences;

IdentityErrors = zeros(5,1);

% Heat: Power minus Indices.

IdentityErrors(1) = CompareNumeric( ...
    D(:,:,:,:,5), ...
    D(:,:,:,:,2)-D(:,:,:,:,1),Tol);

% Regularized: Power minus Indices.

IdentityErrors(2) = CompareNumeric( ...
    D(:,:,:,:,6), ...
    D(:,:,:,:,4)-D(:,:,:,:,3),Tol);

% Indices: Regularized minus Heat.

IdentityErrors(3) = CompareNumeric( ...
    D(:,:,:,:,7), ...
    D(:,:,:,:,3)-D(:,:,:,:,1),Tol);

% Power: Regularized minus Heat.

IdentityErrors(4) = CompareNumeric( ...
    D(:,:,:,:,8), ...
    D(:,:,:,:,4)-D(:,:,:,:,2),Tol);

% Closed-loop identity.

IdentityErrors(5) = CompareNumeric( ...
    D(:,:,:,:,5)+D(:,:,:,:,8), ...
    D(:,:,:,:,7)+D(:,:,:,:,6),Tol);

NumChecks(t) = 5*numel(D(:,:,:,:,1));

MaxError(t) = max(IdentityErrors);


%% 16.2. Mean-effect algebraic identities

for s = 1:2

    if s == 1

        E = Stats.ContrastEffectREST1;

    else

        E = Stats.ContrastEffectREST2;

    end

    CurrentErrors = [ ...
        CompareNumeric( ...
            E(:,:,5),E(:,:,2)-E(:,:,1),Tol); ...
        CompareNumeric( ...
            E(:,:,6),E(:,:,4)-E(:,:,3),Tol); ...
        CompareNumeric( ...
            E(:,:,7),E(:,:,3)-E(:,:,1),Tol); ...
        CompareNumeric( ...
            E(:,:,8),E(:,:,4)-E(:,:,2),Tol); ...
        CompareNumeric( ...
            E(:,:,5)+E(:,:,8), ...
            E(:,:,7)+E(:,:,6),Tol)];

    MaxError(t) = max([MaxError(t);CurrentErrors]);

    NumChecks(t) = NumChecks(t)+5*numel(E(:,:,1));

end


%% 16.3. Prescribed configuration and contrast effects

ActualEffects = zeros(5,2,2);

ActualContrastEffects = zeros(8,2,2);

for s = 1:2

    for d = 1:2

        for p = 1:5

            ActualEffects(p,s,d) = mean( ...
                Stats.AUC(:,Cog,s,d,p) ...
                -Stats.AUC(:,Cog,s,d,1));

        end

        for c = 1:8

            ActualContrastEffects(c,s,d) = mean( ...
                Stats.ContrastDifferences(:,Cog,s,d,c));

        end

    end

end

E1 = CompareNumeric( ...
    ActualEffects,PrescribedEffects,Tol);

E2 = CompareNumeric( ...
    ActualContrastEffects, ...
    PrescribedContrastEffects,Tol);

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t) ...
    +numel(PrescribedEffects) ...
    +numel(PrescribedContrastEffects);

fprintf('Heat cutoff identity error: %.12g\n', ...
    IdentityErrors(1));

fprintf('Regularized cutoff identity error: %.12g\n', ...
    IdentityErrors(2));

fprintf('Indices filter identity error: %.12g\n', ...
    IdentityErrors(3));

fprintf('Power filter identity error: %.12g\n', ...
    IdentityErrors(4));

fprintf('Closed-loop identity error: %.12g\n', ...
    IdentityErrors(5));

fprintf('Prescribed configuration effect error: %.12g\n',E1);

fprintf('Prescribed contrast effect error: %.12g\n',E2);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 17. Test 12: Independent inference and Holm correction

t = 12;
Executed(t) = true;

Correction = 1/M+mean(NumTest./NumTrain);

[C,E,ExpectedP,ExpectedPHolm] = CheckInferenceFamily( ...
    Stats,ExpectedDifferences,Correction, ...
    Alpha,TolInference);

NumChecks(t) = C;

MaxError(t) = E;

assert(Stats.Tests.NumContrasts == 32);

assert(strcmp(Stats.Tests.CorrectionMethod,'Holm'));

assert(isequal( ...
    Stats.Tests.Significant,ExpectedPHolm<Alpha));

NumChecks(t) = NumChecks(t)+3;

fprintf('Independent raw p-value error: %.12g\n', ...
    max(abs(Stats.Tests.P-ExpectedP)));

fprintf('Independent Holm p-value error: %.12g\n', ...
    max(abs(Stats.Tests.PHolm-ExpectedPHolm)));

fprintf('Holm correction family size: 32\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 18. Test 13: Realized resampling correction

t = 13;
Executed(t) = true;

RealizedRatio = mean(NumTest./NumTrain);

RealizedCorrection = 1/M+RealizedRatio;

NominalCorrection = 1/M+0.25;

E1 = CompareNumeric( ...
    Stats.TestTrainRatio,RealizedRatio,Tol);

E2 = CompareNumeric( ...
    Stats.CorrectionFactor,RealizedCorrection,Tol);

E3 = CompareNumeric( ...
    Stats.Tests.Correction,RealizedCorrection,Tol);

assert(isequal(Stats.Resampling.NumTrain(:),NumTrain));

assert(isequal(Stats.Resampling.NumTest(:),NumTest));

NumChecks(t) = 2*M+3;

[C,E4,RealizedP,RealizedHolm] = CheckInferenceFamily( ...
    Stats,Stats.ContrastDifferences, ...
    RealizedCorrection,Alpha,TolInference);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max([E1,E2,E3,E4]);

NominalP = zeros(32,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:8

            h = h+1;

            D = Stats.ContrastDifferences(:,Cog,s,d,c);

            Nominal = IndependentInference( ...
                D,NominalCorrection,Alpha);

            NominalP(h) = Nominal.P;

        end

    end

end

NominalHolm = IndependentHolm(NominalP);

RelativeSEChange = 100*( ...
    sqrt(RealizedCorrection/NominalCorrection)-1);

NumChangedDecisions = nnz( ...
    (NominalHolm<Alpha)~=(RealizedHolm<Alpha));

fprintf('Realized test/train ratio: %.12g\n', ...
    RealizedRatio);

fprintf('Nominal correction: %.12g\n', ...
    NominalCorrection);

fprintf('Realized correction: %.12g\n', ...
    RealizedCorrection);

fprintf('Relative SE change: %.8f %%\n', ...
    RelativeSEChange);

fprintf('Maximum raw p-value change: %.12g\n', ...
    max(abs(NominalP-RealizedP)));

fprintf('Maximum Holm p-value change: %.12g\n', ...
    max(abs(NominalHolm-RealizedHolm)));

fprintf('Changed significance decisions: %d\n', ...
    NumChangedDecisions);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 19. Test 14: Cross-session reporting


%% 19.1. Independently reconstruct reporting criteria

t = 14;
Executed(t) = true;

[C,E,ExpectedReplicated,ExpectedRetained, ...
    NumNearZeroComparisons] = CheckReporting( ...
    Stats,ExpectedDifferences, ...
    Alpha,MinAbsDeltaAUC,Tol);

NumChecks(t) = C;

MaxError(t) = E;

assert(isequal(ExpectedRetained,PrescribedRetained));

assert(isequal( ...
    ExpectedReplicated,PrescribedReplicated));

assert(nnz(ExpectedRetained) == 12);

assert(nnz(ExpectedReplicated) == 14);

NumChecks(t) = NumChecks(t)+34;


%% 19.2. Verify descriptive effects

ExpectedREST1 = reshape( ...
    mean(ExpectedDifferences(:,:,1,:,:),1),4,2,8);

ExpectedREST2 = reshape( ...
    mean(ExpectedDifferences(:,:,2,:,:),1),4,2,8);

E1 = CompareNumeric( ...
    Stats.ContrastEffectREST1,ExpectedREST1,Tol);

E2 = CompareNumeric( ...
    Stats.ContrastEffectREST2,ExpectedREST2,Tol);

Resolved = abs(ExpectedREST1)>Tol ...
    &abs(ExpectedREST2)>Tol;

ExpectedSameSign = ...
    (ExpectedREST1>0 & ExpectedREST2>0) ...
    |(ExpectedREST1<0 & ExpectedREST2<0);

assert(isequal( ...
    Stats.ContrastSameSign(Resolved), ...
    ExpectedSameSign(Resolved)));

StoredSameSign = ...
    (Stats.ContrastEffectREST1>0 ...
    &Stats.ContrastEffectREST2>0) ...
    |(Stats.ContrastEffectREST1<0 ...
    &Stats.ContrastEffectREST2<0);

assert(isequal(Stats.ContrastSameSign,StoredSameSign));

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t) ...
    +2*numel(ExpectedREST1) ...
    +nnz(Resolved)+numel(StoredSameSign);


%% 19.3. Verify reporting threshold independence

StrictStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,FilterArchive,Alpha,0.1);

assert(isequaln(StrictStats.Tests,Stats.Tests));

assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Stats.CrossSessionFindings.Replicated]));

assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));

NumChecks(t) = NumChecks(t)+33;


%% 19.4. Verify exact and near-equivalent configurations

% Introduce exact equivalence between Heat Indices
% and Heat Power.

EqualArchive = FilterArchive;

EqualArchive.Results.R2(:,:,:,:,:,2) = ...
    EqualArchive.Results.R2(:,:,:,:,:,1);

EqualStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,EqualArchive, ...
    Alpha,MinAbsDeltaAUC);

EqualD = EqualStats.ContrastDifferences(:,:,:,:,5);

assert(all(EqualD(:) == 0));

Indices = find( ...
    EqualStats.ContrastMetadata.ContrastIndex == 5);

assert(numel(Indices) == 4);

for h = reshape(Indices,1,[])

    T = EqualStats.Tests.Results(h).Statistics;

    assert(T.MeanDifference == 0);

    assert(T.VarianceDifference == 0);

    assert(T.SE == 0);

    assert(T.T == 0);

    assert(T.P == 1);

    assert(all(T.CI == 0));

    assert(EqualStats.Tests.PHolm(h) == 1);

    assert(~EqualStats.Tests.Significant(h));

    NumChecks(t) = NumChecks(t)+8;

end

for d = 1:2

    i = FindCrossSession( ...
        EqualStats.CrossSessionFindings, ...
        ExpectedComparisons{5},DirectionNames{d});

    F = EqualStats.CrossSessionFindings(i);

    assert(~F.SameDirection);

    assert(~F.Replicated);

    assert(~F.RetainInMainText);

    NumChecks(t) = NumChecks(t)+3;

end

NumChecks(t) = NumChecks(t)+numel(EqualD)+1;

% Introduce a negligible but nonzero difference.

NearEffect = 1e-9;

NearArchive = EqualArchive;

NearArchive.Results.R2(:,:,:,:,:,2) = ...
    NearArchive.Results.R2(:,:,:,:,:,2)+NearEffect;

NearStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,NearArchive, ...
    Alpha,MinAbsDeltaAUC);

NearD = NearStats.ContrastDifferences(:,:,:,:,5);

E = CompareNumeric( ...
    NearD,NearEffect*ones(size(NearD)),Tol);

MaxError(t) = max(MaxError(t),E);

NumChecks(t) = NumChecks(t)+numel(NearD);

for d = 1:2

    i = FindCrossSession( ...
        NearStats.CrossSessionFindings, ...
        ExpectedComparisons{5},DirectionNames{d});

    F = NearStats.CrossSessionFindings(i);

    assert(F.SameDirection);

    assert(~F.LargeEnough_REST1);

    assert(~F.LargeEnough_REST2);

    assert(~F.RetainInMainText);

    NumChecks(t) = NumChecks(t)+4;

end

fprintf('Comparisons involving near-zero effects: %d\n', ...
    NumNearZeroComparisons);

fprintf('Matched cross-session comparisons: %d\n', ...
    numel(Stats.CrossSessionFindings));

fprintf('Replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('Retained comparisons: %d\n', ...
    nnz(ExpectedRetained));

fprintf('Exact-equivalence hypotheses verified: 4\n');

fprintf('Near-equivalence prescribed effect: %.12g\n', ...
    NearEffect);

fprintf('Near-equivalence maximum error: %.12g\n',E);

for c = 1:8

    fprintf('  %-48s Low: %d | High: %d\n', ...
        ExpectedComparisons{c}, ...
        ExpectedRetained(c,1),ExpectedRetained(c,2));

end

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 20. Test 15: Calibration preservation and independence


%% 20.1. Verify calibration preservation

t = 15;
Executed(t) = true;

assert(isequal(Stats.EffectiveK,EffectiveK));

assert(isequal(Stats.RetainedPower,RetainedPower));

assert(isequal(size(Stats.EffectiveK),[NK,2,2,4]));

assert(isequal(size(Stats.RetainedPower),[NK,2,2,4]));

assert(~Stats.Metadata.CalibrationUsedForIntegration);

assert(~Stats.Metadata.CalibrationUsedForInference);

assert(isequal( ...
    Stats.Metadata.CalibrationConfigurationIndices,2:5));

assert(isequal( ...
    Stats.ConfigurationMetadata.CalibrationIndex, ...
    [0;1;2;3;4]));

NumChecks(t) = numel(EffectiveK) ...
    +numel(RetainedPower)+6;


%% 20.2. Modify calibration without modifying predictions

ModifiedArchive = FilterArchive;

ModifiedArchive.Results.EffectiveK = ...
    R-EffectiveK;

ModifiedArchive.Results.RetainedPower = ...
    1-RetainedPower;

assert(isequal( ...
    ModifiedArchive.Results.R2, ...
    FilterArchive.Results.R2));

ModifiedStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,ModifiedArchive, ...
    Alpha,MinAbsDeltaAUC);

assert(isequal( ...
    ModifiedStats.EffectiveK, ...
    ModifiedArchive.Results.EffectiveK));

assert(isequal( ...
    ModifiedStats.RetainedPower, ...
    ModifiedArchive.Results.RetainedPower));

assert(~isequal( ...
    ModifiedStats.EffectiveK,Stats.EffectiveK));

assert(~isequal( ...
    ModifiedStats.RetainedPower,Stats.RetainedPower));

% Every other output must remain exactly unchanged.

CalibrationFields = {'EffectiveK','RetainedPower'};

OriginalComparable = rmfield(Stats,CalibrationFields);

ModifiedComparable = rmfield( ...
    ModifiedStats,CalibrationFields);

assert(isequaln( ...
    OriginalComparable,ModifiedComparable));

NumChecks(t) = NumChecks(t) ...
    +numel(EffectiveK)+numel(RetainedPower)+4;


%% 20.3. Verify calibration precision conversion

SingleCalibrationArchive = FilterArchive;

SingleCalibrationArchive.Results.EffectiveK = ...
    single(EffectiveK);

SingleCalibrationArchive.Results.RetainedPower = ...
    single(RetainedPower);

SingleCalibrationStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,SingleCalibrationArchive, ...
    Alpha,MinAbsDeltaAUC);

assert(isequal( ...
    SingleCalibrationStats.EffectiveK, ...
    double(single(EffectiveK))));

assert(isequal( ...
    SingleCalibrationStats.RetainedPower, ...
    double(single(RetainedPower))));

assert(isequaln( ...
    rmfield(SingleCalibrationStats,CalibrationFields), ...
    OriginalComparable));

NumChecks(t) = NumChecks(t) ...
    +numel(EffectiveK)+numel(RetainedPower)+1;


%% 20.4. Verify tolerated boundary excursions

% Values within the production calibration tolerance
% must be preserved rather than clipped.

BoundaryArchive = FilterArchive;

BoundaryArchive.Results.EffectiveK(1) = -5e-7;

BoundaryArchive.Results.EffectiveK(2) = R+5e-7;

BoundaryArchive.Results.RetainedPower(1) = -5e-7;

BoundaryArchive.Results.RetainedPower(2) = 1+5e-7;

BoundaryStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,BoundaryArchive, ...
    Alpha,MinAbsDeltaAUC);

assert(isequal( ...
    BoundaryStats.EffectiveK, ...
    BoundaryArchive.Results.EffectiveK));

assert(isequal( ...
    BoundaryStats.RetainedPower, ...
    BoundaryArchive.Results.RetainedPower));

assert(isequaln( ...
    rmfield(BoundaryStats,CalibrationFields), ...
    OriginalComparable));

NumChecks(t) = NumChecks(t) ...
    +numel(EffectiveK)+numel(RetainedPower)+1;

fprintf('Calibration arrays preserved exactly.\n');

fprintf('Modified calibration: statistical outputs unchanged.\n');

fprintf('Single calibration: statistical outputs unchanged.\n');

fprintf('Boundary excursions preserved without clipping.\n');

fprintf('Non-calibration output fields unchanged: %d\n', ...
    numel(fieldnames(OriginalComparable)));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 21. Test 16: Descriptive behavioral summaries

t = 16;
Executed(t) = true;

[C,E] = CheckSummary(Stats,YAll,Tol);

NumChecks(t) = C;

MaxError(t) = E;

fprintf('Cognition summary rows: %d\n', ...
    height(Stats.Summary.BehaviorCognition));

fprintf('Processing Speed summary rows: %d\n', ...
    height(Stats.Summary.BehaviorProcessingSpeed));

fprintf('Cross-session summary rows: %d\n', ...
    height(Stats.Summary.CrossSession));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 22. Test 17: Configuration and factor ordering invariance


%% 22.1. Smooth configuration permutation

t = 17;
Executed(t) = true;

Order = [4,2,1,3];

PermutedArchive = PermuteFilters(FilterArchive,Order);

PermutedStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,PermutedArchive, ...
    Alpha,MinAbsDeltaAUC);

assert(isequaln(PermutedStats,Stats));

NumChecks(t) = NumChecks(t)+1;


%% 22.2. Exhaustive smooth configuration permutations

Orders = perms(1:4);

for i = 1:size(Orders,1)

    CurrentArchive = PermuteFilters( ...
        FilterArchive,Orders(i,:));

    CurrentStats = Paper3_StatisticsLayer6( ...
        ReferenceArchive,CurrentArchive, ...
        Alpha,MinAbsDeltaAUC);

    assert(isequaln(CurrentStats,Stats));

    NumChecks(t) = NumChecks(t)+1;

end


%% 22.3. Metadata orientation and default arguments

ColumnArchive = FilterArchive;

ColumnArchive.Results.FilterMethods = ...
    FilterMethods(:);

ColumnArchive.Results.FilterCriteria = ...
    FilterCriteria(:);

ColumnArchive.Results.FilterLabels = ...
    FilterLabels(:);

ColumnStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,ColumnArchive, ...
    Alpha,MinAbsDeltaAUC);

DefaultStats = Paper3_StatisticsLayer6( ...
    ReferenceArchive,FilterArchive);

assert(isequaln(ColumnStats,Stats));

assert(isequaln(DefaultStats,Stats));

NumChecks(t) = NumChecks(t)+2;


%% 22.4. Behavioral factor permutation

FactorOrder = [4,3,1,2];

PermutedReference = PermuteFactors( ...
    ReferenceArchive,FactorOrder);

PermutedFilter = PermuteFactors( ...
    FilterArchive,FactorOrder);

FactorStats = Paper3_StatisticsLayer6( ...
    PermutedReference,PermutedFilter, ...
    Alpha,MinAbsDeltaAUC);

assert(isequal( ...
    FactorStats.FactorNames,FactorNames(FactorOrder)));

NumChecks(t) = NumChecks(t)+1;

FieldsDim2 = { ...
    'AUC', ...
    'MeanCurves', ...
    'ReferenceAUC', ...
    'FilterAUC', ...
    'ContrastDifferences'};

for f = 1:numel(FieldsDim2)

    Field = FieldsDim2{f};

    Expected = PermuteDimension( ...
        Stats.(Field),2,FactorOrder);

    E = CompareNumeric( ...
        FactorStats.(Field),Expected,Tol);

    MaxError(t) = max(MaxError(t),E);

    NumChecks(t) = NumChecks(t)+numel(Expected);

end

FieldsDim1 = { ...
    'MeanAUC', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2'};

for f = 1:numel(FieldsDim1)

    Field = FieldsDim1{f};

    Expected = PermuteDimension( ...
        Stats.(Field),1,FactorOrder);

    E = CompareNumeric( ...
        FactorStats.(Field),Expected,Tol);

    MaxError(t) = max(MaxError(t),E);

    NumChecks(t) = NumChecks(t)+numel(Expected);

end

% Ranking statistics require dedicated validation
% because exact ties may be sensitive to rounding.

[C,E,RankingInfo] = CheckRankingPermutation( ...
    Stats,FactorStats,FactorOrder,Tol);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max(MaxError(t),E);

% Verify same-sign agreement for resolved effects.

ExpectedSign = PermuteDimension( ...
    Stats.ContrastSameSign,1,FactorOrder);

OriginalREST1 = PermuteDimension( ...
    Stats.ContrastEffectREST1,1,FactorOrder);

OriginalREST2 = PermuteDimension( ...
    Stats.ContrastEffectREST2,1,FactorOrder);

Resolved = abs(OriginalREST1)>Tol ...
    &abs(OriginalREST2)>Tol;

assert(isequal( ...
    FactorStats.ContrastSameSign(Resolved), ...
    ExpectedSign(Resolved)));

NumChecks(t) = NumChecks(t)+nnz(Resolved);

StoredSign = ...
    (FactorStats.ContrastEffectREST1>0 ...
    &FactorStats.ContrastEffectREST2>0) ...
    |(FactorStats.ContrastEffectREST1<0 ...
    &FactorStats.ContrastEffectREST2<0);

assert(isequal(FactorStats.ContrastSameSign,StoredSign));

NumChecks(t) = NumChecks(t)+numel(StoredSign);

E1 = CompareNumeric( ...
    FactorStats.Tests.P,Stats.Tests.P,TolInference);

E2 = CompareNumeric( ...
    FactorStats.Tests.PHolm,Stats.Tests.PHolm,TolInference);

assert(isequal( ...
    FactorStats.Tests.Significant,Stats.Tests.Significant));

assert(isequal( ...
    [FactorStats.CrossSessionFindings.Replicated], ...
    [Stats.CrossSessionFindings.Replicated]));

assert(isequal( ...
    [FactorStats.CrossSessionFindings.RetainInMainText], ...
    [Stats.CrossSessionFindings.RetainInMainText]));

assert(isequal(FactorStats.EffectiveK,Stats.EffectiveK));

assert(isequal(FactorStats.RetainedPower,Stats.RetainedPower));

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t)+96 ...
    +numel(EffectiveK)+numel(RetainedPower);

PermutedY = PermuteDimension(YAll,3,FactorOrder);

[C,E] = CheckSummary(FactorStats,PermutedY,Tol);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max(MaxError(t),E);

fprintf('Smooth configuration permutations verified: %d\n', ...
    size(Orders,1));

fprintf('All configuration permutations: exact agreement\n');

fprintf('Column metadata orientation: exact agreement\n');

fprintf('Default arguments: exact agreement\n');

fprintf('Affected ranking vectors: %d\n', ...
    RankingInfo.NumAffectedRankVectors);

fprintf('Changed pairwise rank relationships: %d\n', ...
    RankingInfo.NumChangedRankPairs);

fprintf('Maximum AUC difference within changed pairs: %.12g\n', ...
    RankingInfo.MaxRankPairAUCDifference);

fprintf('Maximum numerical ranking sensitivity: %.12g\n', ...
    RankingInfo.MaxRankingDifference);

fprintf('Factor permutation maximum error: %.12g\n', ...
    MaxError(t));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 23. Test 18: Prediction precision


%% 23.1. Single versus explicitly converted double

t = 18;
Executed(t) = true;

SingleReference = ConvertPrecision( ...
    ReferenceArchive,'single');

SingleFilter = ConvertPrecision( ...
    FilterArchive,'single');

ConvertedReference = ConvertPrecision( ...
    SingleReference,'double');

ConvertedFilter = ConvertPrecision( ...
    SingleFilter,'double');

SingleStats = Paper3_StatisticsLayer6( ...
    SingleReference,SingleFilter, ...
    Alpha,MinAbsDeltaAUC);

ConvertedStats = Paper3_StatisticsLayer6( ...
    ConvertedReference,ConvertedFilter, ...
    Alpha,MinAbsDeltaAUC);

% ArchiveInfo intentionally records input precision.

assert(isequaln( ...
    rmfield(SingleStats,'ArchiveInfo'), ...
    rmfield(ConvertedStats,'ArchiveInfo')));

NumChecks(t) = 1;

for p = 1:2

    assert(strcmp( ...
        SingleStats.ArchiveInfo{p}.PredictionPrecision, ...
        'single'));

    assert(strcmp( ...
        ConvertedStats.ArchiveInfo{p}.PredictionPrecision, ...
        'double'));

    NumChecks(t) = NumChecks(t)+2;

end


%% 23.2. Independently validate quantized predictions

YSingle = cat(6, ...
    double(SingleReference.Results.R2), ...
    double(SingleFilter.Results.R2));

ExpectedSingleAUC = reshape( ...
    trapz(X,YSingle,1)/(X(end)-X(1)), ...
    M,4,2,2,5);

ExpectedSingleCurves = reshape( ...
    mean(YSingle,2),NK,4,2,2,5);

ExpectedSingleDifferences = zeros( ...
    size(Stats.ContrastDifferences));

for c = 1:8

    a = ExpectedPairs(c,1);

    b = ExpectedPairs(c,2);

    ExpectedSingleDifferences(:,:,:,:,c) = ...
        ExpectedSingleAUC(:,:,:,:,b) ...
        -ExpectedSingleAUC(:,:,:,:,a);

end

E1 = CompareNumeric( ...
    SingleStats.AUC,ExpectedSingleAUC,Tol);

E2 = CompareNumeric( ...
    SingleStats.MeanCurves,ExpectedSingleCurves,Tol);

E3 = CompareNumeric( ...
    SingleStats.ContrastDifferences, ...
    ExpectedSingleDifferences,Tol);

MaxError(t) = max([E1,E2,E3]);

NumChecks(t) = NumChecks(t) ...
    +numel(ExpectedSingleAUC) ...
    +numel(ExpectedSingleCurves) ...
    +numel(ExpectedSingleDifferences);


%% 23.3. Mixed archive precision

% Double reference and single smooth filters.

MixedStats1 = Paper3_StatisticsLayer6( ...
    ReferenceArchive,SingleFilter, ...
    Alpha,MinAbsDeltaAUC);

ExpectedMixedAUC1 = Stats.AUC;

ExpectedMixedAUC1(:,:,:,:,2:5) = ...
    SingleStats.AUC(:,:,:,:,2:5);

% Single reference and double smooth filters.

MixedStats2 = Paper3_StatisticsLayer6( ...
    SingleReference,FilterArchive, ...
    Alpha,MinAbsDeltaAUC);

ExpectedMixedAUC2 = Stats.AUC;

ExpectedMixedAUC2(:,:,:,:,1) = ...
    SingleStats.AUC(:,:,:,:,1);

E1 = CompareNumeric( ...
    MixedStats1.AUC,ExpectedMixedAUC1,Tol);

E2 = CompareNumeric( ...
    MixedStats2.AUC,ExpectedMixedAUC2,Tol);

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t)+2*numel(Stats.AUC);

for c = 1:8

    a = ExpectedPairs(c,1);

    b = ExpectedPairs(c,2);

    D1 = ExpectedMixedAUC1(:,:,:,:,b) ...
        -ExpectedMixedAUC1(:,:,:,:,a);

    D2 = ExpectedMixedAUC2(:,:,:,:,b) ...
        -ExpectedMixedAUC2(:,:,:,:,a);

    E1 = CompareNumeric( ...
        MixedStats1.ContrastDifferences(:,:,:,:,c), ...
        D1,Tol);

    E2 = CompareNumeric( ...
        MixedStats2.ContrastDifferences(:,:,:,:,c), ...
        D2,Tol);

    MaxError(t) = max([MaxError(t),E1,E2]);

    NumChecks(t) = NumChecks(t)+numel(D1)+numel(D2);

end


%% 23.4. Quantization error relative to original inputs

MaxInputQuantization = max(abs( ...
    YAll(:)-YSingle(:)));

QuantizationAUC = max(abs( ...
    SingleStats.AUC(:)-Stats.AUC(:)));

QuantizationCurve = max(abs( ...
    SingleStats.MeanCurves(:)-Stats.MeanCurves(:)));

QuantizationContrast = max(abs( ...
    SingleStats.ContrastDifferences(:) ...
    -Stats.ContrastDifferences(:)));

% Normalized trapezoidal integration and averaging
% are convex combinations of their inputs.

assert(QuantizationAUC <= MaxInputQuantization+Tol);

assert(QuantizationCurve <= MaxInputQuantization+Tol);

assert(QuantizationContrast <= ...
    2*MaxInputQuantization+Tol);

assert(isequal(SingleStats.EffectiveK,Stats.EffectiveK));

assert(isequal(SingleStats.RetainedPower,Stats.RetainedPower));

NumChecks(t) = NumChecks(t)+3 ...
    +numel(EffectiveK)+numel(RetainedPower);

fprintf('Single versus explicitly converted double: exact\n');

fprintf('Mixed archive precision: both orientations verified\n');

fprintf('Maximum input quantization: %.12g\n', ...
    MaxInputQuantization);

fprintf('Input quantization AUC error: %.12g\n', ...
    QuantizationAUC);

fprintf('Input quantization curve error: %.12g\n', ...
    QuantizationCurve);

fprintf('Input quantization contrast error: %.12g\n', ...
    QuantizationContrast);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 24. Test 19: Invalid inputs and archive pairing


%% 24.1. Invalid top-level arguments

t = 19;
Executed(t) = true;

InvalidCount = 0;

InvalidCases = { ...
    @() Paper3_StatisticsLayer6([],FilterArchive); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,[]); ...
    @() Paper3_StatisticsLayer6(FilterArchive,ReferenceArchive); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,0); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,1); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,-0.05); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,NaN); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,Inf); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,[0.05,0.1]); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,0.05,-0.01); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,0.05,NaN); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,0.05,Inf); ...
    @() Paper3_StatisticsLayer6(ReferenceArchive,FilterArchive,0.05,[0,0.01])};

for i = 1:numel(InvalidCases)

    ExpectFailure(InvalidCases{i});

    InvalidCount = InvalidCount+1;

end


%% 24.2. Invalid reference metadata

ReferenceCases = { ...
    'PropertyIndex',1; ...
    'PropertyName','FiberCount'; ...
    'PropertyName',"NormalizedFiberDensity"; ...
    'BasisType','PopulationFromOuterTraining'; ...
    'AffinityKernel','cosine'; ...
    'GraphShiftOperator','normalized'; ...
    'FilterLabels',FilterLabels; ...
    'FilterMethods',FilterMethods; ...
    'FilterCriteria',FilterCriteria};

for i = 1:size(ReferenceCases,1)

    Bad = ReferenceArchive;

    Bad.Results.(ReferenceCases{i,1}) = ...
        ReferenceCases{i,2};

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        Bad,FilterArchive));

    InvalidCount = InvalidCount+1;

end

RequiredReferenceFields = {'PropertyIndex','PropertyName'};

for f = 1:numel(RequiredReferenceFields)

    Bad = ReferenceArchive;

    Bad.Results = rmfield( ...
        Bad.Results,RequiredReferenceFields{f});

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        Bad,FilterArchive));

    InvalidCount = InvalidCount+1;

end


%% 24.3. Invalid filter metadata

RequiredFilterFields = { ...
    'Layer', ...
    'FilterMethods', ...
    'FilterCriteria', ...
    'FilterLabels', ...
    'EffectiveK', ...
    'RetainedPower'};

for f = 1:numel(RequiredFilterFields)

    Bad = FilterArchive;

    Bad.Results = rmfield( ...
        Bad.Results,RequiredFilterFields{f});

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        ReferenceArchive,Bad));

    InvalidCount = InvalidCount+1;

end

FilterCases = { ...
    'Layer','6B'; ...
    'Layer',"6A"; ...
    'PropertyIndex',1; ...
    'PropertyName','FiberCount'; ...
    'BasisType','PopulationFromOuterTraining'; ...
    'AffinityKernel','cosine'; ...
    'GraphShiftOperator','normalized'; ...
    'FilterLabels',FilterLabels(1:3); ...
    'FilterLabels',string(FilterLabels); ...
    'FilterMethods',FilterMethods(1:3); ...
    'FilterCriteria',FilterCriteria(1:3); ...
    'FilterMethods',string(FilterMethods); ...
    'FilterCriteria',string(FilterCriteria)};

for i = 1:size(FilterCases,1)

    Bad = FilterArchive;

    Bad.Results.(FilterCases{i,1}) = FilterCases{i,2};

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        ReferenceArchive,Bad));

    InvalidCount = InvalidCount+1;

end

Bad = FilterArchive;

Bad.Results.FilterLabels{2} = ...
    Bad.Results.FilterLabels{1};

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.FilterLabels{2} = 'UnknownFilter';

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.FilterMethods{2} = 'regularized';

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.FilterCriteria{2} = 'indices';

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;


%% 24.4. Invalid calibration arrays

CalibrationFields = {'EffectiveK','RetainedPower'};

for f = 1:numel(CalibrationFields)

    Field = CalibrationFields{f};

    Original = FilterArchive.Results.(Field);

    InvalidValues = {NaN,Inf,-Inf,1i,-0.01};

    if strcmp(Field,'EffectiveK')

        InvalidValues{end+1} = R+0.01;

    else

        InvalidValues{end+1} = 1.01;

    end

    for i = 1:numel(InvalidValues)

        Bad = FilterArchive;

        Current = Original;

        Current(1) = InvalidValues{i};

        Bad.Results.(Field) = Current;

        ExpectFailure(@() Paper3_StatisticsLayer6( ...
            ReferenceArchive,Bad));

        InvalidCount = InvalidCount+1;

    end

    InvalidArrays = { ...
        Original(1:end-1,:,:,:); ...
        Original(:,:,:,1:3); ...
        permute(Original,[4,2,3,1]); ...
        int16(Original); ...
        []};

    for i = 1:numel(InvalidArrays)

        Bad = FilterArchive;

        Bad.Results.(Field) = InvalidArrays{i};

        ExpectFailure(@() Paper3_StatisticsLayer6( ...
            ReferenceArchive,Bad));

        InvalidCount = InvalidCount+1;

    end

end


%% 24.5. Invalid atlas and spectral support

Bad = FilterArchive;

Bad.Cfg.Atlas.Scale = 2;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Cfg.Atlas.IsCortexOnly = false;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Cfg.Atlas.RegionIndices([1,2]) = ...
    Bad.Cfg.Atlas.RegionIndices([2,1]);

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.KValues(1) = 4;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.KValues(end) = 215;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.Completed(end) = false;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;


%% 24.6. Invalid prediction arrays

InvalidValues = {NaN,Inf,1i};

for i = 1:numel(InvalidValues)

    Bad = FilterArchive;

    Bad.Results.R2(1) = InvalidValues{i};

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        ReferenceArchive,Bad));

    InvalidCount = InvalidCount+1;

    Bad = ReferenceArchive;

    Bad.Results.R2(1) = InvalidValues{i};

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        Bad,FilterArchive));

    InvalidCount = InvalidCount+1;

end

Bad = FilterArchive;

Bad.Results.R2 = int16(Bad.Results.R2);

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results.R2 = Bad.Results.R2(1:end-1,:,:,:,:,:);

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Results = rmfield(Bad.Results,'LambdaOpt');

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

% Construct a structurally consistent prediction
% archive with only three smooth configurations.

Bad = FilterArchive;

Fields = {'R2','R2_Cova','LambdaOpt'};

for f = 1:numel(Fields)

    Field = Fields{f};

    Bad.Results.(Field) = ...
        Bad.Results.(Field)(:,:,:,:,:,1:3);

end

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;


%% 24.7. Invalid archive pairing

Bad = FilterArchive;

Bad.Results.SubjectIndices([1,2]) = ...
    Bad.Results.SubjectIndices([2,1]);

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = PermuteFactors(FilterArchive,[2,1,3,4]);

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

CovariateFields = {'Covariate_REST1','Covariate_REST2'};

for f = 1:numel(CovariateFields)

    Bad = FilterArchive;

    Field = CovariateFields{f};

    Bad.PredOpts.(Field)(1) = ...
        Bad.PredOpts.(Field)(1)+0.01;

    ExpectFailure(@() Paper3_StatisticsLayer6( ...
        ReferenceArchive,Bad));

    InvalidCount = InvalidCount+1;

end

Bad = FilterArchive;

Bad.PredOpts.IncludeIntercept = true;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Cfg.Data.TR = 0.8;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.Cfg.Data.ScrubbingThreshold = 0.4;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.PredOpts.Splits.tt{1} = ...
    Bad.PredOpts.Splits.tt{2};

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

% Change the ordering of otherwise valid partitions.

Bad = FilterArchive;

PartitionOrder = [2,1,3:M];

Fields = {'tt','leftout','train','test'};

for f = 1:numel(Fields)

    Field = Fields{f};

    Current = Bad.PredOpts.Splits.(Field);

    Bad.PredOpts.Splits.(Field) = ...
        Current(PartitionOrder);

end

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;

Bad = FilterArchive;

Bad.PredOpts.Lambda(1) = ...
    2*Bad.PredOpts.Lambda(1);

Bad.Cfg.Prediction.Lambda = Bad.PredOpts.Lambda;

ExpectFailure(@() Paper3_StatisticsLayer6( ...
    ReferenceArchive,Bad));

InvalidCount = InvalidCount+1;


%% 24.8. Verify valid pairing remains accepted

Info = Paper3_ValidateStatisticalInputs( ...
    ReferenceArchive,FilterArchive);

assert(Info.PairingVerified);

assert(Info.ArchiveA.NumConfigurations == 1);

assert(Info.ArchiveB.NumConfigurations == 4);

assert(isequal(Info.NumTrain(:),NumTrain));

assert(isequal(Info.NumTest(:),NumTest));

MaxError(t) = CompareNumeric( ...
    Info.Correction,Correction,Tol);

NumChecks(t) = InvalidCount+2*M+4;

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    InvalidCount,InvalidCount);

fprintf('Valid pairing across unequal configuration counts verified.\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 25. Test 20: Optional empirical verification

t = 20;

NumEmpiricalArchives = 0;

if isempty(ValidationOpts.EmpiricalDataDir)

    fprintf('\nTest 20 skipped: no empirical directory supplied.\n');

else

    Executed(t) = true;

    ReferencePath = fullfile( ...
        ValidationOpts.EmpiricalDataDir, ...
        'Paper3_Property_NormalizedFiberDensity.mat');

    FilterPath = fullfile( ...
        ValidationOpts.EmpiricalDataDir, ...
        'Paper3_Filter_Layer6A.mat');

    assert(isfile(ReferencePath), ...
        'Missing empirical reference archive.');

    assert(isfile(FilterPath), ...
        'Missing empirical filter archive.');

    EmpiricalReference = load( ...
        ReferencePath,'Results','PredOpts','Cfg');

    EmpiricalFilter = load( ...
        FilterPath,'Results','PredOpts','Cfg');

    NumEmpiricalArchives = 2;

    EmpiricalStats = Paper3_StatisticsLayer6( ...
        EmpiricalReference,EmpiricalFilter, ...
        Alpha,MinAbsDeltaAUC);

    [C,E,EmpiricalInfo] = CheckEmpirical( ...
        EmpiricalStats, ...
        EmpiricalReference,EmpiricalFilter, ...
        Alpha,MinAbsDeltaAUC,Tol,TolInference);

    NumChecks(t) = C;

    MaxError(t) = E;

    fprintf('Empirical archives verified: %d\n', ...
        NumEmpiricalArchives);

    fprintf('Empirical participants: %d\n', ...
        numel(EmpiricalStats.SubjectIndices));

    fprintf('Empirical outer partitions: %d\n', ...
        EmpiricalStats.Tests.NumSplits);

    fprintf('Empirical realized correction: %.12g\n', ...
        EmpiricalStats.CorrectionFactor);

    fprintf('Empirical changed significance decisions: %d\n', ...
        EmpiricalInfo.NumChangedDecisions);

    fprintf('Empirical maximum algebraic identity error: %.12g\n', ...
        EmpiricalInfo.MaxIdentityError);

    fprintf('Empirical effective bandwidth range: [%.12g, %.12g]\n', ...
        EmpiricalInfo.EffectiveKRange);

    fprintf('Empirical retained power range: [%.12g, %.12g]\n', ...
        EmpiricalInfo.RetainedPowerRange);

    fprintf('Empirical replicated comparisons: %d\n', ...
        EmpiricalInfo.NumReplicated);

    fprintf('Empirical retained comparisons: %d\n', ...
        EmpiricalInfo.NumRetained);

    Passed(t) = true;

    ReportPass(t,TestNames,NumChecks,MaxError);

end



%% 26. Global validation summary

ValidationSummary = table( ...
    (1:20)',string(TestNames), ...
    Executed,Passed,NumChecks,MaxError, ...
    'VariableNames',{ ...
        'Test','Description','Executed','Passed', ...
        'NumChecks','MaxError'});

fprintf('\n=============================================\n');

fprintf('Layer 6 statistical validation summary\n');

fprintf('=============================================\n\n');

disp(ValidationSummary);

fprintf('Mandatory tests passed: %d/19\n', ...
    nnz(Passed(1:19)));

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Passed & Executed),nnz(Executed));

fprintf('Skipped tests: %d\n',nnz(~Executed));

fprintf('Total recorded checks: %d\n',sum(NumChecks));

fprintf('Maximum numerical error: %.12g\n',max(MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    InvalidCount,InvalidCount);

fprintf('Empirical archives verified: %d\n', ...
    NumEmpiricalArchives);

fprintf('Initial analysis time: %.4f seconds\n', ...
    AnalysisTime);

fprintf('Total execution time: %.4f seconds\n', ...
    toc(TotalTimer));

assert(all(Passed(1:19)));

assert(all(Passed(Executed)));

fprintf('\nAll executed Layer 6 validation tests passed.\n');



%% Local functions



function Archive = BuildArchive( ...
    Y,PredOpts,Cfg,K,FactorNames,SubjectIndices)
% BUILDARCHIVE Construct a synthetic prediction
% archive with production-compatible dimensions.

Results = struct();

Results.R2 = Y;

Results.R2_Cova = zeros(size(Y),'like',Y);

Results.LambdaOpt = ones(size(Y),'like',Y);

Results.KValues = K(:)';

Results.FactorNames = FactorNames;

Results.SubjectIndices = SubjectIndices;

Results.Completed = true(numel(K),1);

Results.Runtime = zeros(numel(K),1);

Archive = struct();

Archive.Results = Results;

Archive.PredOpts = PredOpts;

Archive.Cfg = Cfg;

end



function AUC = IndependentAUC(X,Y)
% INDEPENDENTAUC Compute normalized trapezoidal
% integration using explicit interval contributions.

X = double(X(:));

Y = double(Y);

assert(size(Y,1) == numel(X));

DX = diff(X);

IntervalMeans = ...
    (Y(1:end-1,:)+Y(2:end,:))/2;

AUC = sum(DX.*IntervalMeans,1) ...
    /(X(end)-X(1));

end



function E = CompareNumeric(A,B,Tol)
% COMPARENUMERIC Compare numeric arrays, including
% matching NaN and signed infinity patterns.

assert(isequal(size(A),size(B)), ...
    'Array dimensions differ.');

A = double(A);

B = double(B);

assert(isequal(isnan(A),isnan(B)), ...
    'NaN patterns differ.');

assert(isequal(isinf(A),isinf(B)), ...
    'Infinity patterns differ.');

Infinite = isinf(A);

assert(isequal(A(Infinite),B(Infinite)), ...
    'Signed infinities differ.');

Finite = isfinite(A) & isfinite(B);

if any(Finite(:))

    Difference = abs(A(Finite)-B(Finite));

    E = max(Difference);

    assert(E <= Tol, ...
        'Numerical error %.16g exceeds tolerance %.16g.', ...
        E,Tol);

else

    E = 0;

end

end



function Rho = IndependentRanking(A,B)
% INDEPENDENTRANKING Compute Spearman correlation
% as Pearson correlation between average ranks.

A = double(A(:));

B = double(B(:));

if all(A == A(1)) || all(B == B(1))

    Rho = NaN;

else

    Rho = corr( ...
        tiedrank(A),tiedrank(B),'Type','Pearson');

end

end



function Out = IndependentInference(D,Correction,Alpha)
% INDEPENDENTINFERENCE Reconstruct corrected
% resampled inference from paired differences.

D = double(D(:));

N = numel(D);

DF = N-1;

if all(D == D(1))

    MeanDifference = D(1);

    VarianceDifference = 0;

else

    MeanDifference = sum(D)/N;

    VarianceDifference = ...
        sum((D-MeanDifference).^2)/(N-1);

end

StdDifference = sqrt(VarianceDifference);

SE = sqrt(Correction*VarianceDifference);

if SE == 0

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

    P = 2*tcdf(-abs(T),DF);

    CriticalT = tinv(1-Alpha/2,DF);

    CI = MeanDifference+[-1,1]*CriticalT*SE;

end

Out = struct();

Out.NumSplits = N;

Out.MeanDifference = MeanDifference;

Out.VarianceDifference = VarianceDifference;

Out.StdDifference = StdDifference;

Out.Correction = Correction;

Out.SE = SE;

Out.T = T;

Out.DF = DF;

Out.P = P;

Out.CI = CI;

end



function E = CompareInference(A,B,Tol)
% COMPAREINFERENCE Compare independent inferential
% quantities with production results.

Fields = { ...
    'NumSplits', ...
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

for f = 1:numel(Fields)

    Field = Fields{f};

    CurrentA = A.(Field);

    CurrentB = B.(Field);

    if strcmp(Field,'CI')

        CurrentA = CurrentA(:);

        CurrentB = CurrentB(:);

    end

    CurrentError = CompareNumeric( ...
        CurrentA,CurrentB,Tol);

    E = max(E,CurrentError);

end

end



function Adjusted = IndependentHolm(P)
% INDEPENDENTHOLM Reconstruct Holm correction using
% explicit cumulative maxima.

P = double(P(:));

N = numel(P);

[Sorted,Order] = sort(P);

SortedAdjusted = zeros(N,1);

for i = 1:N

    Candidates = zeros(i,1);

    for j = 1:i

        Candidates(j) = (N-j+1)*Sorted(j);

    end

    SortedAdjusted(i) = min(1,max(Candidates));

end

Adjusted = zeros(N,1);

Adjusted(Order) = SortedAdjusted;

end



function [C,E] = CheckContrastMetadata( ...
    Stats,ExpectedAUC,ExpectedDifferences, ...
    ExpectedPairs,ExpectedComparisons,Indices,Tol)
% CHECKCONTRASTMETADATA Verify scientific contrast
% identities and inferential input quantities.

C = 0;

E = 0;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

M = size(ExpectedAUC,1);

T = Stats.ContrastMetadata;

for d = 1:2

    for s = 1:2

        for c = Indices

            h = (d-1)*16+(s-1)*8+c;

            a = ExpectedPairs(c,1);

            b = ExpectedPairs(c,2);

            Name = sprintf('%s_%s_%s', ...
                ExpectedComparisons{c}, ...
                Stats.SessionNames{s}, ...
                Stats.DirectionNames{d});

            assert(T.ContrastIndex(h) == c);

            assert(T.SessionIndex(h) == s);

            assert(T.DirectionIndex(h) == d);

            assert(T.ReferenceConfigurationIndex(h) == a);

            assert(T.ComparisonConfigurationIndex(h) == b);

            assert(strcmp(T.Name(h),Name));

            assert(strcmp( ...
                T.Comparison(h),ExpectedComparisons{c}));

            assert(strcmp( ...
                T.ReferenceQuantity(h), ...
                Stats.ConfigurationFields{a}));

            assert(strcmp( ...
                T.ComparisonQuantity(h), ...
                Stats.ConfigurationFields{b}));

            assert(strcmp(T.EffectUnits(h),'Normalized AUC'));

            if c <= 4

                assert(strcmp(T.ContrastType(h),'Baseline'));

            else

                assert(strcmp(T.ContrastType(h),'WithinLayer'));

            end

            Current = Stats.Tests.Results(h);

            assert(strcmp(Current.Name,Name));

            assert(strcmp(Current.Session,Stats.SessionNames{s}));

            assert(strcmp( ...
                Current.Direction,Stats.DirectionNames{d}));

            assert(strcmp( ...
                Current.Comparison,ExpectedComparisons{c}));

            assert(isequal( ...
                Current.X(:),Stats.SpectralFractions(:)));

            E1 = CompareNumeric( ...
                Current.AUCA,ExpectedAUC(:,Cog,s,d,a),Tol);

            E2 = CompareNumeric( ...
                Current.AUCB,ExpectedAUC(:,Cog,s,d,b),Tol);

            E3 = CompareNumeric( ...
                Current.Difference, ...
                ExpectedDifferences(:,Cog,s,d,c),Tol);

            assert(isequal( ...
                Current.Difference, ...
                Stats.ContrastDifferences(:,Cog,s,d,c)));

            E = max([E,E1,E2,E3]);

            C = C+17+3*M;

        end

    end

end

end



function [C,E,P,PHolm] = CheckInferenceFamily( ...
    Stats,Differences,Correction,Alpha,Tol)
% CHECKINFERENCEFAMILY Independently reconstruct
% the complete family of corrected resampled tests.

C = 0;

E = 0;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

NumContrasts = size(Differences,5);

NumHypotheses = 4*NumContrasts;

P = zeros(NumHypotheses,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:NumContrasts

            h = h+1;

            D = Differences(:,Cog,s,d,c);

            Independent = IndependentInference( ...
                D,Correction,Alpha);

            Actual = Stats.Tests.Results(h).Statistics;

            CurrentError = CompareInference( ...
                Actual,Independent,Tol);

            E = max(E,CurrentError);

            P(h) = Independent.P;

            C = C+10;

        end

    end

end

PHolm = IndependentHolm(P);

E1 = CompareNumeric(Stats.Tests.P,P,Tol);

E2 = CompareNumeric(Stats.Tests.PHolm,PHolm,Tol);

assert(isequal( ...
    Stats.Tests.Significant,PHolm<Alpha));

E = max([E,E1,E2]);

C = C+3*NumHypotheses;

end



function Index = FindCrossSession( ...
    Findings,Comparison,Direction)
% FINDCROSSSESSION Identify one matched comparison.

Index = find( ...
    strcmp({Findings.Comparison},Comparison) ...
    &strcmp({Findings.Direction},Direction));

assert(isscalar(Index), ...
    'Cross-session comparison is not unique.');

end



function [C,E,Replicated,Retained,NumNearZero] = ...
    CheckReporting(Stats,Differences,Alpha,Threshold,Tol)
% CHECKREPORTING Independently reconstruct matched
% cross-session reporting criteria.
%
% Numerical agreement and exact logical consistency
% are evaluated separately for near-zero effects.

C = 0;

E = 0;

NumNearZero = 0;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

NumContrasts = size(Differences,5);

Replicated = false(NumContrasts,2);

Retained = false(NumContrasts,2);

Findings = Stats.CrossSessionFindings;

for c = 1:NumContrasts

    for d = 1:2

        i = FindCrossSession( ...
            Findings,Stats.ComparisonNames{c}, ...
            Stats.DirectionNames{d});

        F = Findings(i);

        i1 = find( ...
            Stats.ContrastMetadata.ContrastIndex == c ...
            &Stats.ContrastMetadata.DirectionIndex == d ...
            &Stats.ContrastMetadata.SessionIndex == 1);

        i2 = find( ...
            Stats.ContrastMetadata.ContrastIndex == c ...
            &Stats.ContrastMetadata.DirectionIndex == d ...
            &Stats.ContrastMetadata.SessionIndex == 2);

        assert(isscalar(i1) && isscalar(i2));

        D1 = mean(Differences(:,Cog,1,d,c));

        D2 = mean(Differences(:,Cog,2,d,c));

        StoredD1 = ...
            Stats.Tests.Results(i1).Statistics.MeanDifference;

        StoredD2 = ...
            Stats.Tests.Results(i2).Statistics.MeanDifference;

        E1 = CompareNumeric(StoredD1,D1,Tol);

        E2 = CompareNumeric(StoredD2,D2,Tol);

        E3 = CompareNumeric(F.DeltaAUC_REST1,D1,Tol);

        E4 = CompareNumeric(F.DeltaAUC_REST2,D2,Tol);

        E = max([E,E1,E2,E3,E4]);

        if abs(D1)>Tol && abs(D2)>Tol

            assert(sign(StoredD1) == sign(D1));

            assert(sign(StoredD2) == sign(D2));

            C = C+2;

        else

            NumNearZero = NumNearZero+1;

        end

        Sig1 = Stats.Tests.PHolm(i1)<Alpha;

        Sig2 = Stats.Tests.PHolm(i2)<Alpha;

        SameDirection = ...
            (StoredD1>0 && StoredD2>0) ...
            ||(StoredD1<0 && StoredD2<0);

        Large1 = abs(StoredD1)>=Threshold;

        Large2 = abs(StoredD2)>=Threshold;

        Replicated(c,d) = ...
            Sig1 && Sig2 && SameDirection;

        Retained(c,d) = ...
            Replicated(c,d) && Large1 && Large2;

        assert(F.Index_REST1 == i1);

        assert(F.Index_REST2 == i2);

        assert(F.Significant_REST1 == Sig1);

        assert(F.Significant_REST2 == Sig2);

        assert(F.LargeEnough_REST1 == Large1);

        assert(F.LargeEnough_REST2 == Large2);

        assert(F.BothSignificant == (Sig1 && Sig2));

        assert(F.SameDirection == SameDirection);

        assert(F.BothLargeEnough == (Large1 && Large2));

        assert(F.Replicated == Replicated(c,d));

        assert(F.RetainInMainText == Retained(c,d));

        C = C+16;

    end

end

end



function Archive = PermuteFilters(Archive,Order)
% PERMUTEFILTERS Consistently reorder prediction
% arrays, filter metadata and calibration arrays.

PredictionFields = {'R2','R2_Cova','LambdaOpt'};

for f = 1:numel(PredictionFields)

    Field = PredictionFields{f};

    Archive.Results.(Field) = PermuteDimension( ...
        Archive.Results.(Field),6,Order);

end

MetadataFields = { ...
    'FilterMethods','FilterCriteria','FilterLabels'};

for f = 1:numel(MetadataFields)

    Field = MetadataFields{f};

    Current = Archive.Results.(Field);

    Archive.Results.(Field) = Current(Order);

end

CalibrationFields = {'EffectiveK','RetainedPower'};

for f = 1:numel(CalibrationFields)

    Field = CalibrationFields{f};

    Archive.Results.(Field) = PermuteDimension( ...
        Archive.Results.(Field),4,Order);

end

end



function Archive = PermuteFactors(Archive,Order)
% PERMUTEFACTORS Apply a consistent behavioral
% factor permutation to a prediction archive.

Fields = {'R2','R2_Cova','LambdaOpt'};

for f = 1:numel(Fields)

    Field = Fields{f};

    Archive.Results.(Field) = PermuteDimension( ...
        Archive.Results.(Field),3,Order);

end

Archive.Results.FactorNames = ...
    Archive.Results.FactorNames(Order);

end



function Y = PermuteDimension(X,Dim,Order)
% PERMUTEDIMENSION Reorder one array dimension.

Indices = repmat({':'},1,max(ndims(X),Dim));

Indices{Dim} = Order;

Y = X(Indices{:});

end



function Archive = ConvertPrecision(Archive,Precision)
% CONVERTPRECISION Convert prediction result arrays
% without modifying pairing or calibration metadata.

Fields = {'R2','R2_Cova','LambdaOpt'};

for f = 1:numel(Fields)

    Field = Fields{f};

    Archive.Results.(Field) = cast( ...
        Archive.Results.(Field),Precision);

end

end



function [C,E,Info] = CheckRankingPermutation( ...
    Original,Permuted,FactorOrder,Tol)
% CHECKRANKINGPERMUTATION Verify ranking calculations
% and sensitivity to numerically indistinguishable
% AUC values following behavioral factor permutation.

C = 0;

E = 0;

NumChangedRankPairs = 0;

NumAffectedRankVectors = 0;

MaxRankingDifference = 0;

MaxRankPairAUCDifference = 0;

NumConfigurations = size(Original.MeanAUC,4);

for b = 1:numel(FactorOrder)

    for d = 1:2

        OriginalAUC = zeros(NumConfigurations,2);

        PermutedAUC = zeros(NumConfigurations,2);

        AllRanksIdentical = true;

        for s = 1:2

            OriginalAUC(:,s) = reshape( ...
                Original.MeanAUC(FactorOrder(b),s,d,:), ...
                [],1);

            PermutedAUC(:,s) = reshape( ...
                Permuted.MeanAUC(b,s,d,:),[],1);

            A = OriginalAUC(:,s);

            B = PermutedAUC(:,s);

            CurrentError = CompareNumeric(A,B,Tol);

            E = max(E,CurrentError);

            C = C+numel(A);

            RankA = tiedrank(A);

            RankB = tiedrank(B);

            if ~isequal(RankA,RankB)

                NumAffectedRankVectors = ...
                    NumAffectedRankVectors+1;

                AllRanksIdentical = false;

            end

            for i = 1:numel(A)-1

                for j = i+1:numel(A)

                    DifferenceA = A(i)-A(j);

                    DifferenceB = B(i)-B(j);

                    if sign(DifferenceA) ~= sign(DifferenceB)

                        assert(abs(DifferenceA) <= Tol);

                        assert(abs(DifferenceB) <= Tol);

                        NumChangedRankPairs = ...
                            NumChangedRankPairs+1;

                        MaxRankPairAUCDifference = max([ ...
                            MaxRankPairAUCDifference, ...
                            abs(DifferenceA), ...
                            abs(DifferenceB)]);

                    end

                    C = C+1;

                end

            end

        end

        ExpectedOriginal = IndependentRanking( ...
            OriginalAUC(:,1),OriginalAUC(:,2));

        ExpectedPermuted = IndependentRanking( ...
            PermutedAUC(:,1),PermutedAUC(:,2));

        ObservedOriginal = ...
            Original.RankingRho(FactorOrder(b),d);

        ObservedPermuted = Permuted.RankingRho(b,d);

        E1 = CompareNumeric( ...
            ObservedOriginal,ExpectedOriginal,Tol);

        E2 = CompareNumeric( ...
            ObservedPermuted,ExpectedPermuted,Tol);

        E = max([E,E1,E2]);

        C = C+2;

        if AllRanksIdentical

            CurrentError = CompareNumeric( ...
                ObservedOriginal,ObservedPermuted,Tol);

            E = max(E,CurrentError);

            C = C+1;

        end

        if isfinite(ObservedOriginal) ...
                &&isfinite(ObservedPermuted)

            MaxRankingDifference = max( ...
                MaxRankingDifference, ...
                abs(ObservedOriginal-ObservedPermuted));

        end

    end

end

Info = struct();

Info.NumChangedRankPairs = NumChangedRankPairs;

Info.NumAffectedRankVectors = NumAffectedRankVectors;

Info.MaxRankingDifference = MaxRankingDifference;

Info.MaxRankPairAUCDifference = ...
    MaxRankPairAUCDifference;

end



function [C,E] = CheckSummary(Stats,Y,Tol)
% CHECKSUMMARY Independently reconstruct descriptive
% behavioral summary tables.

C = 0;

E = 0;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

PS = find(strcmp(Stats.FactorNames,'ProcessingSpeed'));

assert(isscalar(Cog) && isscalar(PS));

K = Stats.KValues(:);

NK = numel(K);

NumConfigurations = size(Y,6);

TCog = Stats.Summary.BehaviorCognition;

TPS = Stats.Summary.BehaviorProcessingSpeed;

TCross = Stats.Summary.CrossSession;

assert(height(TCog) == NumConfigurations*4);

assert(height(TPS) == NumConfigurations*4);

assert(height(TCross) == NumConfigurations*2);

assert(isequal(TCog.Properties.VariableNames,{ ...
    'Filter','Session','Direction', ...
    'AUC','MaxR2','KAtMax'}));

assert(isequal(TPS.Properties.VariableNames,{ ...
    'Filter','Session','Direction', ...
    'MaxR2','KAtMax','NumPositive','FracPositive'}));

assert(isequal(TCross.Properties.VariableNames,{ ...
    'Filter','Direction','Spearman','MAD','Bias'}));

C = C+6;

i = 0;

j = 0;

for p = 1:NumConfigurations

    for s = 1:2

        for d = 1:2

            i = i+1;

            % Cognition.

            CogValues = double(Y(:,:,Cog,s,d,p));

            CogCurve = mean(CogValues,2);

            ExpectedAUC = mean( ...
                trapz(K,CogValues,1)/(K(end)-K(1)));

            [CogMaximum,CogIndex] = max(CogCurve);

            assert(strcmp( ...
                TCog.Filter(i),Stats.ConfigurationNames{p}));

            assert(TCog.Session(i) == s);

            assert(TCog.Direction(i) == d);

            E1 = CompareNumeric( ...
                TCog.AUC(i),ExpectedAUC,Tol);

            E2 = CompareNumeric( ...
                TCog.MaxR2(i),CogMaximum,Tol);

            assert(TCog.KAtMax(i) == K(CogIndex));

            % Processing Speed.

            PSCurve = mean( ...
                double(Y(:,:,PS,s,d,p)),2);

            [PSMaximum,PSIndex] = max(PSCurve);

            NumPositive = nnz(PSCurve>0);

            assert(strcmp( ...
                TPS.Filter(i),Stats.ConfigurationNames{p}));

            assert(TPS.Session(i) == s);

            assert(TPS.Direction(i) == d);

            E3 = CompareNumeric( ...
                TPS.MaxR2(i),PSMaximum,Tol);

            assert(TPS.KAtMax(i) == K(PSIndex));

            assert(TPS.NumPositive(i) == NumPositive);

            E4 = CompareNumeric( ...
                TPS.FracPositive(i),NumPositive/NK,Tol);

            E = max([E,E1,E2,E3,E4]);

            C = C+13;

        end

    end

    for d = 1:2

        j = j+1;

        A = mean(double(Y(:,:,Cog,1,d,p)),2);

        B = mean(double(Y(:,:,Cog,2,d,p)),2);

        ExpectedSpearman = IndependentRanking(A,B);

        ExpectedMAD = mean(abs(B-A));

        ExpectedBias = mean(B-A);

        assert(strcmp( ...
            TCross.Filter(j),Stats.ConfigurationNames{p}));

        assert(TCross.Direction(j) == d);

        E1 = CompareNumeric( ...
            TCross.Spearman(j),ExpectedSpearman,Tol);

        E2 = CompareNumeric( ...
            TCross.MAD(j),ExpectedMAD,Tol);

        E3 = CompareNumeric( ...
            TCross.Bias(j),ExpectedBias,Tol);

        E = max([E,E1,E2,E3]);

        C = C+5;

    end

end

assert(i == height(TCog));

assert(j == height(TCross));

C = C+2;

end



function [C,E,Info] = CheckEmpirical( ...
    Stats,ReferenceArchive,FilterArchive, ...
    Alpha,Threshold,Tol,TolInference)
% CHECKEMPIRICAL Independently reconstruct historical
% statistical expressions using migrated archives.
%
% The original historical scripts are not executed.

C = 0;

E = 0;

K = Stats.KValues(:);

X = K/Stats.NumRegions;

NK = numel(K);

M = Stats.Tests.NumSplits;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

% Independently identify the canonical filter order.

ExpectedLabels = { ...
    'Heat_Indices', ...
    'Heat_Power', ...
    'Regularized_Indices', ...
    'Regularized_Power'};

Order = zeros(1,4);

for p = 1:4

    Match = find(strcmp( ...
        FilterArchive.Results.FilterLabels, ...
        ExpectedLabels{p}));

    assert(isscalar(Match));

    Order(p) = Match;

    C = C+1;

end

YReference = double(ReferenceArchive.Results.R2);

YFilter = double( ...
    FilterArchive.Results.R2(:,:,:,:,:,Order));

YAll = cat(6,YReference,YFilter);

ReferenceAUC = reshape( ...
    trapz(X,YReference,1)/(X(end)-X(1)), ...
    M,4,2,2);

FilterAUC = reshape( ...
    trapz(X,YFilter,1)/(X(end)-X(1)), ...
    M,4,2,2,4);

ExpectedAUC = cat(5,ReferenceAUC,FilterAUC);

ExpectedCurves = reshape( ...
    mean(YAll,2),NK,4,2,2,5);

ExpectedMeanAUC = reshape( ...
    mean(ExpectedAUC,1),4,2,2,5);

E1 = CompareNumeric( ...
    Stats.AUC,ExpectedAUC,Tol);

E2 = CompareNumeric( ...
    Stats.MeanCurves,ExpectedCurves,Tol);

E3 = CompareNumeric( ...
    Stats.MeanAUC,ExpectedMeanAUC,Tol);

E = max([E,E1,E2,E3]);

C = C+numel(ExpectedAUC) ...
    +numel(ExpectedCurves)+numel(ExpectedMeanAUC);

% Reconstruct baseline contrasts directly.

ExpectedDifferences = zeros(M,4,2,2,8);

for p = 1:4

    ExpectedDifferences(:,:,:,:,p) = ...
        FilterAUC(:,:,:,:,p)-ReferenceAUC;

end

% Reconstruct the four historical within-layer
% comparisons using the smooth archive alone.

HistoricalPairs = [2,1;4,3;3,1;4,2];

for p = 1:4

    b = HistoricalPairs(p,1);

    a = HistoricalPairs(p,2);

    ExpectedDifferences(:,:,:,:,p+4) = ...
        FilterAUC(:,:,:,:,b)-FilterAUC(:,:,:,:,a);

end

E1 = CompareNumeric( ...
    Stats.ContrastDifferences,ExpectedDifferences,Tol);

E = max(E,E1);

C = C+numel(ExpectedDifferences);

% Independently recover realized partition sizes.

Splits = ReferenceArchive.PredOpts.Splits;

NumTrain = zeros(M,1);

NumTest = zeros(M,1);

for m = 1:M

    NumTrain(m) = PartitionSize(Splits.tt{m});

    NumTest(m) = PartitionSize(Splits.leftout{m});

end

Correction = 1/M+mean(NumTest./NumTrain);

NominalCorrection = 1/M+0.25;

E1 = CompareNumeric( ...
    Stats.CorrectionFactor,Correction,Tol);

E = max(E,E1);

C = C+1;

[C1,E1,~,ExpectedHolm] = CheckInferenceFamily( ...
    Stats,ExpectedDifferences,Correction, ...
    Alpha,TolInference);

C = C+C1;

E = max(E,E1);

NominalP = zeros(32,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:8

            h = h+1;

            D = ExpectedDifferences(:,Cog,s,d,c);

            Nominal = IndependentInference( ...
                D,NominalCorrection,Alpha);

            NominalP(h) = Nominal.P;

        end

    end

end

NominalHolm = IndependentHolm(NominalP);

% Verify descriptive calibration preservation.

ExpectedK = double( ...
    FilterArchive.Results.EffectiveK(:,:,:,Order));

ExpectedPower = double( ...
    FilterArchive.Results.RetainedPower(:,:,:,Order));

assert(isequal(Stats.EffectiveK,ExpectedK));

assert(isequal(Stats.RetainedPower,ExpectedPower));

C = C+numel(ExpectedK)+numel(ExpectedPower);

% Verify algebraic contrast identities.

D = Stats.ContrastDifferences;

IdentityErrors = [ ...
    CompareNumeric( ...
        D(:,:,:,:,5), ...
        D(:,:,:,:,2)-D(:,:,:,:,1),Tol); ...
    CompareNumeric( ...
        D(:,:,:,:,6), ...
        D(:,:,:,:,4)-D(:,:,:,:,3),Tol); ...
    CompareNumeric( ...
        D(:,:,:,:,7), ...
        D(:,:,:,:,3)-D(:,:,:,:,1),Tol); ...
    CompareNumeric( ...
        D(:,:,:,:,8), ...
        D(:,:,:,:,4)-D(:,:,:,:,2),Tol); ...
    CompareNumeric( ...
        D(:,:,:,:,5)+D(:,:,:,:,8), ...
        D(:,:,:,:,7)+D(:,:,:,:,6),Tol)];

E = max([E;IdentityErrors]);

C = C+5*numel(D(:,:,:,:,1));

[C1,E1] = CheckSummary(Stats,YAll,Tol);

C = C+C1;

E = max(E,E1);

[C1,E1,Replicated,Retained] = CheckReporting( ...
    Stats,ExpectedDifferences,Alpha,Threshold,Tol);

C = C+C1;

E = max(E,E1);

Info = struct();

Info.NumChangedDecisions = nnz( ...
    (NominalHolm<Alpha)~=(ExpectedHolm<Alpha));

Info.MaxIdentityError = max(IdentityErrors);

Info.EffectiveKRange = [ ...
    min(ExpectedK(:)),max(ExpectedK(:))];

Info.RetainedPowerRange = [ ...
    min(ExpectedPower(:)),max(ExpectedPower(:))];

Info.NumReplicated = nnz(Replicated);

Info.NumRetained = nnz(Retained);

end



function N = PartitionSize(Indices)
% PARTITIONSIZE Recover the number of participants
% represented by index vectors or logical masks.

if islogical(Indices)

    N = nnz(Indices);

else

    N = numel(Indices);

end

end



function ExpectFailure(FunctionHandle)
% EXPECTFAILURE Verify that an invalid input is
% rejected by the production function.
%
% Error identifiers are not constrained.

Failed = false;

try

    FunctionHandle();

catch

    Failed = true;

end

assert(Failed,'An invalid input was accepted.');

end



function ReportPass(t,TestNames,NumChecks,MaxError)
% REPORTPASS Display the outcome of a completed test.

fprintf('Test %02d passed: %s\n', ...
    t,TestNames{t});

fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
    NumChecks(t),MaxError(t));

end