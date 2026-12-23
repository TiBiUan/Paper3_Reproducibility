%% Validate_StatisticsLayer5
%
% Validate Paper3_StatisticsLayer5 using synthetic
% prediction archives for all seven graph operators.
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
%   9. Paired alternative-reference contrasts
%  10. Independent inference and Holm correction
%  11. Realized resampling correction
%  12. Cross-session reporting criteria
%  13. Equivalent and near-equivalent configurations
%  14. Historical behavioral summary tables
%  15. Archive and factor ordering invariance
%  16. Prediction precision
%  17. Invalid inputs and archive pairing
%  18. Optional empirical archive verification
%
% OPTIONAL INPUT
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing the seven migrated
%       Layer 5 prediction archives.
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
%   - All seven graph operator configurations are
%     represented.
%
%   - Exact equivalence between the normalized
%     Laplacian and diffusion alpha = 0 is prescribed
%     in the synthetic prediction arrays.
%
%   - This synthetic equivalence is not an assertion
%     of exact empirical prediction equivalence.
%
%   - Near-zero effects are compared numerically,
%     while logical reporting criteria are verified
%     against the stored inferential quantities.
%
%   - Ranking sensitivity to floating-point ties is
%     evaluated without rounding prediction values.
%
%   - Empirical validation does not modify or save
%     prediction archives.
%
% DEPENDENCIES
%
%   Paper3_StatisticsLayer5
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
% SEE ALSO
%
%   Validate_StatisticsLayer4,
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

Passed = false(18,1);
Executed = false(18,1);
NumChecks = zeros(18,1);
MaxError = zeros(18,1);

TestNames = { ...
    'Output structure and metadata'; ...
    'Canonical configuration identification'; ...
    'Atlas and spectral support'; ...
    'Independent normalized AUC'; ...
    'Historical integration conventions'; ...
    'Mean prediction curves'; ...
    'Cross-session curve agreement'; ...
    'Configuration-ranking agreement'; ...
    'Paired alternative-reference contrasts'; ...
    'Independent inference and Holm correction'; ...
    'Realized resampling correction'; ...
    'Cross-session reporting'; ...
    'Equivalent and near-equivalent configurations'; ...
    'Historical behavioral summaries'; ...
    'Archive and factor ordering invariance'; ...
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

NumConfigurations = 7;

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

ExpectedFields = { ...
    'NormL','UnnormL','Adj','Mod', ...
    'Diff0','Diff05','Diff1'};

ExpectedNames = { ...
    'Normalized Laplacian', ...
    'Unnormalized Laplacian', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion 0', ...
    'Diffusion 0.5', ...
    'Diffusion 1'};

ExpectedIdentifiers = { ...
    'Normalized', ...
    'Laplacian', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion_0', ...
    'Diffusion_05', ...
    'Diffusion_1'};

GSONames = { ...
    'normalized', ...
    'laplacian', ...
    'adjacency', ...
    'modularity', ...
    'diffusion', ...
    'diffusion', ...
    'diffusion'};

AlphaLevels = [0,0,0,0,0,0.5,1];

EigenvalueOrders = { ...
    'ascend','ascend', ...
    'descend','descend','descend', ...
    'descend','descend'};

fprintf('\nLayer 5 statistical validation\n');
fprintf('Participants: %d\n',S);
fprintf('Outer partitions: %d\n',M);
fprintf('Inner folds: %d\n',J);
fprintf('Regions: %d\n',R);
fprintf('Spectral cutoffs: %d\n',NK);
fprintf('Graph operator configurations: %d\n', ...
    NumConfigurations);
fprintf('Primary hypotheses: 24\n\n');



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


%% 4.1. Reference prediction curves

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


%% 4.2. Prescribe Cognition effects

% Dimensions:
%
%   Alternative x Session x Direction

PrescribedEffects = zeros(6,2,2);

% Low-pass effects.

PrescribedEffects(:,:,1) = [ ...
    -0.030,-0.025; ...
     0.025, 0.030; ...
     0.030,-0.030; ...
     0.000, 0.000; ...
     0.004, 0.005; ...
    -0.020,-0.025];

% High-pass effects.

PrescribedEffects(:,:,2) = [ ...
     0.020, 0.025; ...
    -0.020,-0.025; ...
     0.005, 0.006; ...
     0.000, 0.000; ...
     0.030, 0.000; ...
     0.035, 0.030];

PrescribedRetained = logical([ ...
    1,1; ...
    1,1; ...
    0,0; ...
    0,0; ...
    0,0; ...
    1,1]);

PrescribedReplicated = logical([ ...
    1,1; ...
    1,1; ...
    0,1; ...
    0,0; ...
    1,0; ...
    1,1]);


%% 4.3. Construct the seven archives

Archives = cell(1,NumConfigurations);

for p = 1:NumConfigurations

    Y = YReference;

    % Configuration 1 is the reference.
    %
    % Configuration 5 is an exactly equivalent
    % synthetic diffusion alpha = 0 configuration.

    if p ~= 1 && p ~= 5

        c = p-1;

        % Non-Cognition effects.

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

        % Cognition effects.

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
                    +PrescribedEffects(c,s,d) ...
                    +Shape+Noise;

            end

        end

    end

    Current = BuildArchive( ...
        Y,PredOpts,Cfg,K, ...
        FactorNames,SubjectIndices);

    Current.Results.PropertyIndex = 3;

    Current.Results.GraphShiftOperator = ...
        GSONames{p};

    Current.Results.Alpha = AlphaLevels(p);

    Current.Results.EigenvalueOrder = ...
        EigenvalueOrders{p};

    Archives{p} = Current;

end

assert(isequal( ...
    Archives{1}.Results.R2, ...
    Archives{5}.Results.R2));



%% 5. Execute the production function

AnalysisTimer = tic;

Stats = Paper3_StatisticsLayer5( ...
    Archives,Alpha,MinAbsDeltaAUC);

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
    'GSONames', ...
    'AlphaLevels', ...
    'EigenvalueOrders', ...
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
    'ReferenceAUC', ...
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
    'Layer',5, ...
    'LayerName', ...
        'Graph shift operators and diffusion embeddings', ...
    'PredictionMetric','R2', ...
    'PrimaryFactor','Cognition', ...
    'NumConfigurations',7, ...
    'NumScientificContrasts',6, ...
    'NumHypotheses',24, ...
    'NumCrossSessionComparisons',12, ...
    'IntegrationConvention', ...
        'Actual spectral fractions', ...
    'PredictionIntegrationPrecision','double', ...
    'AtlasScale',3, ...
    'IsCortexOnly',true, ...
    'ReferencePropertyIndex',3, ...
    'ReferencePropertyName','NormalizedFiberDensity', ...
    'ReferenceConfiguration','NormL', ...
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
    'AUC',[M,4,2,2,7]; ...
    'MeanAUC',[4,2,2,7]; ...
    'MeanCurves',[NK,4,2,2,7]; ...
    'ReferenceAUC',[M,4,2,2]; ...
    'ContrastDifferences',[M,4,2,2,6]; ...
    'ContrastEffectREST1',[4,2,6]; ...
    'ContrastEffectREST2',[4,2,6]; ...
    'ContrastSameSign',[4,2,6]; ...
    'CurveSpearman',[4,2,7]; ...
    'CurvePearson',[4,2,7]; ...
    'CurveMAD',[4,2,7]; ...
    'CurveBias',[4,2,7]; ...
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

assert(Stats.Tests.NumContrasts == 24);
assert(numel(Stats.CrossSessionFindings) == 12);
assert(height(Stats.ContrastMetadata) == 24);
assert(numel(Stats.ArchiveInfo) == 7);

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

assert(isequal(Stats.GSONames,GSONames));
assert(isequal(Stats.AlphaLevels,AlphaLevels));

assert(isequal( ...
    Stats.EigenvalueOrders,EigenvalueOrders));

assert(Stats.ReferenceIndex == 1);
assert(isequal(Stats.ContrastIndices,2:7));

T = Stats.ConfigurationMetadata;

assert(height(T) == 7);

assert(isequal(T.ConfigurationIndex,(1:7)'));

assert(isequal( ...
    T.ConfigurationField,string(ExpectedFields(:))));

assert(isequal( ...
    T.ConfigurationName,string(ExpectedNames(:))));

assert(isequal( ...
    T.ArchiveIdentifier, ...
    string(ExpectedIdentifiers(:))));

assert(isequal(T.IsReference,[true;false(6,1)]));

assert(isequal(T.PropertyIndex,3*ones(7,1)));

assert(isequal( ...
    T.GraphShiftOperator,string(GSONames(:))));

assert(isequal(T.Alpha,AlphaLevels(:)));

assert(isequal( ...
    T.EigenvalueOrder,string(EigenvalueOrders(:))));

NumChecks(t) = 18;

for p = 1:7

    A = Stats.ArchiveInfo{p};

    assert(strcmp( ...
        A.ConfigurationField,ExpectedFields{p}));

    assert(strcmp( ...
        A.ConfigurationName,ExpectedNames{p}));

    assert(strcmp( ...
        A.ArchiveIdentifier,ExpectedIdentifiers{p}));

    assert(A.PropertyIndex == 3);

    assert(A.IsReference == (p == 1));

    assert(strcmp( ...
        A.GraphShiftOperator,GSONames{p}));

    assert(A.Alpha == AlphaLevels(p));

    assert(strcmp( ...
        A.EigenvalueOrder,EigenvalueOrders{p}));

    NumChecks(t) = NumChecks(t)+8;

end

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

for p = 1:7

    A = Stats.ArchiveInfo{p};

    assert(A.Scale == 3);
    assert(A.IsCortexOnly);
    assert(A.NumRegions == R);
    assert(A.NumConfigurations == 1);
    assert(A.NumCutoffs == NK);

    assert(isequal( ...
        double(A.RegionIndices(:)), ...
        double(RegionIndices(:))));

    assert(isequal(double(A.KValues(:)),K));

    E = CompareNumeric( ...
        double(A.ActualSpectralFractions(:)), ...
        X,Tol);

    MaxError(t) = max(MaxError(t),E);

    NumChecks(t) = NumChecks(t)+8;

end

fprintf('Spectral integration bounds: [%.12g, %.12g]\n', ...
    X(1),X(end));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 9. Test 4: Independent normalized AUC

t = 4;
Executed(t) = true;

ExpectedAUC = zeros(M,4,2,2,7);

for p = 1:7

    Y = double(Archives{p}.Results.R2);

    for b = 1:4

        for s = 1:2

            for d = 1:2

                ExpectedAUC(:,b,s,d,p) = ...
                    IndependentAUC(X,Y(:,:,b,s,d))';

            end

        end

    end

end

ExpectedMeanAUC = reshape( ...
    sum(ExpectedAUC,1)/M,4,2,2,7);

E1 = CompareNumeric( ...
    Stats.AUC,ExpectedAUC,Tol);

E2 = CompareNumeric( ...
    Stats.MeanAUC,ExpectedMeanAUC,Tol);

E3 = CompareNumeric( ...
    Stats.ReferenceAUC,ExpectedAUC(:,:,:,:,1),Tol);

MaxError(t) = max([E1,E2,E3]);

NumChecks(t) = numel(ExpectedAUC) ...
    +numel(ExpectedMeanAUC) ...
    +numel(Stats.ReferenceAUC);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 10. Test 5: Historical integration conventions

t = 5;
Executed(t) = true;

HistoricalAUC = zeros(size(ExpectedAUC));

HistoricalKAUC = zeros(size(ExpectedAUC));

for p = 1:7

    Y = double(Archives{p}.Results.R2);

    HistoricalAUC(:,:,:,:,p) = reshape( ...
        trapz(X,Y,1)/(X(end)-X(1)), ...
        M,4,2,2);

    HistoricalKAUC(:,:,:,:,p) = reshape( ...
        trapz(K,Y,1)/(K(end)-K(1)), ...
        M,4,2,2);

end

E1 = CompareNumeric( ...
    Stats.AUC,HistoricalAUC,Tol);

E2 = CompareNumeric( ...
    Stats.AUC,HistoricalKAUC,Tol);

% Verify the nonuniform terminal spectral step.

TerminalOnly = zeros(NK,1);

TerminalOnly(end) = 1;

ActualTerminalAUC = ...
    IndependentAUC(X,TerminalOnly);

ExpectedTerminalAUC = ...
    (X(end)-X(end-1))/(2*(X(end)-X(1)));

UniformTerminalAUC = IndependentAUC( ...
    linspace(X(1),X(end),NK)',TerminalOnly);

E3 = CompareNumeric( ...
    ActualTerminalAUC,ExpectedTerminalAUC,Tol);

assert(abs( ...
    ActualTerminalAUC-UniformTerminalAUC) > 1e-4);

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

ExpectedCurves = zeros(NK,4,2,2,7);

for p = 1:7

    Y = double(Archives{p}.Results.R2);

    ExpectedCurves(:,:,:,:,p) = reshape( ...
        mean(Y,2),NK,4,2,2);

end

MaxError(t) = CompareNumeric( ...
    Stats.MeanCurves,ExpectedCurves,Tol);

NumChecks(t) = numel(ExpectedCurves);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 12. Test 7: Cross-session curve agreement

t = 7;
Executed(t) = true;

ExpectedSpearman = nan(4,2,7);
ExpectedPearson = nan(4,2,7);
ExpectedMAD = nan(4,2,7);
ExpectedBias = nan(4,2,7);

for b = 1:4

    for d = 1:2

        for p = 1:7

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

t = 8;
Executed(t) = true;

ExpectedRanking = nan(4,2);

NumTiedVectors = 0;

for b = 1:4

    for d = 1:2

        A = reshape(Stats.MeanAUC(b,1,d,:),[],1);

        B = reshape(Stats.MeanAUC(b,2,d,:),[],1);

        % Independently calculate Spearman correlation
        % as Pearson correlation of average ranks.

        RankA = tiedrank(A);

        RankB = tiedrank(B);

        ExpectedRanking(b,d) = corr( ...
            RankA,RankB,'Type','Pearson');

        assert(A(1) == A(5));
        assert(B(1) == B(5));

        assert(RankA(1) == RankA(5));
        assert(RankB(1) == RankB(5));

        NumTiedVectors = NumTiedVectors+2;

        NumChecks(t) = NumChecks(t)+4;

    end

end

MaxError(t) = CompareNumeric( ...
    Stats.RankingRho,ExpectedRanking,Tol);

NumChecks(t) = NumChecks(t)+numel(ExpectedRanking);

fprintf('Ranking vectors with prescribed ties: %d\n', ...
    NumTiedVectors);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 14. Test 9: Paired alternative-reference contrasts

t = 9;
Executed(t) = true;

ExpectedDifferences = zeros(M,4,2,2,6);

ExpectedComparisons = cell(1,6);

for c = 1:6

    p = c+1;

    ExpectedDifferences(:,:,:,:,c) = ...
        ExpectedAUC(:,:,:,:,p) ...
        -ExpectedAUC(:,:,:,:,1);

    ExpectedComparisons{c} = sprintf( ...
        '%s_minus_NormL',ExpectedFields{p});

end

MaxError(t) = CompareNumeric( ...
    Stats.ContrastDifferences,ExpectedDifferences,Tol);

assert(isequal( ...
    Stats.ComparisonNames,ExpectedComparisons));

assert(isequal( ...
    Stats.ReferenceAUC,Stats.AUC(:,:,:,:,1)));

NumChecks(t) = numel(ExpectedDifferences)+2;

T = Stats.ContrastMetadata;

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:6

            h = h+1;

            p = c+1;

            Name = sprintf('%s_%s_%s', ...
                ExpectedComparisons{c}, ...
                SessionNames{s},DirectionNames{d});

            assert(T.ContrastIndex(h) == c);

            assert(T.ConfigurationIndex(h) == p);

            assert(T.SessionIndex(h) == s);

            assert(T.DirectionIndex(h) == d);

            assert(strcmp(T.Name(h),Name));

            assert(strcmp( ...
                T.Comparison(h),ExpectedComparisons{c}));

            assert(strcmp( ...
                Stats.Tests.Results(h).Name,Name));

            assert(isequal( ...
                Stats.Tests.Results(h).X(:),X));

            A = Stats.Tests.Results(h).AUCA;

            B = Stats.Tests.Results(h).AUCB;

            D = Stats.Tests.Results(h).Difference;

            E1 = CompareNumeric( ...
                A,ExpectedAUC(:,Cog,s,d,1),Tol);

            E2 = CompareNumeric( ...
                B,ExpectedAUC(:,Cog,s,d,p),Tol);

            E3 = CompareNumeric( ...
                D,ExpectedDifferences(:,Cog,s,d,c),Tol);

            assert(isequal( ...
                D,Stats.ContrastDifferences(:,Cog,s,d,c)));

            MaxError(t) = max([ ...
                MaxError(t),E1,E2,E3]);

            NumChecks(t) = NumChecks(t)+9+3*M;

        end

    end

end

assert(h == 24);

assert(numel(unique(T.Name)) == 24);

NumChecks(t) = NumChecks(t)+2;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 15. Test 10: Independent inference and Holm correction

t = 10;
Executed(t) = true;

Correction = 1/M+mean(NumTest./NumTrain);

ExpectedP = zeros(24,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:6

            h = h+1;

            D = ExpectedDifferences(:,Cog,s,d,c);

            Independent = IndependentInference( ...
                D,Correction,Alpha);

            Actual = Stats.Tests.Results(h).Statistics;

            E = CompareInference( ...
                Actual,Independent,TolInference);

            MaxError(t) = max(MaxError(t),E);

            ExpectedP(h) = Independent.P;

            NumChecks(t) = NumChecks(t)+10;

        end

    end

end

ExpectedPHolm = IndependentHolm(ExpectedP);

E1 = CompareNumeric( ...
    Stats.Tests.P,ExpectedP,TolInference);

E2 = CompareNumeric( ...
    Stats.Tests.PHolm,ExpectedPHolm,TolInference);

assert(isequal( ...
    Stats.Tests.Significant,ExpectedPHolm<Alpha));

assert(strcmp(Stats.Tests.CorrectionMethod,'Holm'));

assert(Stats.Tests.NumContrasts == 24);

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t)+74;

fprintf('Independent raw p-value error: %.12g\n',E1);

fprintf('Independent Holm p-value error: %.12g\n',E2);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 16. Test 11: Realized resampling correction

t = 11;
Executed(t) = true;

RealizedRatio = mean(NumTest./NumTrain);

RealizedCorrection = 1/M+RealizedRatio;

NominalRatio = 0.25;

NominalCorrection = 1/M+NominalRatio;

E1 = CompareNumeric( ...
    Stats.TestTrainRatio,RealizedRatio,Tol);

E2 = CompareNumeric( ...
    Stats.CorrectionFactor,RealizedCorrection,Tol);

E3 = CompareNumeric( ...
    Stats.Tests.Correction,RealizedCorrection,Tol);

assert(isequal(Stats.Resampling.NumTrain(:),NumTrain));

assert(isequal(Stats.Resampling.NumTest(:),NumTest));

NominalP = zeros(24,1);

RealizedP = zeros(24,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:6

            h = h+1;

            D = Stats.ContrastDifferences(:,Cog,s,d,c);

            Nominal = IndependentInference( ...
                D,NominalCorrection,Alpha);

            Realized = IndependentInference( ...
                D,RealizedCorrection,Alpha);

            NominalP(h) = Nominal.P;

            RealizedP(h) = Realized.P;

            E = CompareInference( ...
                Stats.Tests.Results(h).Statistics, ...
                Realized,TolInference);

            MaxError(t) = max(MaxError(t),E);

            NumChecks(t) = NumChecks(t)+10;

        end

    end

end

NominalHolm = IndependentHolm(NominalP);

RealizedHolm = IndependentHolm(RealizedP);

E4 = CompareNumeric( ...
    Stats.Tests.PHolm,RealizedHolm,TolInference);

MaxError(t) = max([MaxError(t),E1,E2,E3,E4]);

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

NumChecks(t) = NumChecks(t)+2*M+28;

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 17. Test 12: Cross-session reporting


%% 17.1. Independently reconstruct reporting criteria

t = 12;
Executed(t) = true;

Findings = Stats.CrossSessionFindings;

ExpectedRetained = false(6,2);

ExpectedReplicated = false(6,2);

NumNearZeroComparisons = 0;

for c = 1:6

    for d = 1:2

        i = FindCrossSession( ...
            Findings,ExpectedComparisons{c}, ...
            DirectionNames{d});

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

        D1 = mean(ExpectedDifferences(:,Cog,1,d,c));

        D2 = mean(ExpectedDifferences(:,Cog,2,d,c));

        StoredD1 = ...
            Stats.Tests.Results(i1).Statistics.MeanDifference;

        StoredD2 = ...
            Stats.Tests.Results(i2).Statistics.MeanDifference;

        E1 = CompareNumeric(StoredD1,D1,Tol);

        E2 = CompareNumeric(StoredD2,D2,Tol);

        E3 = CompareNumeric(F.DeltaAUC_REST1,D1,Tol);

        E4 = CompareNumeric(F.DeltaAUC_REST2,D2,Tol);

        MaxError(t) = max([ ...
            MaxError(t),E1,E2,E3,E4]);

        % Independently reconstructed signs are
        % meaningful only for resolved effects.

        if abs(D1)>Tol && abs(D2)>Tol

            assert(sign(StoredD1) == sign(D1));

            assert(sign(StoredD2) == sign(D2));

            NumChecks(t) = NumChecks(t)+2;

        else

            NumNearZeroComparisons = ...
                NumNearZeroComparisons+1;

        end

        % Logical reporting must agree exactly with
        % the inferential quantities actually stored.

        Sig1 = Stats.Tests.PHolm(i1)<Alpha;

        Sig2 = Stats.Tests.PHolm(i2)<Alpha;

        SameDirection = ...
            (StoredD1>0 && StoredD2>0) ...
            ||(StoredD1<0 && StoredD2<0);

        Large1 = abs(StoredD1)>=MinAbsDeltaAUC;

        Large2 = abs(StoredD2)>=MinAbsDeltaAUC;

        Replicated = Sig1 && Sig2 && SameDirection;

        Retained = Replicated && Large1 && Large2;

        ExpectedReplicated(c,d) = Replicated;

        ExpectedRetained(c,d) = Retained;

        assert(F.Index_REST1 == i1);
        assert(F.Index_REST2 == i2);

        assert(F.Significant_REST1 == Sig1);
        assert(F.Significant_REST2 == Sig2);

        assert(F.LargeEnough_REST1 == Large1);
        assert(F.LargeEnough_REST2 == Large2);

        assert(F.BothSignificant == (Sig1 && Sig2));

        assert(F.SameDirection == SameDirection);

        assert(F.BothLargeEnough == (Large1 && Large2));

        assert(F.Replicated == Replicated);

        assert(F.RetainInMainText == Retained);

        NumChecks(t) = NumChecks(t)+16;

    end

end


%% 17.2. Verify prescribed synthetic outcomes

assert(isequal(ExpectedRetained,PrescribedRetained));

assert(isequal( ...
    ExpectedReplicated,PrescribedReplicated));

assert(nnz(ExpectedRetained) == 6);

assert(nnz(ExpectedReplicated) == 8);

NumChecks(t) = NumChecks(t)+26;


%% 17.3. Verify descriptive effects

ExpectedREST1 = reshape( ...
    mean(ExpectedDifferences(:,:,1,:,:),1),4,2,6);

ExpectedREST2 = reshape( ...
    mean(ExpectedDifferences(:,:,2,:,:),1),4,2,6);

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

ActualEffects = zeros(6,2,2);

for c = 1:6

    for s = 1:2

        for d = 1:2

            ActualEffects(c,s,d) = mean( ...
                Stats.ContrastDifferences(:,Cog,s,d,c));

        end

    end

end

E3 = CompareNumeric( ...
    ActualEffects,PrescribedEffects,Tol);

MaxError(t) = max([MaxError(t),E1,E2,E3]);

NumChecks(t) = NumChecks(t) ...
    +2*numel(ExpectedREST1) ...
    +nnz(Resolved)+numel(StoredSameSign) ...
    +numel(PrescribedEffects);


%% 17.4. Verify reporting threshold independence

StrictStats = Paper3_StatisticsLayer5( ...
    Archives,Alpha,0.1);

assert(isequaln(StrictStats.Tests,Stats.Tests));

assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Findings.Replicated]));

assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));

NumChecks(t) = NumChecks(t)+25;

fprintf('Comparisons involving near-zero effects: %d\n', ...
    NumNearZeroComparisons);

fprintf('Matched cross-session comparisons: %d\n', ...
    numel(Findings));

fprintf('Replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('Retained comparisons: %d\n', ...
    nnz(ExpectedRetained));

fprintf('Prescribed effect maximum error: %.12g\n',E3);

for c = 1:6

    fprintf('  %-22s Low: %d | High: %d\n', ...
        ExpectedComparisons{c}, ...
        ExpectedRetained(c,1),ExpectedRetained(c,2));

end

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 18. Test 13: Equivalent and near-equivalent configurations


%% 18.1. Exact synthetic equivalence

t = 13;
Executed(t) = true;

assert(isequal( ...
    Stats.AUC(:,:,:,:,1), ...
    Stats.AUC(:,:,:,:,5)));

assert(isequal( ...
    Stats.MeanAUC(:,:,:,1), ...
    Stats.MeanAUC(:,:,:,5)));

assert(isequal( ...
    Stats.MeanCurves(:,:,:,:,1), ...
    Stats.MeanCurves(:,:,:,:,5)));

D = Stats.ContrastDifferences(:,:,:,:,4);

assert(all(D(:) == 0));

assert(all(Stats.ContrastEffectREST1(:,:,4) == 0,'all'));

assert(all(Stats.ContrastEffectREST2(:,:,4) == 0,'all'));

assert(~any(Stats.ContrastSameSign(:,:,4),'all'));

NumChecks(t) = numel(D) ...
    +numel(Stats.AUC(:,:,:,:,1)) ...
    +numel(Stats.MeanAUC(:,:,:,1)) ...
    +numel(Stats.MeanCurves(:,:,:,:,1)) ...
    +24;


%% 18.2. Zero-variance inference

Indices = find(Stats.ContrastMetadata.ContrastIndex == 4);

assert(numel(Indices) == 4);

for h = reshape(Indices,1,[])

    T = Stats.Tests.Results(h).Statistics;

    assert(T.MeanDifference == 0);
    assert(T.StdDifference == 0);
    assert(T.VarianceDifference == 0);
    assert(T.SE == 0);
    assert(T.T == 0);
    assert(T.P == 1);

    assert(all(T.CI == 0));

    assert(Stats.Tests.PHolm(h) == 1);

    assert(~Stats.Tests.Significant(h));

    NumChecks(t) = NumChecks(t)+10;

end

for d = 1:2

    i = FindCrossSession( ...
        Findings,'Diff0_minus_NormL',DirectionNames{d});

    assert(~Findings(i).SameDirection);
    assert(~Findings(i).Replicated);
    assert(~Findings(i).RetainInMainText);

    NumChecks(t) = NumChecks(t)+3;

end


%% 18.3. Near-equivalent prediction arrays

NearArchives = Archives;

NearEffect = 1e-9;

NearArchives{5}.Results.R2 = ...
    NearArchives{5}.Results.R2+NearEffect;

NearStats = Paper3_StatisticsLayer5( ...
    NearArchives,Alpha,MinAbsDeltaAUC);

NearD = NearStats.ContrastDifferences(:,:,:,:,4);

E = CompareNumeric( ...
    NearD,NearEffect*ones(size(NearD)),Tol);

MaxError(t) = max(MaxError(t),E);

NumChecks(t) = NumChecks(t)+numel(NearD);

for h = reshape(Indices,1,[])

    T = NearStats.Tests.Results(h).Statistics;

    assert(T.MeanDifference > 0);

    E = CompareNumeric( ...
        T.MeanDifference,NearEffect,Tol);

    MaxError(t) = max(MaxError(t),E);

    NumChecks(t) = NumChecks(t)+2;

end

for d = 1:2

    i = FindCrossSession( ...
        NearStats.CrossSessionFindings, ...
        'Diff0_minus_NormL',DirectionNames{d});

    F = NearStats.CrossSessionFindings(i);

    assert(F.SameDirection);

    assert(~F.LargeEnough_REST1);
    assert(~F.LargeEnough_REST2);

    assert(~F.RetainInMainText);

    NumChecks(t) = NumChecks(t)+4;

end

% Other contrasts must remain unchanged before
% multiplicity correction.

OtherContrasts = [1:3,5:6];

assert(isequal( ...
    NearStats.ContrastDifferences(:,:,:,:,OtherContrasts), ...
    Stats.ContrastDifferences(:,:,:,:,OtherContrasts)));

OtherHypotheses = setdiff(1:24,Indices);

assert(isequal( ...
    NearStats.Tests.P(OtherHypotheses), ...
    Stats.Tests.P(OtherHypotheses)));

NumChecks(t) = NumChecks(t)+2;


%% 18.4. Constant configuration-ranking vectors

ConstantArchives = Archives;

for p = 1:7

    ConstantArchives{p}.Results.R2 = ...
        Archives{1}.Results.R2;

end

ConstantStats = Paper3_StatisticsLayer5( ...
    ConstantArchives,Alpha,MinAbsDeltaAUC);

assert(all(isnan(ConstantStats.RankingRho(:))));

assert(all(ConstantStats.Tests.P == 1));

assert(all(ConstantStats.Tests.PHolm == 1));

assert(~any( ...
    [ConstantStats.CrossSessionFindings.Replicated]));

assert(~any( ...
    [ConstantStats.CrossSessionFindings.RetainInMainText]));

NumChecks(t) = NumChecks(t)+80;

fprintf('Exact-equivalence contrasts verified: %d\n', ...
    numel(Indices));

fprintf('Near-equivalence prescribed effect: %.12g\n', ...
    NearEffect);

fprintf('Near-equivalence maximum error: %.12g\n', ...
    MaxError(t));

fprintf('Constant ranking vectors correctly undefined: 8\n');

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 19. Test 14: Historical behavioral summary tables

t = 14;
Executed(t) = true;

[C,E] = CheckSummary(Stats,Archives,Tol);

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



%% 20. Test 15: Archive and factor ordering invariance


%% 20.1. Archive permutation

t = 15;
Executed(t) = true;

Order = randperm(Stream,7);

PermutedStats = Paper3_StatisticsLayer5( ...
    Archives(Order),Alpha,MinAbsDeltaAUC);

assert(isequaln(PermutedStats,Stats));

NumChecks(t) = NumChecks(t)+1;


%% 20.2. Production archive ordering

ProductionOrder = [2,1,3:7];

ProductionStats = Paper3_StatisticsLayer5( ...
    Archives(ProductionOrder),Alpha,MinAbsDeltaAUC);

assert(isequaln(ProductionStats,Stats));

NumChecks(t) = NumChecks(t)+1;


%% 20.3. Column cell orientation and default arguments

ColumnStats = Paper3_StatisticsLayer5( ...
    Archives(:),Alpha,MinAbsDeltaAUC);

DefaultStats = Paper3_StatisticsLayer5(Archives);

assert(isequaln(ColumnStats,Stats));

assert(isequaln(DefaultStats,Stats));

NumChecks(t) = NumChecks(t)+2;


%% 20.4. Behavioral factor permutation

FactorOrder = [4,3,1,2];

PermutedArchives = cell(1,7);

for p = 1:7

    PermutedArchives{p} = PermuteFactors( ...
        Archives{p},FactorOrder);

end

FactorStats = Paper3_StatisticsLayer5( ...
    PermutedArchives,Alpha,MinAbsDeltaAUC);

assert(isequal( ...
    FactorStats.FactorNames,FactorNames(FactorOrder)));

NumChecks(t) = NumChecks(t)+1;

FieldsDim2 = { ...
    'AUC', ...
    'MeanCurves', ...
    'ReferenceAUC', ...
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

MaxError(t) = max([MaxError(t),E1,E2]);

NumChecks(t) = NumChecks(t)+96;

[C,E] = CheckSummary( ...
    FactorStats,PermutedArchives,Tol);

NumChecks(t) = NumChecks(t)+C;

MaxError(t) = max(MaxError(t),E);

fprintf('Affected ranking vectors: %d\n', ...
    RankingInfo.NumAffectedRankVectors);

fprintf('Changed pairwise rank relationships: %d\n', ...
    RankingInfo.NumChangedRankPairs);

fprintf('Maximum AUC difference within changed pairs: %.12g\n', ...
    RankingInfo.MaxRankPairAUCDifference);

fprintf('Maximum numerical ranking sensitivity: %.12g\n', ...
    RankingInfo.MaxRankingDifference);

fprintf('Archive permutation: exact agreement\n');

fprintf('Production ordering: exact agreement\n');

fprintf('Column cell orientation: exact agreement\n');

fprintf('Default arguments: exact agreement\n');

fprintf('Factor permutation maximum error: %.12g\n', ...
    MaxError(t));

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 21. Test 16: Prediction precision


%% 21.1. Single versus explicitly converted double

t = 16;
Executed(t) = true;

SingleArchives = ConvertPrecision(Archives,'single');

ConvertedArchives = ConvertPrecision( ...
    SingleArchives,'double');

SingleStats = Paper3_StatisticsLayer5( ...
    SingleArchives,Alpha,MinAbsDeltaAUC);

ConvertedStats = Paper3_StatisticsLayer5( ...
    ConvertedArchives,Alpha,MinAbsDeltaAUC);

% ArchiveInfo records input precision and is
% intentionally different between these executions.

SingleComparable = rmfield(SingleStats,'ArchiveInfo');

ConvertedComparable = rmfield( ...
    ConvertedStats,'ArchiveInfo');

assert(isequaln(SingleComparable,ConvertedComparable));

NumChecks(t) = NumChecks(t)+1;

for p = 1:7

    assert(strcmp( ...
        SingleStats.ArchiveInfo{p}.PredictionPrecision, ...
        'single'));

    assert(strcmp( ...
        ConvertedStats.ArchiveInfo{p}.PredictionPrecision, ...
        'double'));

    NumChecks(t) = NumChecks(t)+2;

end


%% 21.2. Independently validate quantized predictions

ExpectedSingleAUC = zeros(size(Stats.AUC));

ExpectedSingleCurves = zeros(size(Stats.MeanCurves));

for p = 1:7

    Y = double(SingleArchives{p}.Results.R2);

    ExpectedSingleAUC(:,:,:,:,p) = reshape( ...
        trapz(X,Y,1)/(X(end)-X(1)),M,4,2,2);

    ExpectedSingleCurves(:,:,:,:,p) = reshape( ...
        mean(Y,2),NK,4,2,2);

end

E1 = CompareNumeric( ...
    SingleStats.AUC,ExpectedSingleAUC,Tol);

E2 = CompareNumeric( ...
    SingleStats.MeanCurves,ExpectedSingleCurves,Tol);

ExpectedSingleDifferences = zeros( ...
    size(Stats.ContrastDifferences));

for c = 1:6

    ExpectedSingleDifferences(:,:,:,:,c) = ...
        ExpectedSingleAUC(:,:,:,:,c+1) ...
        -ExpectedSingleAUC(:,:,:,:,1);

end

E3 = CompareNumeric( ...
    SingleStats.ContrastDifferences, ...
    ExpectedSingleDifferences,Tol);

MaxError(t) = max([E1,E2,E3]);

NumChecks(t) = NumChecks(t) ...
    +numel(ExpectedSingleAUC) ...
    +numel(ExpectedSingleCurves) ...
    +numel(ExpectedSingleDifferences);


%% 21.3. Mixed archive precision

MixedArchives = Archives;

MixedArchives([2,4,6]) = ...
    SingleArchives([2,4,6]);

MixedStats = Paper3_StatisticsLayer5( ...
    MixedArchives,Alpha,MinAbsDeltaAUC);

ExpectedMixedAUC = Stats.AUC;

ExpectedMixedAUC(:,:,:,:,[2,4,6]) = ...
    SingleStats.AUC(:,:,:,:,[2,4,6]);

E = CompareNumeric( ...
    MixedStats.AUC,ExpectedMixedAUC,Tol);

MaxError(t) = max(MaxError(t),E);

NumChecks(t) = NumChecks(t)+numel(ExpectedMixedAUC);


%% 21.4. Quantization error relative to original inputs

QuantizationAUC = max(abs( ...
    SingleStats.AUC(:)-Stats.AUC(:)));

QuantizationCurve = max(abs( ...
    SingleStats.MeanCurves(:)-Stats.MeanCurves(:)));

QuantizationContrast = max(abs( ...
    SingleStats.ContrastDifferences(:) ...
    -Stats.ContrastDifferences(:)));

% Conservative bound based on the actual maximum
% input quantization error.
%
% Normalized trapezoidal integration and averaging
% are convex combinations of their inputs.

MaxInputQuantization = 0;

for p = 1:7

    A = Archives{p}.Results.R2;

    B = double(SingleArchives{p}.Results.R2);

    MaxInputQuantization = max( ...
        MaxInputQuantization,max(abs(A(:)-B(:))));

end

assert(QuantizationAUC <= MaxInputQuantization+Tol);

assert(QuantizationCurve <= MaxInputQuantization+Tol);

assert(QuantizationContrast <= ...
    2*MaxInputQuantization+Tol);

NumChecks(t) = NumChecks(t)+3;

fprintf('Single versus explicitly converted double: exact\n');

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



%% 22. Test 17: Invalid inputs and archive pairing


%% 22.1. Invalid top-level arguments

t = 17;
Executed(t) = true;

InvalidCount = 0;

InvalidCases = { ...
    @() Paper3_StatisticsLayer5([]); ...
    @() Paper3_StatisticsLayer5(Archives{1}); ...
    @() Paper3_StatisticsLayer5(Archives(1:6)); ...
    @() Paper3_StatisticsLayer5([Archives,Archives(1)]); ...
    @() Paper3_StatisticsLayer5(Archives,0); ...
    @() Paper3_StatisticsLayer5(Archives,1); ...
    @() Paper3_StatisticsLayer5(Archives,-0.05); ...
    @() Paper3_StatisticsLayer5(Archives,NaN); ...
    @() Paper3_StatisticsLayer5(Archives,Inf); ...
    @() Paper3_StatisticsLayer5(Archives,[0.05,0.1]); ...
    @() Paper3_StatisticsLayer5(Archives,0.05,-0.01); ...
    @() Paper3_StatisticsLayer5(Archives,0.05,NaN); ...
    @() Paper3_StatisticsLayer5(Archives,0.05,Inf); ...
    @() Paper3_StatisticsLayer5(Archives,0.05,[0,0.01])};

for i = 1:numel(InvalidCases)

    ExpectFailure(InvalidCases{i});

    InvalidCount = InvalidCount+1;

end


%% 22.2. Invalid configuration metadata

Bad = Archives;

Bad{2} = Bad{1};

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2} = [];

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2} = rmfield(Bad{2},'Results');

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

RequiredMetadata = { ...
    'PropertyIndex', ...
    'GraphShiftOperator', ...
    'Alpha', ...
    'EigenvalueOrder'};

for f = 1:numel(RequiredMetadata)

    Bad = Archives;

    Bad{2}.Results = rmfield( ...
        Bad{2}.Results,RequiredMetadata{f});

    ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

    InvalidCount = InvalidCount+1;

end

MetadataCases = { ...
    2,'PropertyIndex',1; ...
    2,'GraphShiftOperator','unknown'; ...
    2,'GraphShiftOperator',42; ...
    2,'GraphShiftOperator',"laplacian"; ...
    2,'Alpha',0.5; ...
    2,'Alpha',NaN; ...
    2,'Alpha',Inf; ...
    2,'Alpha',[0,0.5]; ...
    2,'EigenvalueOrder','descend'; ...
    3,'EigenvalueOrder','ascend'; ...
    5,'Alpha',0.25; ...
    6,'Alpha',0; ...
    7,'Alpha',0.5; ...
    2,'BasisType','PopulationFromOuterTraining'; ...
    2,'AffinityKernel','cosine'};

for i = 1:size(MetadataCases,1)

    Bad = Archives;

    p = MetadataCases{i,1};

    Field = MetadataCases{i,2};

    Bad{p}.Results.(Field) = MetadataCases{i,3};

    ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

    InvalidCount = InvalidCount+1;

end


%% 22.3. Invalid atlas and spectral support

Bad = Archives;

Bad{2}.Cfg.Atlas.Scale = 2;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Cfg.Atlas.IsCortexOnly = false;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Cfg.Atlas.RegionIndices([1,2]) = ...
    Bad{2}.Cfg.Atlas.RegionIndices([2,1]);

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.KValues(1) = 4;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.KValues(end) = 215;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.Completed(end) = false;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;


%% 22.4. Invalid prediction arrays

Bad = Archives;

Bad{2}.Results.R2(1) = NaN;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.R2(1) = Inf;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.R2(1) = 1i;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.R2 = int16(Bad{2}.Results.R2);

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results.R2 = Bad{2}.Results.R2(1:end-1,:,:,:,:);

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Results = rmfield(Bad{2}.Results,'LambdaOpt');

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;


%% 22.5. Invalid archive pairing

Bad = Archives;

Bad{2}.Results.SubjectIndices([1,2]) = ...
    Bad{2}.Results.SubjectIndices([2,1]);

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2} = PermuteFactors(Bad{2},[2,1,3,4]);

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.PredOpts.Covariate_REST1(1) = ...
    Bad{2}.PredOpts.Covariate_REST1(1)+0.01;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.PredOpts.Covariate_REST2(1) = ...
    Bad{2}.PredOpts.Covariate_REST2(1)+0.01;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.PredOpts.IncludeIntercept = true;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Cfg.Data.TR = 0.8;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.Cfg.Data.ScrubbingThreshold = 0.4;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.PredOpts.Splits.tt{1} = ...
    Bad{2}.PredOpts.Splits.tt{2};

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

% Change the ordering of otherwise identical outer
% and inner partitions in one archive.

Bad = Archives;

PartitionOrder = [2,1,3:M];

Fields = {'tt','leftout','train','test'};

for f = 1:numel(Fields)

    Field = Fields{f};

    Current = Bad{2}.PredOpts.Splits.(Field);

    Bad{2}.PredOpts.Splits.(Field) = ...
        Current(PartitionOrder);

end

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;

Bad = Archives;

Bad{2}.PredOpts.Lambda(1) = ...
    2*Bad{2}.PredOpts.Lambda(1);

Bad{2}.Cfg.Prediction.Lambda = ...
    Bad{2}.PredOpts.Lambda;

ExpectFailure(@() Paper3_StatisticsLayer5(Bad));

InvalidCount = InvalidCount+1;


%% 22.6. Verify valid pairing remains accepted

PairingChecks = 0;

for p = 2:7

    Info = Paper3_ValidateStatisticalInputs( ...
        Archives{1},Archives{p});

    assert(Info.PairingVerified);

    assert(isequal(Info.NumTrain(:),NumTrain));

    assert(isequal(Info.NumTest(:),NumTest));

    E = CompareNumeric( ...
        Info.Correction,Correction,Tol);

    MaxError(t) = max(MaxError(t),E);

    PairingChecks = PairingChecks+2*M+2;

end

NumChecks(t) = InvalidCount+PairingChecks;

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    InvalidCount,InvalidCount);

Passed(t) = true;

ReportPass(t,TestNames,NumChecks,MaxError);



%% 23. Test 18: Optional empirical archive verification

t = 18;

NumEmpiricalArchives = 0;

if isempty(ValidationOpts.EmpiricalDataDir)

    fprintf('\nTest 18 skipped: no empirical directory supplied.\n');

else

    Executed(t) = true;

    EmpiricalArchives = cell(1,7);

    for p = 1:7

        FileName = sprintf( ...
            'Paper3_GSO_%s.mat',ExpectedIdentifiers{p});

        FilePath = fullfile( ...
            ValidationOpts.EmpiricalDataDir,FileName);

        assert(isfile(FilePath), ...
            'Missing empirical archive: %s',FilePath);

        EmpiricalArchives{p} = load( ...
            FilePath,'Results','PredOpts','Cfg');

        NumEmpiricalArchives = NumEmpiricalArchives+1;

    end

    EmpiricalStats = Paper3_StatisticsLayer5( ...
        EmpiricalArchives,Alpha,MinAbsDeltaAUC);

    [C,E,EmpiricalInfo] = CheckEmpirical( ...
        EmpiricalStats,EmpiricalArchives, ...
        Alpha,Tol,TolInference);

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

    fprintf('NormL versus Diff0 maximum AUC difference: %.12g\n', ...
        EmpiricalInfo.Diff0AUCError);

    fprintf('NormL versus Diff0 maximum curve difference: %.12g\n', ...
        EmpiricalInfo.Diff0CurveError);

    Passed(t) = true;

    ReportPass(t,TestNames,NumChecks,MaxError);

end



%% 24. Global validation summary

ValidationSummary = table( ...
    (1:18)',string(TestNames), ...
    Executed,Passed,NumChecks,MaxError, ...
    'VariableNames',{ ...
        'Test','Description','Executed','Passed', ...
        'NumChecks','MaxError'});

fprintf('\n=============================================\n');

fprintf('Layer 5 statistical validation summary\n');

fprintf('=============================================\n\n');

disp(ValidationSummary);

fprintf('Mandatory tests passed: %d/17\n', ...
    nnz(Passed(1:17)));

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

assert(all(Passed(1:17)));

assert(all(Passed(Executed)));

fprintf('\nAll executed Layer 5 validation tests passed.\n');



%% Local functions



function Archive = BuildArchive( ...
    Y,PredOpts,Cfg,K,FactorNames,SubjectIndices)
% BUILDARCHIVE Construct a synthetic prediction
% archive with the production result dimensions.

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
% quantities with the production results.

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

    % Normalize confidence interval orientation.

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



function Index = FindCrossSession( ...
    Findings,Comparison,Direction)
% FINDCROSSSESSION Identify one matched comparison.

Index = find( ...
    strcmp({Findings.Comparison},Comparison) ...
    &strcmp({Findings.Direction},Direction));

assert(isscalar(Index), ...
    'Cross-session comparison is not unique.');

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



function Out = ConvertPrecision(Archives,Precision)
% CONVERTPRECISION Convert prediction result arrays
% without modifying archive pairing metadata.

Out = Archives;

Fields = {'R2','R2_Cova','LambdaOpt'};

for p = 1:numel(Archives)

    for f = 1:numel(Fields)

        Field = Fields{f};

        Out{p}.Results.(Field) = cast( ...
            Archives{p}.Results.(Field),Precision);

    end

end

end



function [C,E,Info] = CheckRankingPermutation( ...
    Original,Permuted,FactorOrder,Tol)
% CHECKRANKINGPERMUTATION Verify ranking calculations
% and sensitivity to numerically indistinguishable
% AUC values after behavioral factor permutation.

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

            % Every changed pairwise ordering must
            % involve numerically unresolved effects.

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

        ExpectedOriginal = corr( ...
            tiedrank(OriginalAUC(:,1)), ...
            tiedrank(OriginalAUC(:,2)), ...
            'Type','Pearson');

        ExpectedPermuted = corr( ...
            tiedrank(PermutedAUC(:,1)), ...
            tiedrank(PermutedAUC(:,2)), ...
            'Type','Pearson');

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
                && isfinite(ObservedPermuted)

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



function [C,E] = CheckSummary(Stats,Archives,Tol)
% CHECKSUMMARY Independently reconstruct historical
% behavioral summaries from prediction archives.

C = 0;

E = 0;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

PS = find(strcmp(Stats.FactorNames,'ProcessingSpeed'));

assert(isscalar(Cog) && isscalar(PS));

K = Stats.KValues(:);

NK = numel(K);

NumConfigurations = numel(Archives);

TCog = Stats.Summary.BehaviorCognition;

TPS = Stats.Summary.BehaviorProcessingSpeed;

TCross = Stats.Summary.CrossSession;

assert(height(TCog) == NumConfigurations*4);

assert(height(TPS) == NumConfigurations*4);

assert(height(TCross) == NumConfigurations*2);

assert(isequal(TCog.Properties.VariableNames,{ ...
    'Property','Session','Direction', ...
    'AUC','MaxR2','KAtMax'}));

assert(isequal(TPS.Properties.VariableNames,{ ...
    'Property','Session','Direction', ...
    'MaxR2','KAtMax','NumPositive','FracPositive'}));

assert(isequal(TCross.Properties.VariableNames,{ ...
    'Property','Direction','Spearman','MAD','Bias'}));

C = C+6;

i = 0;

j = 0;

for p = 1:NumConfigurations

    Y = double(Archives{p}.Results.R2);

    for d = 1:2

        for s = 1:2

            i = i+1;

            % Cognition.

            CogValues = Y(:,:,Cog,s,d);

            CogCurve = mean(CogValues,2);

            HistoricalAUC = mean( ...
                trapz(K,CogValues,1) ...
                /(K(end)-K(1)));

            [CogMaximum,CogIndex] = max(CogCurve);

            assert(strcmp( ...
                TCog.Property(i),Stats.ConfigurationNames{p}));

            assert(strcmp( ...
                TCog.Session(i),Stats.SessionNames{s}));

            assert(strcmp( ...
                TCog.Direction(i),Stats.DirectionNames{d}));

            E1 = CompareNumeric( ...
                TCog.AUC(i),HistoricalAUC,Tol);

            E2 = CompareNumeric( ...
                TCog.MaxR2(i),CogMaximum,Tol);

            assert(TCog.KAtMax(i) == K(CogIndex));

            % Processing Speed.

            PSCurve = mean(Y(:,:,PS,s,d),2);

            [PSMaximum,PSIndex] = max(PSCurve);

            NumPositive = nnz(PSCurve>0);

            assert(strcmp( ...
                TPS.Property(i),Stats.ConfigurationNames{p}));

            assert(strcmp( ...
                TPS.Session(i),Stats.SessionNames{s}));

            assert(strcmp( ...
                TPS.Direction(i),Stats.DirectionNames{d}));

            E3 = CompareNumeric( ...
                TPS.MaxR2(i),PSMaximum,Tol);

            assert(TPS.KAtMax(i) == K(PSIndex));

            assert(TPS.NumPositive(i) == NumPositive);

            E4 = CompareNumeric( ...
                TPS.FracPositive(i),NumPositive/NK,Tol);

            E = max([E,E1,E2,E3,E4]);

            C = C+13;

        end

        % Cross-session Cognition summary.

        j = j+1;

        A = mean(Y(:,:,Cog,1,d),2);

        B = mean(Y(:,:,Cog,2,d),2);

        ExpectedSpearman = corr( ...
            A,B,'Type','Spearman');

        ExpectedMAD = mean(abs(B-A));

        ExpectedBias = mean(B-A);

        assert(strcmp( ...
            TCross.Property(j),Stats.ConfigurationNames{p}));

        assert(strcmp( ...
            TCross.Direction(j),Stats.DirectionNames{d}));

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
    Stats,Archives,Alpha,Tol,TolInference)
% CHECKEMPIRICAL Independently verify the statistical
% calculations using migrated empirical archives.
%
% Historical expressions are reconstructed rather
% than executing the original historical scripts.

C = 0;

E = 0;

K = Stats.KValues(:);

X = K/Stats.NumRegions;

NK = numel(K);

M = Stats.Tests.NumSplits;

Cog = find(strcmp(Stats.FactorNames,'Cognition'));

ExpectedAUC = zeros(M,4,2,2,7);

ExpectedCurves = zeros(NK,4,2,2,7);

for p = 1:7

    Y = double(Archives{p}.Results.R2);

    ExpectedAUC(:,:,:,:,p) = reshape( ...
        trapz(X,Y,1)/(X(end)-X(1)),M,4,2,2);

    ExpectedCurves(:,:,:,:,p) = reshape( ...
        mean(Y,2),NK,4,2,2);

end

E1 = CompareNumeric(Stats.AUC,ExpectedAUC,Tol);

E2 = CompareNumeric( ...
    Stats.MeanCurves,ExpectedCurves,Tol);

E = max([E,E1,E2]);

C = C+numel(ExpectedAUC)+numel(ExpectedCurves);

ExpectedMeanAUC = reshape( ...
    mean(ExpectedAUC,1),4,2,2,7);

E1 = CompareNumeric( ...
    Stats.MeanAUC,ExpectedMeanAUC,Tol);

E = max(E,E1);

C = C+numel(ExpectedMeanAUC);

% Independently recover realized partition sizes.

Splits = Archives{1}.PredOpts.Splits;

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

ExpectedP = zeros(24,1);

NominalP = zeros(24,1);

h = 0;

for d = 1:2

    for s = 1:2

        for c = 1:6

            h = h+1;

            D = ExpectedAUC(:,Cog,s,d,c+1) ...
                -ExpectedAUC(:,Cog,s,d,1);

            E1 = CompareNumeric( ...
                Stats.ContrastDifferences(:,Cog,s,d,c), ...
                D,Tol);

            Realized = IndependentInference( ...
                D,Correction,Alpha);

            Nominal = IndependentInference( ...
                D,NominalCorrection,Alpha);

            E2 = CompareInference( ...
                Stats.Tests.Results(h).Statistics, ...
                Realized,TolInference);

            ExpectedP(h) = Realized.P;

            NominalP(h) = Nominal.P;

            E = max([E,E1,E2]);

            C = C+M+10;

        end

    end

end

ExpectedHolm = IndependentHolm(ExpectedP);

NominalHolm = IndependentHolm(NominalP);

E1 = CompareNumeric( ...
    Stats.Tests.P,ExpectedP,TolInference);

E2 = CompareNumeric( ...
    Stats.Tests.PHolm,ExpectedHolm,TolInference);

assert(isequal( ...
    Stats.Tests.Significant,ExpectedHolm<Alpha));

E = max([E,E1,E2]);

C = C+72;

[C1,E1] = CheckSummary(Stats,Archives,Tol);

C = C+C1;

E = max(E,E1);

% Quantify empirical differences between NormL and
% Diff0 without imposing exact equivalence.

DifferenceAUC = ExpectedAUC(:,:,:,:,5) ...
    -ExpectedAUC(:,:,:,:,1);

DifferenceCurves = ExpectedCurves(:,:,:,:,5) ...
    -ExpectedCurves(:,:,:,:,1);

Info = struct();

Info.Diff0AUCError = max(abs(DifferenceAUC(:)));

Info.Diff0CurveError = max(abs(DifferenceCurves(:)));

Info.NumChangedDecisions = nnz( ...
    (NominalHolm<Alpha)~=(ExpectedHolm<Alpha));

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