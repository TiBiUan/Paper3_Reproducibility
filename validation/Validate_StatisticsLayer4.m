%% Validate_StatisticsLayer4
%
% Validate Paper3_StatisticsLayer4 using a complete
% synthetic affinity factorial design.
%
% VALIDATION COVERAGE
%
%   1. Output structure and analysis metadata
%   2. Canonical configuration identification
%   3. Atlas and spectral support conventions
%   4. Independent normalized AUC calculations
%   5. Historical integration conventions
%   6. Mean prediction curves
%   7. Cross-session curve agreement
%   8. Configuration-ranking agreement
%   9. Factorial array reconstruction
%  10. Kernel and method marginal means
%  11. Density slopes and regression weights
%  12. Paired factorial contrast construction
%  13. Independent inference and Holm correction
%  14. Realized resampling correction
%  15. Cross-session reporting criteria
%  16. Descriptive factorial effects
%  17. Historical behavioral summary tables
%  18. Archive and factor ordering invariance
%  19. Prediction precision
%  20. Invalid inputs and archive pairing
%  21. Optional empirical archive verification
%
% OPTIONAL INPUT
%
%   ValidationOpts.EmpiricalDataDir
%       Directory containing the migrated Layer 2
%       reference and 24 Layer 4 prediction archives.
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
%   - All 24 affinity configurations are represented.
%
%   - Synthetic prediction arrays contain main
%     effects and factorial interactions.
%
%   - Independent factorial reference calculations
%     use explicit configuration enumeration.
%
%   - Independent density slopes are estimated using
%     intercept-inclusive least-squares regression.
%
%   - Independent Holm correction uses explicit
%     cumulative maxima of ordered adjusted values.
%
%   - Empirical validation does not modify or save
%     prediction archives.
%
% DEPENDENCIES
%
%   Paper3_StatisticsLayer4
%   Paper3_ValidateStatisticalInputs
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   Paper3_ComputeCurveConsistency
%   GSPTB_ComputeNormalizedAUC
%
% SEE ALSO
%
%   Validate_StatisticsLayer3,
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


Passed = false(21,1);

Executed = false(21,1);

NumChecks = zeros(21,1);

MaxError = zeros(21,1);


TestNames = { ...
    'Output structure and metadata'; ...
    'Canonical configuration identification'; ...
    'Atlas and spectral support'; ...
    'Independent normalized AUC'; ...
    'Historical integration conventions'; ...
    'Mean prediction curves'; ...
    'Cross-session curve agreement'; ...
    'Configuration-ranking agreement'; ...
    'Factorial array reconstruction'; ...
    'Kernel and method marginal means'; ...
    'Density slopes and regression weights'; ...
    'Paired factorial contrasts'; ...
    'Independent inference and Holm correction'; ...
    'Realized resampling correction'; ...
    'Cross-session reporting'; ...
    'Descriptive factorial effects'; ...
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


NumFactors = 4;

NumSessions = 2;

NumDirections = 2;

NumConfigurations = 25;


FactorNames = { ...
    'MentalHealth', ...
    'Cognition', ...
    'ProcessingSpeed', ...
    'SubstanceUse'};


SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};


Cog = 2;

PS = 3;


KernelNames = {'cosine','gaussian','spearman'};

KernelFields = {'COS','GAU','SPE'};

KernelDisplayNames = {'Cosine','Gaussian','Spearman'};


MethodNames = {'knn','mst'};

MethodFields = {'KNN','MST'};


DensityLevels = [0.1,0.2,0.3,0.4];

DensityPercentages = [10,20,30,40];


SubjectIndices = (1:S)';

RegionIndices = [1:108,136:243];


Lambda = logspace(-4,4,25);


fprintf('\n');

fprintf('Layer 4 statistical validation\n');

fprintf('Participants: %d\n',S);

fprintf('Outer partitions: %d\n',M);

fprintf('Inner folds: %d\n',J);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Reference configurations: 1\n');

fprintf('Affinity configurations: 24\n');

fprintf('Primary hypotheses: 20\n\n');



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

    % Alternate between two realized partition sizes.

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

YRaw = 0.04 ...
    +0.025*randn(Stream,NK,M,4,2,2);


YRaw = YRaw+reshape( ...
    0.05*sin(pi*X),NK,1,1,1,1);


YRaw(:,:,PS,:,:) = ...
    reshape(0.04*cos(pi*X)-0.01,NK,1,1,1,1) ...
    +0.01*randn(Stream,NK,M,1,2,2);


% Introduce distinct session and direction effects.

YRaw(:,:,:,2,1) = YRaw(:,:,:,2,1)+0.006;

YRaw(:,:,:,1,2) = YRaw(:,:,:,1,2)-0.004;



%% 4.2. Prescribe Cognition factorial main effects

% Dimensions:
%
%   Kernel x Session x Direction
%
% Low-pass:
%   Cosine:   positive replicated effect
%   Gaussian: negative replicated effect
%   Spearman: positive small effect
%
% High-pass:
%   Cosine:   positive replicated effect
%   Gaussian: positive effect in REST1 only
%   Spearman: opposite effects across sessions.

KernelEffects = zeros(3,2,2);


KernelEffects(:,:,1) = [ ...
     0.035, 0.030; ...
    -0.045,-0.040; ...
     0.004, 0.005];


KernelEffects(:,:,2) = [ ...
     0.030, 0.035; ...
     0.030, 0.000; ...
     0.025,-0.025];


% KNN minus MST effects.

MethodEffects = [ ...
    0.000,0.020; ...
    0.000,0.025];


% Density slope per ten percentage points.

DensityEffects = [ ...
    0.000,0.015; ...
    0.000,0.020];


MethodCoordinates = [0.5,-0.5];

DensityCoordinates = [-1.5,-0.5,0.5,1.5];

KernelCoordinates = [-1,0,1];



%% 4.3. Initialize reference archive

ReferenceArchive = BuildArchive( ...
    YRaw,PredOpts,Cfg,K,FactorNames,SubjectIndices);


ReferenceArchive.Results.PropertyIndex = 3;

ReferenceArchive.Results.PropertyName = ...
    'NormalizedFiberDensity';



%% 4.4. Construct all affinity archives

AffinityArchives = cell(1,24);


ExpectedFields = cell(1,25);

ExpectedNames = cell(1,25);

ExpectedIdentifiers = cell(1,25);


ExpectedFields{1} = 'Raw';

ExpectedNames{1} = 'Raw';

ExpectedIdentifiers{1} = ...
    'NormalizedFiberDensity';


ExpectedIndex = zeros(3,2,4);


ExpectedKernelIndex = zeros(25,1);

ExpectedMethodIndex = zeros(25,1);

ExpectedDensityIndex = zeros(25,1);


p = 0;


for k = 1:3

    for m = 1:2

        for q = 1:4

            p = p+1;


            Y = YRaw;


            % Independent non-Cognition effects.
            %
            % These vary across every factorial
            % dimension and prediction curve.

            for b = [1,3,4]

                for s = 1:2

                    for d = 1:2

                        Offset = ...
                            0.002*b*k ...
                            -0.003*m ...
                            +0.001*q*s ...
                            -0.002*d;


                        Shape = ...
                            0.003*k*m ...
                            *sin(q*pi*X);


                        Noise = 0.002*randn( ...
                            Stream,NK,M);


                        Y(:,:,b,s,d) = ...
                            YRaw(:,:,b,s,d) ...
                            +Offset+Shape+Noise;
                    end
                end
            end


            % Cognition main effects and interactions.
            %
            % The interactions have zero marginal
            % means across their respective factors.

            for s = 1:2

                for d = 1:2

                    MainEffect = ...
                        KernelEffects(k,s,d) ...
                        +MethodCoordinates(m) ...
                        *MethodEffects(s,d) ...
                        +DensityCoordinates(q) ...
                        *DensityEffects(s,d);


                    Interaction = ...
                        0.006*KernelCoordinates(k) ...
                        *MethodCoordinates(m) ...
                        +0.004*KernelCoordinates(k) ...
                        *DensityCoordinates(q) ...
                        +0.003*MethodCoordinates(m) ...
                        *DensityCoordinates(q);


                    Shape = sin(2*pi*X);


                    % Remove the normalized integral
                    % of the spectral shape.

                    Shape = Shape ...
                        -IndependentAUC(X,Shape);


                    Shape = 0.004*k*m*q*Shape;


                    % Center split-specific variation
                    % to preserve the prescribed
                    % mean factorial effects.

                    Noise = randn(Stream,1,M);


                    Noise = Noise-mean(Noise);

                    Noise = 0.001*Noise/std(Noise);


                    Y(:,:,Cog,s,d) = ...
                        YRaw(:,:,Cog,s,d) ...
                        +MainEffect+Interaction ...
                        +Shape+Noise;
                end
            end


            Current = BuildArchive( ...
                Y,PredOpts,Cfg,K, ...
                FactorNames,SubjectIndices);


            Current.Results.PropertyIndex = 3;

            Current.Results.AffinityKernel = ...
                KernelNames{k};


            Current.Results.Sparsification = ...
                MethodNames{m};


            Current.Results.TargetDensity = ...
                DensityLevels(q);


            if strcmp(KernelNames{k},'gaussian')

                Current.Results.AffinityParameter = 1;

            else

                Current.Results.AffinityParameter = [];
            end


            AffinityArchives{p} = Current;


            ExpectedIndex(k,m,q) = p+1;


            ExpectedKernelIndex(p+1) = k;

            ExpectedMethodIndex(p+1) = m;

            ExpectedDensityIndex(p+1) = q;


            ExpectedFields{p+1} = sprintf( ...
                '%s_%s_%d', ...
                KernelFields{k},MethodFields{m}, ...
                DensityPercentages(q));


            ExpectedNames{p+1} = sprintf( ...
                '%s%s%d', ...
                KernelDisplayNames{k},MethodFields{m}, ...
                DensityPercentages(q));


            ExpectedIdentifiers{p+1} = sprintf( ...
                '%s_%s_%02d', ...
                KernelNames{k},MethodNames{m}, ...
                DensityPercentages(q));
        end
    end
end


assert(p == 24);


AllArchives = [{ReferenceArchive},AffinityArchives];



%% 5. Execute the production function

AnalysisTimer = tic;


Stats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives, ...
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
    'KernelNames', ...
    'KernelDisplayNames', ...
    'Kernels', ...
    'MethodNames', ...
    'Methods', ...
    'DensityLevels', ...
    'Densities', ...
    'FactorialConfigurationIndex', ...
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
    'RawAUC', ...
    'FactorialAUC', ...
    'KernelMeanAUC', ...
    'MethodMeanAUC', ...
    'DensityMeanAUC', ...
    'DensityCoordinates', ...
    'DensityTrendWeights', ...
    'DensitySlope', ...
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
    'Layer',4, ...
    'LayerName','Affinity graph construction', ...
    'PredictionMetric','R2', ...
    'PrimaryFactor','Cognition', ...
    'NumConfigurations',25, ...
    'NumAffinityConfigurations',24, ...
    'NumScientificContrasts',5, ...
    'NumHypotheses',20, ...
    'NumCrossSessionComparisons',10, ...
    'IntegrationConvention', ...
        'Actual spectral fractions', ...
    'AggregationConvention', ...
        'AUC-first historical factorial aggregation', ...
    'PredictionIntegrationPrecision','double', ...
    'AtlasScale',3, ...
    'IsCortexOnly',true, ...
    'ReferencePropertyIndex',3, ...
    'ReferencePropertyName','NormalizedFiberDensity', ...
    'PairingVerified',true, ...
    'DensityTrendUnits', ...
        'Normalized AUC per 10 percentage points', ...
    'DensityTrendStep',0.1, ...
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
    'AUC',[M,4,2,2,25]; ...
    'MeanAUC',[4,2,2,25]; ...
    'MeanCurves',[NK,4,2,2,25]; ...
    'RawAUC',[M,4,2,2]; ...
    'FactorialAUC',[M,4,2,2,3,2,4]; ...
    'KernelMeanAUC',[M,4,2,2,3]; ...
    'MethodMeanAUC',[M,4,2,2,2]; ...
    'DensityMeanAUC',[M,4,2,2,4]; ...
    'DensitySlope',[M,4,2,2]; ...
    'ContrastDifferences',[M,4,2,2,5]; ...
    'ContrastEffectREST1',[4,2,5]; ...
    'ContrastEffectREST2',[4,2,5]; ...
    'ContrastSameSign',[4,2,5]; ...
    'CurveSpearman',[4,2,25]; ...
    'CurvePearson',[4,2,25]; ...
    'CurveMAD',[4,2,25]; ...
    'CurveBias',[4,2,25]; ...
    'RankingRho',[4,2]};


for f = 1:size(DimensionChecks,1)

    Field = DimensionChecks{f,1};

    ExpectedSize = DimensionChecks{f,2};


    assert(isequal(size(Stats.(Field)),ExpectedSize));
end


assert(isequal(Stats.FactorNames,FactorNames));

assert(isequal(Stats.SessionNames,SessionNames));

assert(isequal(Stats.DirectionNames,DirectionNames));

assert(isequal(Stats.SubjectIndices,SubjectIndices));

assert(Stats.Tests.NumContrasts == 20);

assert(numel(Stats.CrossSessionFindings) == 10);

assert(height(Stats.ContrastMetadata) == 20);

assert(numel(Stats.ArchiveInfo) == 25);

assert(Stats.Alpha == Alpha);

assert(Stats.MinAbsDeltaAUC == MinAbsDeltaAUC);


NumChecks(t) = numel(RequiredFields) ...
    +numel(Fields)+size(DimensionChecks,1)+11;


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 7. Test 2: Canonical configuration identification

t = 2;

Executed(t) = true;


assert(isequal(Stats.ConfigurationFields,ExpectedFields));

assert(isequal(Stats.ConfigurationNames,ExpectedNames));

assert(isequal(Stats.ArchiveIdentifiers,ExpectedIdentifiers));

assert(isequal(Stats.FactorialConfigurationIndex,ExpectedIndex));


assert(isequal(Stats.KernelNames,KernelNames));

assert(isequal(Stats.Kernels,KernelFields));

assert(isequal(Stats.MethodNames,MethodNames));

assert(isequal(Stats.Methods,MethodFields));

assert(isequal(Stats.DensityLevels,DensityLevels));

assert(isequal(Stats.Densities,DensityPercentages));

assert(Stats.ReferenceIndex == 1);


T = Stats.ConfigurationMetadata;


assert(height(T) == 25);

assert(isequal(T.ConfigurationIndex,(1:25)'));

assert(isequal(T.ConfigurationField,string(ExpectedFields(:))));

assert(isequal(T.ConfigurationName,string(ExpectedNames(:))));

assert(isequal(T.ArchiveIdentifier,string(ExpectedIdentifiers(:))));

assert(isequal(T.IsReference,[true;false(24,1)]));


assert(isequal(T.KernelIndex,ExpectedKernelIndex));

assert(isequal(T.MethodIndex,ExpectedMethodIndex));

assert(isequal(T.DensityIndex,ExpectedDensityIndex));


assert(isnan(T.TargetDensity(1)));

assert(strcmp(T.Kernel(1),"Raw"));

assert(strcmp(T.Method(1),"None"));


NumChecks(t) = 23;


for p = 2:25

    k = ExpectedKernelIndex(p);

    m = ExpectedMethodIndex(p);

    q = ExpectedDensityIndex(p);


    assert(strcmp(T.Kernel(p),KernelNames{k}));

    assert(strcmp(T.Method(p),MethodNames{m}));

    assert(T.TargetDensity(p) == DensityLevels(q));


    if k == 2

        assert(isequal(T.AffinityParameter{p},1));

    else

        assert(isempty(T.AffinityParameter{p}));
    end


    A = Stats.ArchiveInfo{p};


    assert(strcmp(A.ConfigurationField,ExpectedFields{p}));

    assert(strcmp(A.ConfigurationName,ExpectedNames{p}));

    assert(strcmp(A.ArchiveIdentifier,ExpectedIdentifiers{p}));

    assert(A.PropertyIndex == 3);

    assert(~A.IsReference);

    assert(strcmp(A.AffinityKernel,KernelNames{k}));

    assert(strcmp(A.Sparsification,MethodNames{m}));

    assert(A.TargetDensity == DensityLevels(q));

    assert(isequal(A.AffinityParameter,T.AffinityParameter{p}));


    NumChecks(t) = NumChecks(t)+13;
end


assert(Stats.ArchiveInfo{1}.IsReference);

assert(strcmp(Stats.ArchiveInfo{1}.ConfigurationField,'Raw'));


NumChecks(t) = NumChecks(t)+2;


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


for p = 1:25

    A = Stats.ArchiveInfo{p};


    assert(A.Scale == 3);

    assert(A.IsCortexOnly);

    assert(A.NumRegions == R);

    assert(A.NumConfigurations == 1);

    assert(A.NumCutoffs == NK);


    assert(isequal(double(A.RegionIndices(:)), ...
        double(RegionIndices(:))));


    assert(isequal(double(A.KValues(:)),K));


    E = CompareNumeric( ...
        double(A.ActualSpectralFractions(:)),X,Tol);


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


ExpectedAUC = zeros(M,4,2,2,25);


for p = 1:25

    Y = double(AllArchives{p}.Results.R2);


    for b = 1:4

        for s = 1:2

            for d = 1:2

                ExpectedAUC(:,b,s,d,p) = ...
                    IndependentAUC(X,Y(:,:,b,s,d))';
            end
        end
    end
end


MaxError(t) = CompareNumeric( ...
    Stats.AUC,ExpectedAUC,Tol);


ExpectedMeanAUC = reshape( ...
    sum(ExpectedAUC,1)/M,4,2,2,25);


MaxError(t) = max(MaxError(t), ...
    CompareNumeric(Stats.MeanAUC,ExpectedMeanAUC,Tol));


MaxError(t) = max(MaxError(t), ...
    CompareNumeric(Stats.RawAUC,ExpectedAUC(:,:,:,:,1),Tol));


NumChecks(t) = numel(ExpectedAUC) ...
    +numel(ExpectedMeanAUC) ...
    +numel(Stats.RawAUC);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 10. Test 5: Historical integration conventions

t = 5;

Executed(t) = true;


HistoricalAUC = zeros(size(ExpectedAUC));

HistoricalKAUC = zeros(size(ExpectedAUC));


for p = 1:25

    Y = double(AllArchives{p}.Results.R2);


    HistoricalAUC(:,:,:,:,p) = reshape( ...
        trapz(X,Y,1)/(X(end)-X(1)), ...
        M,4,2,2);


    HistoricalKAUC(:,:,:,:,p) = reshape( ...
        trapz(K,Y,1)/(K(end)-K(1)), ...
        M,4,2,2);
end


E1 = CompareNumeric(Stats.AUC,HistoricalAUC,Tol);

E2 = CompareNumeric(Stats.AUC,HistoricalKAUC,Tol);


% Verify that the terminal nonuniform step is not
% silently replaced by a uniform spectral grid.

TerminalOnly = zeros(NK,1);

TerminalOnly(end) = 1;


ActualTerminalAUC = IndependentAUC(X,TerminalOnly);


ExpectedTerminalAUC = ...
    (X(end)-X(end-1))/(2*(X(end)-X(1)));


UniformTerminalAUC = IndependentAUC( ...
    linspace(X(1),X(end),NK)',TerminalOnly);


E3 = CompareNumeric( ...
    ActualTerminalAUC,ExpectedTerminalAUC,Tol);


assert(abs(ActualTerminalAUC-UniformTerminalAUC) > 1e-4);


MaxError(t) = max([E1,E2,E3]);


NumChecks(t) = 2*numel(HistoricalAUC)+2;


fprintf('Historical K/216 integration error: %.12g\n',E1);

fprintf('Historical K integration error: %.12g\n',E2);

fprintf('Terminal-only actual AUC: %.12g\n',ActualTerminalAUC);

fprintf('Terminal-only uniform AUC: %.12g\n',UniformTerminalAUC);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 11. Test 6: Mean prediction curves

t = 6;

Executed(t) = true;


ExpectedCurves = zeros(NK,4,2,2,25);


for p = 1:25

    Y = double(AllArchives{p}.Results.R2);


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


ExpectedSpearman = nan(4,2,25);

ExpectedPearson = nan(4,2,25);

ExpectedMAD = nan(4,2,25);

ExpectedBias = nan(4,2,25);


for b = 1:4

    for d = 1:2

        for p = 1:25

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
    CompareNumeric(Stats.CurveSpearman,ExpectedSpearman,Tol), ...
    CompareNumeric(Stats.CurvePearson,ExpectedPearson,Tol), ...
    CompareNumeric(Stats.CurveMAD,ExpectedMAD,Tol), ...
    CompareNumeric(Stats.CurveBias,ExpectedBias,Tol)]);


NumChecks(t) = 4*numel(ExpectedSpearman);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 13. Test 8: Configuration-ranking agreement

t = 8;

Executed(t) = true;


ExpectedRanking = nan(4,2);


for b = 1:4

    for d = 1:2

        A = reshape(Stats.MeanAUC(b,1,d,:),[],1);

        B = reshape(Stats.MeanAUC(b,2,d,:),[],1);


        ExpectedRanking(b,d) = corr( ...
            A,B,'Type','Spearman');
    end
end


MaxError(t) = CompareNumeric( ...
    Stats.RankingRho,ExpectedRanking,Tol);


NumChecks(t) = numel(ExpectedRanking);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 14. Test 9: Factorial array reconstruction

t = 9;

Executed(t) = true;


ExpectedF = zeros(M,4,2,2,3,2,4);


for k = 1:3

    for m = 1:2

        for q = 1:4

            p = 1+(k-1)*8+(m-1)*4+q;


            ExpectedF(:,:,:,:,k,m,q) = ...
                Stats.AUC(:,:,:,:,p);
        end
    end
end


assert(isequal(Stats.FactorialAUC,ExpectedF));


assert(isequal(Stats.RawAUC,Stats.AUC(:,:,:,:,1)));


NumChecks(t) = numel(ExpectedF)+numel(Stats.RawAUC);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 15. Test 10: Kernel and method marginal means

t = 10;

Executed(t) = true;


ExpectedKernelMeans = zeros(M,4,2,2,3);

ExpectedMethodMeans = zeros(M,4,2,2,2);


% Independent calculation using the configuration
% dimension, without reshaping the factorial array.

for k = 1:3

    Indices = find(ExpectedKernelIndex == k);


    assert(numel(Indices) == 8);


    ExpectedKernelMeans(:,:,:,:,k) = ...
        sum(Stats.AUC(:,:,:,:,Indices),5)/8;
end


for m = 1:2

    Indices = find(ExpectedMethodIndex == m);


    assert(numel(Indices) == 12);


    ExpectedMethodMeans(:,:,:,:,m) = ...
        sum(Stats.AUC(:,:,:,:,Indices),5)/12;
end


E1 = CompareNumeric( ...
    Stats.KernelMeanAUC,ExpectedKernelMeans,Tol);


E2 = CompareNumeric( ...
    Stats.MethodMeanAUC,ExpectedMethodMeans,Tol);


% Reconstruct the historical multidimensional
% mean expressions separately.

HistoricalKernelMeans = zeros(M,4,2,2,3);


for k = 1:3

    Z = reshape(ExpectedF(:,:,:,:,k,:,:), ...
        M,4,2,2,2,4);


    HistoricalKernelMeans(:,:,:,:,k) = ...
        reshape(mean(Z,[5 6]),M,4,2,2);
end


HistoricalMethodMeans = reshape( ...
    mean(ExpectedF,[5 7]),M,4,2,2,2);


assert(isequal( ...
    Stats.KernelMeanAUC,HistoricalKernelMeans));


assert(isequal( ...
    Stats.MethodMeanAUC,HistoricalMethodMeans));


MaxError(t) = max(E1,E2);


NumChecks(t) = 2*numel(ExpectedKernelMeans) ...
    +2*numel(ExpectedMethodMeans)+5;


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 16. Test 11: Density slopes and regression weights



%% 16.1. Independent density marginal means

t = 11;

Executed(t) = true;


ExpectedDensityMeans = zeros(M,4,2,2,4);


for q = 1:4

    Indices = find(ExpectedDensityIndex == q);


    assert(numel(Indices) == 6);


    ExpectedDensityMeans(:,:,:,:,q) = ...
        sum(Stats.AUC(:,:,:,:,Indices),5)/6;
end


E1 = CompareNumeric( ...
    Stats.DensityMeanAUC,ExpectedDensityMeans,Tol);



%% 16.2. Independent intercept-inclusive regression

ExpectedSlope = zeros(M,4,2,2);


Design = [ones(4,1),(1:4)'];


for b = 1:4

    for s = 1:2

        for d = 1:2

            Z = reshape( ...
                ExpectedDensityMeans(:,b,s,d,:),M,4);


            Coefficients = Design\Z';


            ExpectedSlope(:,b,s,d) = ...
                Coefficients(2,:)';
        end
    end
end


E2 = CompareNumeric( ...
    Stats.DensitySlope,ExpectedSlope,Tol);



%% 16.3. Historical density slope arithmetic

ExpectedWeights = [-0.3;-0.1;0.1;0.3];


E3 = CompareNumeric( ...
    Stats.DensityTrendWeights,ExpectedWeights,Tol);


assert(isequal(Stats.DensityCoordinates,(1:4)'));


HistoricalDensityMeans = reshape( ...
    mean(ExpectedF,[5 6]),M,4,2,2,4);


assert(isequal( ...
    Stats.DensityMeanAUC,HistoricalDensityMeans));


HistoricalSlope = zeros(M,4,2,2);


for q = 1:4

    HistoricalSlope = HistoricalSlope ...
        +ExpectedWeights(q) ...
        *HistoricalDensityMeans(:,:,:,:,q);
end


E4 = CompareNumeric( ...
    Stats.DensitySlope,HistoricalSlope,Tol);



%% 16.4. Analytical slope units

PrescribedSlopes = [-0.03,-0.01,0,0.01,0.03];


for i = 1:numel(PrescribedSlopes)

    B = PrescribedSlopes(i);


    Z = 0.1+B*(1:4)';


    WeightedSlope = sum(ExpectedWeights.*Z);


    E = CompareNumeric(WeightedSlope,B,Tol);


    MaxError(t) = max(MaxError(t),E);
end


% A linear change of 0.03 from 10% to 40%
% corresponds to a slope of 0.01 per 10%.

E5 = CompareNumeric( ...
    sum(ExpectedWeights.*[0.1;0.11;0.12;0.13]), ...
    0.01,Tol);


assert(strcmp(Stats.Metadata.DensityTrendUnits, ...
    'Normalized AUC per 10 percentage points'));


MaxError(t) = max([MaxError(t),E1,E2,E3,E4,E5]);


NumChecks(t) = 2*numel(ExpectedDensityMeans) ...
    +2*numel(ExpectedSlope) ...
    +numel(ExpectedWeights) ...
    +numel(PrescribedSlopes)+8;


fprintf('Density regression maximum error: %.12g\n',E2);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 17. Test 12: Paired factorial contrast construction

t = 12;

Executed(t) = true;


ExpectedDifferences = zeros(M,4,2,2,5);


for k = 1:3

    ExpectedDifferences(:,:,:,:,k) = ...
        ExpectedKernelMeans(:,:,:,:,k) ...
        -Stats.RawAUC;
end


ExpectedDifferences(:,:,:,:,4) = ...
    ExpectedMethodMeans(:,:,:,:,1) ...
    -ExpectedMethodMeans(:,:,:,:,2);


ExpectedDifferences(:,:,:,:,5) = ExpectedSlope;


MaxError(t) = CompareNumeric( ...
    Stats.ContrastDifferences,ExpectedDifferences,Tol);


ExpectedComparisons = { ...
    'Cosine_minus_Raw', ...
    'Gaussian_minus_Raw', ...
    'Spearman_minus_Raw', ...
    'KNN_minus_MST', ...
    'DensityTrend'};


assert(isequal(Stats.ComparisonNames,ExpectedComparisons));


T = Stats.ContrastMetadata;


ExpectedHypothesisNames = strings(20,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

            h = h+1;


            ExpectedHypothesisNames(h) = sprintf( ...
                '%s_%s_%s', ...
                ExpectedComparisons{c}, ...
                SessionNames{s},DirectionNames{d});


            assert(T.ContrastIndex(h) == c);

            assert(T.SessionIndex(h) == s);

            assert(T.DirectionIndex(h) == d);


            assert(strcmp(T.Name(h), ...
                ExpectedHypothesisNames(h)));


            assert(strcmp(T.Comparison(h), ...
                ExpectedComparisons{c}));


            assert(strcmp(Stats.Tests.Results(h).Name, ...
                ExpectedHypothesisNames(h)));


            assert(isequal(Stats.Tests.Results(h).X(:),X));


            D = ExpectedDifferences(:,Cog,s,d,c);


            E = CompareNumeric( ...
                Stats.Tests.Results(h).Statistics.MeanDifference, ...
                mean(D),Tol);


            MaxError(t) = max(MaxError(t),E);
        end
    end
end


assert(numel(unique(ExpectedHypothesisNames)) == 20);


NumChecks(t) = numel(ExpectedDifferences)+20*8+2;


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 18. Test 13: Independent inference and Holm correction

t = 13;

Executed(t) = true;


Correction = 1/M+mean(NumTest./NumTrain);


ExpectedP = zeros(20,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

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


E1 = CompareNumeric(Stats.Tests.P,ExpectedP,TolInference);


E2 = CompareNumeric( ...
    Stats.Tests.PHolm,ExpectedPHolm,TolInference);


assert(isequal( ...
    Stats.Tests.Significant,ExpectedPHolm<Alpha));


assert(strcmp(Stats.Tests.CorrectionMethod,'Holm'));


assert(Stats.Tests.NumContrasts == 20);


MaxError(t) = max([MaxError(t),E1,E2]);


NumChecks(t) = NumChecks(t)+62;


fprintf('Independent raw p-value error: %.12g\n',E1);

fprintf('Independent Holm p-value error: %.12g\n',E2);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 19. Test 14: Realized resampling correction

t = 14;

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


NominalP = zeros(20,1);

RealizedP = zeros(20,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

            h = h+1;


            D = Stats.ContrastDifferences(:,Cog,s,d,c);


            Nominal = IndependentInference( ...
                D,NominalCorrection,Alpha);


            Realized = IndependentInference( ...
                D,RealizedCorrection,Alpha);


            NominalP(h) = Nominal.P;

            RealizedP(h) = Realized.P;


            Actual = Stats.Tests.Results(h).Statistics;


            E = CompareInference( ...
                Actual,Realized,TolInference);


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


fprintf('Realized test/train ratio: %.12g\n',RealizedRatio);

fprintf('Nominal correction: %.12g\n',NominalCorrection);

fprintf('Realized correction: %.12g\n',RealizedCorrection);

fprintf('Relative SE change: %.8f %%\n',RelativeSEChange);

fprintf('Maximum raw p-value change: %.12g\n', ...
    max(abs(NominalP-RealizedP)));

fprintf('Maximum Holm p-value change: %.12g\n', ...
    max(abs(NominalHolm-RealizedHolm)));

fprintf('Changed significance decisions: %d\n', ...
    NumChangedDecisions);


NumChecks(t) = NumChecks(t)+2*M+24;


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 20. Test 15: Cross-session reporting



%% 20.1. Independently reconstruct reporting criteria

t = 15;

Executed(t) = true;


Findings = Stats.CrossSessionFindings;


ExpectedRetained = false(5,2);

ExpectedReplicated = false(5,2);


NumNearZeroComparisons = 0;


for c = 1:5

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


        E3 = CompareNumeric(StoredD1,D1,Tol);

        E4 = CompareNumeric(StoredD2,D2,Tol);

        MaxError(t) = max([MaxError(t),E3,E4]);


        if abs(D1)>Tol && abs(D2)>Tol

            assert(sign(StoredD1)==sign(D1));

            assert(sign(StoredD2)==sign(D2));

            NumChecks(t) = NumChecks(t)+2;

        else

            NumNearZeroComparisons = ...
                NumNearZeroComparisons+1;
        end


        Sig1 = Stats.Tests.PHolm(i1)<Alpha;

        Sig2 = Stats.Tests.PHolm(i2)<Alpha;


        SameDirection = ...
            sign(StoredD1)==sign(StoredD2) && StoredD1~=0;


        Large1 = abs(StoredD1)>=MinAbsDeltaAUC;

        Large2 = abs(StoredD2)>=MinAbsDeltaAUC;


        Replicated = Sig1 && Sig2 && SameDirection;


        Retained = Replicated && Large1 && Large2;


        ExpectedReplicated(c,d) = Replicated;

        ExpectedRetained(c,d) = Retained;


        E1 = CompareNumeric(F.DeltaAUC_REST1,D1,Tol);

        E2 = CompareNumeric(F.DeltaAUC_REST2,D2,Tol);


        MaxError(t) = max([MaxError(t),E1,E2]);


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


        NumChecks(t) = NumChecks(t)+15;
    end
end


fprintf('Comparisons involving near-zero effects: %d\n', ...
    NumNearZeroComparisons);



%% 20.2. Verify prescribed synthetic outcomes

% Expected main-text retention:
%
%                       Low    High
%   Cosine               1      1
%   Gaussian             1      0
%   Spearman             0      0
%   KNN minus MST        0      1
%   Density trend        0      1

PrescribedRetained = logical([ ...
    1,1; ...
    1,0; ...
    0,0; ...
    0,1; ...
    0,1]);


assert(isequal(ExpectedRetained,PrescribedRetained));


% Explicitly verify the small but reproducible
% low-pass Spearman effect.

assert(ExpectedReplicated(3,1));

assert(~ExpectedRetained(3,1));


% Explicitly verify the opposite-sign high-pass
% Spearman effect.

assert(~ExpectedReplicated(3,2));


NumChecks(t) = NumChecks(t)+13;



%% 20.3. Verify reporting threshold independence

StrictStats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives,Alpha,0.1);


assert(isequaln(StrictStats.Tests,Stats.Tests));


assert(isequal( ...
    [StrictStats.CrossSessionFindings.Replicated], ...
    [Findings.Replicated]));


assert(~any( ...
    [StrictStats.CrossSessionFindings.RetainInMainText]));


NumChecks(t) = NumChecks(t)+12;


fprintf('Matched cross-session comparisons: %d\n', ...
    numel(Findings));

fprintf('Replicated comparisons: %d\n', ...
    nnz(ExpectedReplicated));

fprintf('Retained comparisons: %d\n', ...
    nnz(ExpectedRetained));


for c = 1:5

    fprintf('  %-22s Low: %d | High: %d\n', ...
        ExpectedComparisons{c}, ...
        ExpectedRetained(c,1),ExpectedRetained(c,2));
end


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 21. Test 16: Descriptive factorial effects

t = 16;

Executed(t) = true;


ExpectedREST1 = reshape( ...
    mean(ExpectedDifferences(:,:,1,:,:),1),4,2,5);


ExpectedREST2 = reshape( ...
    mean(ExpectedDifferences(:,:,2,:,:),1),4,2,5);


E1 = CompareNumeric( ...
    Stats.ContrastEffectREST1,ExpectedREST1,Tol);


E2 = CompareNumeric( ...
    Stats.ContrastEffectREST2,ExpectedREST2,Tol);


% Compute same-sign agreement without using sign().

ExpectedSameSign = ...
    (ExpectedREST1>0 & ExpectedREST2>0) ...
    |(ExpectedREST1<0 & ExpectedREST2<0);


% Near-zero effects may differ in floating-point
% sign between equivalent aggregation expressions.
% Require agreement for numerically resolved effects.

Resolved = abs(ExpectedREST1)>Tol ...
    &abs(ExpectedREST2)>Tol;


assert(isequal( ...
    Stats.ContrastSameSign(Resolved), ...
    ExpectedSameSign(Resolved)));


% Verify exact agreement with the stored effects
% for every configuration, including near-zero ones.

StoredSameSign = ...
    (Stats.ContrastEffectREST1>0 ...
    &Stats.ContrastEffectREST2>0) ...
    |(Stats.ContrastEffectREST1<0 ...
    &Stats.ContrastEffectREST2<0);


assert(isequal(Stats.ContrastSameSign,StoredSameSign));


% Recover the prescribed Cognition marginal effects.

PrescribedEffects = zeros(5,2,2);


PrescribedEffects(1:3,:,:) = KernelEffects;


PrescribedEffects(4,:,:) = reshape( ...
    MethodEffects,1,2,2);


PrescribedEffects(5,:,:) = reshape( ...
    DensityEffects,1,2,2);


ActualEffects = zeros(5,2,2);


for c = 1:5

    for s = 1:2

        for d = 1:2

            ActualEffects(c,s,d) = mean( ...
                Stats.ContrastDifferences(:,Cog,s,d,c));
        end
    end
end


E3 = CompareNumeric( ...
    ActualEffects,PrescribedEffects,Tol);


MaxError(t) = max([E1,E2,E3]);


NumChecks(t) = 2*numel(ExpectedREST1) ...
    +nnz(Resolved)+numel(StoredSameSign) ...
    +numel(PrescribedEffects);


fprintf('Prescribed factorial effect error: %.12g\n',E3);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 22. Test 17: Historical behavioral summary tables

t = 17;

Executed(t) = true;


[C,E] = CheckSummary(Stats,AllArchives,Tol);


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



%% 23. Test 18: Archive and factor ordering invariance



%% 23.1. Affinity archive permutation

t = 18;

Executed(t) = true;


Order = randperm(Stream,24);


PermutedStats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives(Order), ...
    Alpha,MinAbsDeltaAUC);


assert(isequaln(PermutedStats,Stats));


NumChecks(t) = NumChecks(t)+1;



%% 23.2. Column cell orientation

ColumnStats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives(:), ...
    Alpha,MinAbsDeltaAUC);


assert(isequaln(ColumnStats,Stats));


NumChecks(t) = NumChecks(t)+1;



%% 23.3. Default arguments

DefaultStats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives);


assert(isequaln(DefaultStats,Stats));


NumChecks(t) = NumChecks(t)+1;



%% 23.4. Behavioral factor permutation

FactorOrder = [4,3,1,2];


PermutedReference = PermuteFactors( ...
    ReferenceArchive,FactorOrder);


PermutedAffinity = cell(1,24);


for p = 1:24

    PermutedAffinity{p} = PermuteFactors( ...
        AffinityArchives{p},FactorOrder);
end


FactorStats = Paper3_StatisticsLayer4( ...
    PermutedReference,PermutedAffinity, ...
    Alpha,MinAbsDeltaAUC);


assert(isequal( ...
    FactorStats.FactorNames,FactorNames(FactorOrder)));


% Continuous quantities are compared with tolerance
% because multidimensional reduction order may
% produce tiny floating-point discrepancies.

FieldsDim2 = { ...
    'AUC', ...
    'MeanCurves', ...
    'RawAUC', ...
    'FactorialAUC', ...
    'KernelMeanAUC', ...
    'MethodMeanAUC', ...
    'DensityMeanAUC', ...
    'DensitySlope', ...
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


% Validate rank-based statistics separately because exact
% ties can be broken by floating-point reduction order.

NumChangedRankPairs = 0;

NumAffectedRankVectors = 0;

MaxRankingDifference = 0;

MaxRankPairAUCDifference = 0;


for b = 1:4

    for d = 1:2

        OriginalAUC = zeros(25,2);

        PermutedAUC = zeros(25,2);

        AllRanksIdentical = true;


        for s = 1:2

            A = reshape( ...
                Stats.MeanAUC(FactorOrder(b),s,d,:),[],1);

            B = reshape(FactorStats.MeanAUC(b,s,d,:),[],1);

            OriginalAUC(:,s) = A;

            PermutedAUC(:,s) = B;


            E = CompareNumeric(A,B,Tol);

            MaxError(t) = max(MaxError(t),E);

            NumChecks(t) = NumChecks(t)+numel(A);


            if ~isequal(tiedrank(A),tiedrank(B))

                AllRanksIdentical = false;

                NumAffectedRankVectors = ...
                    NumAffectedRankVectors+1;
            end


            % Any changed pairwise ordering must involve
            % numerically equivalent AUCs in both runs.

            for i = 1:numel(A)-1

                for j = i+1:numel(A)

                    DifferenceA = A(i)-A(j);

                    DifferenceB = B(i)-B(j);

                    if sign(DifferenceA)~=sign(DifferenceB)

                        assert(abs(DifferenceA)<=Tol);

                        assert(abs(DifferenceB)<=Tol);

                        NumChangedRankPairs = ...
                            NumChangedRankPairs+1;

                        MaxRankPairAUCDifference = max([ ...
                            MaxRankPairAUCDifference, ...
                            abs(DifferenceA),abs(DifferenceB)]);
                    end

                    NumChecks(t) = NumChecks(t)+1;
                end
            end
        end


        % Independently reconstruct each Spearman value.

        ExpectedOriginal = corr( ...
            tiedrank(OriginalAUC(:,1)), ...
            tiedrank(OriginalAUC(:,2)),'Type','Pearson');

        ExpectedPermuted = corr( ...
            tiedrank(PermutedAUC(:,1)), ...
            tiedrank(PermutedAUC(:,2)),'Type','Pearson');

        ObservedOriginal = Stats.RankingRho(FactorOrder(b),d);

        ObservedPermuted = FactorStats.RankingRho(b,d);


        E1 = CompareNumeric( ...
            ObservedOriginal,ExpectedOriginal,Tol);

        E2 = CompareNumeric( ...
            ObservedPermuted,ExpectedPermuted,Tol);

        MaxError(t) = max([MaxError(t),E1,E2]);

        NumChecks(t) = NumChecks(t)+2;


        if AllRanksIdentical

            E = CompareNumeric( ...
                ObservedOriginal,ObservedPermuted,Tol);

            MaxError(t) = max(MaxError(t),E);

            NumChecks(t) = NumChecks(t)+1;
        end


        if isfinite(ObservedOriginal) && isfinite(ObservedPermuted)

            MaxRankingDifference = max( ...
                MaxRankingDifference, ...
                abs(ObservedOriginal-ObservedPermuted));
        end
    end
end


fprintf('Affected ranking vectors: %d\n', ...
    NumAffectedRankVectors);

fprintf('Changed pairwise rank relationships: %d\n', ...
    NumChangedRankPairs);

fprintf('Maximum AUC difference within changed pairs: %.12g\n', ...
    MaxRankPairAUCDifference);

fprintf('Maximum numerical ranking sensitivity: %.12g\n', ...
    MaxRankingDifference);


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


[C,E3] = CheckSummary( ...
    FactorStats,[{PermutedReference},PermutedAffinity],Tol);


MaxError(t) = max([MaxError(t),E1,E2,E3]);


NumChecks(t) = NumChecks(t)+81+C;


fprintf('Archive permutation: exact agreement\n');

fprintf('Column cell orientation: exact agreement\n');

fprintf('Default arguments: exact agreement\n');

fprintf('Factor permutation maximum error: %.12g\n', ...
    MaxError(t));


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 24. Test 19: Prediction precision



%% 24.1. Convert archived predictions to single precision

t = 19;

Executed(t) = true;


SingleReference = ConvertPrecision( ...
    ReferenceArchive,'single');


SingleAffinity = cell(1,24);


for p = 1:24

    SingleAffinity{p} = ConvertPrecision( ...
        AffinityArchives{p},'single');
end


SingleStats = Paper3_StatisticsLayer4( ...
    SingleReference,SingleAffinity, ...
    Alpha,MinAbsDeltaAUC);


assert(isa(SingleStats.AUC,'double'));

assert(isa(SingleStats.MeanCurves,'double'));

assert(isa(SingleStats.FactorialAUC,'double'));

assert(isa(SingleStats.ContrastDifferences,'double'));


NumChecks(t) = NumChecks(t)+4;



%% 24.2. Explicit double conversion reference

% Convert the quantized single-precision inputs
% back to double before calling the function.
%
% This separates input quantization from
% subsequent computational precision.

QuantizedReference = ConvertPrecision( ...
    SingleReference,'double');


QuantizedAffinity = cell(1,24);


for p = 1:24

    QuantizedAffinity{p} = ConvertPrecision( ...
        SingleAffinity{p},'double');
end


QuantizedStats = Paper3_StatisticsLayer4( ...
    QuantizedReference,QuantizedAffinity, ...
    Alpha,MinAbsDeltaAUC);


NumericalFields = { ...
    'AUC', ...
    'MeanAUC', ...
    'MeanCurves', ...
    'RawAUC', ...
    'FactorialAUC', ...
    'KernelMeanAUC', ...
    'MethodMeanAUC', ...
    'DensityMeanAUC', ...
    'DensitySlope', ...
    'ContrastDifferences', ...
    'CurveSpearman', ...
    'CurvePearson', ...
    'CurveMAD', ...
    'CurveBias', ...
    'RankingRho', ...
    'ContrastEffectREST1', ...
    'ContrastEffectREST2', ...
    'ContrastSameSign'};


for f = 1:numel(NumericalFields)

    Field = NumericalFields{f};


    assert(isequaln( ...
        SingleStats.(Field),QuantizedStats.(Field)));


    NumChecks(t) = NumChecks(t) ...
        +numel(SingleStats.(Field));
end


assert(isequaln(SingleStats.Tests,QuantizedStats.Tests));


assert(isequaln( ...
    SingleStats.CrossSessionFindings, ...
    QuantizedStats.CrossSessionFindings));


assert(isequaln( ...
    SingleStats.Summary,QuantizedStats.Summary));


NumChecks(t) = NumChecks(t)+3;



%% 24.3. Quantify input quantization effects

QuantizationAUCError = max(abs( ...
    SingleStats.AUC(:)-Stats.AUC(:)));


QuantizationCurveError = max(abs( ...
    SingleStats.MeanCurves(:)-Stats.MeanCurves(:)));


QuantizationContrastError = max(abs( ...
    SingleStats.ContrastDifferences(:) ...
    -Stats.ContrastDifferences(:)));


assert(QuantizationAUCError <= 1e-7);

assert(QuantizationCurveError <= 1e-7);

assert(QuantizationContrastError <= 1e-7);


assert(isequal( ...
    SingleStats.Tests.Significant,Stats.Tests.Significant));


assert(isequal( ...
    [SingleStats.CrossSessionFindings.RetainInMainText], ...
    [Stats.CrossSessionFindings.RetainInMainText]));


NumChecks(t) = NumChecks(t)+33;



%% 24.4. Mixed archive precision

MixedAffinity = AffinityArchives;


MixedAffinity(1:2:end) = SingleAffinity(1:2:end);


MixedStats = Paper3_StatisticsLayer4( ...
    ReferenceArchive,MixedAffinity, ...
    Alpha,MinAbsDeltaAUC);


MixedExpectedAUC = Stats.AUC;


for p = 1:2:24

    MixedExpectedAUC(:,:,:,:,p+1) = ...
        SingleStats.AUC(:,:,:,:,p+1);
end


MaxError(t) = CompareNumeric( ...
    MixedStats.AUC,MixedExpectedAUC,Tol);


NumChecks(t) = NumChecks(t)+numel(MixedExpectedAUC);


fprintf('Single versus explicitly converted double: exact\n');

fprintf('Input quantization AUC error: %.12g\n', ...
    QuantizationAUCError);

fprintf('Input quantization curve error: %.12g\n', ...
    QuantizationCurveError);

fprintf('Input quantization contrast error: %.12g\n', ...
    QuantizationContrastError);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 25. Test 20: Invalid inputs and archive pairing



%% 25.1. Valid pairing across all configurations

t = 20;

Executed(t) = true;


for p = 1:24

    PairInfo = Paper3_ValidateStatisticalInputs( ...
        ReferenceArchive,AffinityArchives{p});


    assert(PairInfo.PairingVerified);

    assert(isequal(PairInfo.NumTrain(:),NumTrain));

    assert(isequal(PairInfo.NumTest(:),NumTest));

    assert(PairInfo.NumSplits == M);


    NumChecks(t) = NumChecks(t)+4;
end



%% 25.2. Invalid top-level inputs

NumRejected = 0;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    [],AffinityArchives));

NumRejected = NumRejected+1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,struct()));

NumRejected = NumRejected+1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,AffinityArchives(1:23)));

NumRejected = NumRejected+1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,[AffinityArchives,AffinityArchives(1)]));

NumRejected = NumRejected+1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,reshape(AffinityArchives,4,6)));

NumRejected = NumRejected+1;


InvalidAlpha = {0,1,-0.1,1.1,NaN,Inf,[0.01,0.05]};


for i = 1:numel(InvalidAlpha)

    ExpectFailure(@() Paper3_StatisticsLayer4( ...
        ReferenceArchive,AffinityArchives,InvalidAlpha{i}));


    NumRejected = NumRejected+1;
end


InvalidThreshold = {-0.01,NaN,Inf,[0.01,0.02]};


for i = 1:numel(InvalidThreshold)

    ExpectFailure(@() Paper3_StatisticsLayer4( ...
        ReferenceArchive,AffinityArchives, ...
        Alpha,InvalidThreshold{i}));


    NumRejected = NumRejected+1;
end



%% 25.3. Invalid reference archive identity

Bad = ReferenceArchive;

Bad.Results.PropertyIndex = 1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;


Bad = ReferenceArchive;

Bad.Results.PropertyName = 'FiberCount';


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;


Bad = ReferenceArchive;

Bad.Results = rmfield(Bad.Results,'PropertyName');


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;


Bad = ReferenceArchive;

Bad.Results.AffinityKernel = 'cosine';


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;


Bad = ReferenceArchive;

Bad.Results.TargetDensity = 0.1;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;


Bad = ReferenceArchive;

Bad.Results.BasisType = 'PopulationFromOuterTraining';


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    Bad,AffinityArchives));

NumRejected = NumRejected+1;



%% 25.4. Invalid factorial design

BadAffinity = AffinityArchives;

BadAffinity{24} = BadAffinity{1};


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1} = [];


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


RequiredIdentity = { ...
    'PropertyIndex', ...
    'AffinityKernel', ...
    'Sparsification', ...
    'TargetDensity', ...
    'AffinityParameter'};


for i = 1:numel(RequiredIdentity)

    BadAffinity = AffinityArchives;


    BadAffinity{1}.Results = rmfield( ...
        BadAffinity{1}.Results,RequiredIdentity{i});


    ExpectFailure(@() Paper3_StatisticsLayer4( ...
        ReferenceArchive,BadAffinity));


    NumRejected = NumRejected+1;
end


InvalidIdentity = { ...
    'PropertyIndex',1; ...
    'AffinityKernel','pearson'; ...
    'AffinityKernel','Cosine'; ...
    'AffinityKernel',1; ...
    'Sparsification','global'; ...
    'Sparsification',1; ...
    'TargetDensity',0.15; ...
    'TargetDensity',0; ...
    'TargetDensity',NaN; ...
    'TargetDensity',[0.1,0.2]; ...
    'AffinityParameter',1};


for i = 1:size(InvalidIdentity,1)

    BadAffinity = AffinityArchives;


    Field = InvalidIdentity{i,1};

    Value = InvalidIdentity{i,2};


    BadAffinity{1}.Results.(Field) = Value;


    ExpectFailure(@() Paper3_StatisticsLayer4( ...
        ReferenceArchive,BadAffinity));


    NumRejected = NumRejected+1;
end


% Gaussian parameter must equal one.

GaussianIndex = ExpectedIndex(2,1,1)-1;


BadAffinity = AffinityArchives;

BadAffinity{GaussianIndex}.Results.AffinityParameter = 2;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{GaussianIndex}.Results.AffinityParameter = [];


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;



%% 25.5. Invalid atlas and spectral support

BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Atlas.Scale = 2;

BadAffinity{1}.Results.Scale = 2;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Atlas.IsCortexOnly = false;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Atlas.RegionIndices = ...
    fliplr(RegionIndices);


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.KValues(1) = 4;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.KValues(end) = 215;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.ActualSpectralFractions = ...
    linspace(X(1),X(end),NK);


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;



%% 25.6. Invalid prediction arrays

BadAffinity = AffinityArchives;

BadAffinity{1}.Results.R2(1) = NaN;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.R2(1) = Inf;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.Completed(1) = false;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Results.R2 = ...
    BadAffinity{1}.Results.R2(1:end-1,:,:,:,:);


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;



%% 25.7. Invalid archive pairing

BadAffinity = AffinityArchives;

BadAffinity{1}.Results.SubjectIndices = ...
    flipud(SubjectIndices);


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1} = PermuteFactors( ...
    BadAffinity{1},[2,1,3,4]);


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.PredOpts.Covariate_REST1(1) = ...
    BadAffinity{1}.PredOpts.Covariate_REST1(1)+0.01;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.PredOpts.IncludeIntercept = true;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.PredOpts.Lambda(1) = Lambda(1)/2;

BadAffinity{1}.Cfg.Prediction.Lambda(1) = Lambda(1)/2;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Data.TR = 0.8;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Data.ScrubbingThreshold = 0.4;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


BadAffinity = AffinityArchives;

BadAffinity{1}.Cfg.Tasks.Names = {'REST2','REST1'};


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


% Swap two complete outer partitions.
%
% This preserves their internal validity but
% destroys the pairing with the reference archive.

BadAffinity = AffinityArchives;


BadSplits = BadAffinity{1}.PredOpts.Splits;


PartitionFields = {'tt','leftout','train','test'};


for i = 1:numel(PartitionFields)

    Field = PartitionFields{i};


    Z = BadSplits.(Field);


    Z([1,2]) = Z([2,1]);


    BadSplits.(Field) = Z;
end


BadAffinity{1}.PredOpts.Splits = BadSplits;


ExpectFailure(@() Paper3_StatisticsLayer4( ...
    ReferenceArchive,BadAffinity));

NumRejected = NumRejected+1;


NumChecks(t) = NumChecks(t)+NumRejected;


fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumRejected,NumRejected);


Passed(t) = true;


ReportPass(t,TestNames,NumChecks,MaxError);



%% 26. Test 21: Optional empirical verification

t = 21;


NumEmpiricalArchives = 0;

EmpiricalTime = NaN;


if isempty(ValidationOpts.EmpiricalDataDir)

    fprintf('\nTest 21 skipped: no empirical directory supplied.\n');

else

    Executed(t) = true;


    EmpiricalTimer = tic;


    DataDir = ValidationOpts.EmpiricalDataDir;


    assert(isfolder(DataDir), ...
        'Empirical data directory does not exist.');


    ReferenceFile = fullfile(DataDir, ...
        'Paper3_Property_NormalizedFiberDensity.mat');


    assert(isfile(ReferenceFile), ...
        'Missing empirical reference archive.');


    EmpiricalReference = load(ReferenceFile, ...
        'Results','PredOpts','Cfg');


    EmpiricalAffinity = cell(1,24);


    NumEmpiricalArchives = 1;


    p = 0;


    for k = 1:3

        for m = 1:2

            for q = 1:4

                p = p+1;


                FileName = sprintf( ...
                    'Paper3_Aff_%s_%s_%02d.mat', ...
                    KernelNames{k},MethodNames{m}, ...
                    DensityPercentages(q));


                FilePath = fullfile(DataDir,FileName);


                assert(isfile(FilePath), ...
                    'Missing empirical archive: %s',FileName);


                EmpiricalAffinity{p} = load(FilePath, ...
                    'Results','PredOpts','Cfg');


                NumEmpiricalArchives = ...
                    NumEmpiricalArchives+1;
            end
        end
    end


    EmpiricalStats = Paper3_StatisticsLayer4( ...
        EmpiricalReference,EmpiricalAffinity, ...
        Alpha,MinAbsDeltaAUC);


    EmpiricalArchives = ...
        [{EmpiricalReference},EmpiricalAffinity];


    [C,E,EmpiricalDiagnostics] = CheckEmpirical( ...
        EmpiricalStats,EmpiricalArchives,Tol,TolInference);


    NumChecks(t) = C;

    MaxError(t) = E;


    EmpiricalTime = toc(EmpiricalTimer);


    fprintf('\nEmpirical validation\n');

    fprintf('Archives loaded: %d\n',NumEmpiricalArchives);

    fprintf('Participants: %d\n', ...
        numel(EmpiricalStats.SubjectIndices));

    fprintf('Outer partitions: %d\n', ...
        size(EmpiricalStats.AUC,1));

    fprintf('Realized correction: %.12g\n', ...
        EmpiricalStats.CorrectionFactor);

    fprintf('Historical nominal correction: %.12g\n', ...
        EmpiricalDiagnostics.NominalCorrection);

    fprintf('Maximum raw p-value change: %.12g\n', ...
        EmpiricalDiagnostics.MaxRawPChange);

    fprintf('Maximum Holm p-value change: %.12g\n', ...
        EmpiricalDiagnostics.MaxHolmPChange);

    fprintf('Changed significance decisions: %d\n', ...
        EmpiricalDiagnostics.NumChangedDecisions);


    F = EmpiricalStats.CrossSessionFindings;


    fprintf('\nEmpirical Cognition contrasts\n');

    fprintf(['%-24s %-5s %11s %11s ' ...
        '%11s %11s %9s\n'], ...
        'Comparison','Band','Delta REST1','Delta REST2', ...
        'Holm REST1','Holm REST2','Retained');


    for i = 1:numel(F)

        fprintf(['%-24s %-5s %+11.6f %+11.6f ' ...
            '%11.4g %11.4g %9d\n'], ...
            F(i).Comparison,F(i).Direction, ...
            F(i).DeltaAUC_REST1,F(i).DeltaAUC_REST2, ...
            F(i).PHolm_REST1,F(i).PHolm_REST2, ...
            F(i).RetainInMainText);
    end


    fprintf('Empirical execution time: %.4f seconds\n', ...
        EmpiricalTime);


    Passed(t) = true;


    ReportPass(t,TestNames,NumChecks,MaxError);
end



%% 27. Global validation summary

TotalTime = toc(TotalTimer);


assert(all(Passed(Executed)), ...
    'One or more executed validation tests failed.');


assert(all(Passed(1:20)), ...
    'One or more mandatory validation tests failed.');


ValidationSummary = table( ...
    (1:21)',string(TestNames), ...
    Executed,Passed,NumChecks,MaxError, ...
    'VariableNames',{ ...
        'Test','Description','Executed','Passed', ...
        'NumChecks','MaxError'});


fprintf('\n');

fprintf('=============================================\n');

fprintf('Layer 4 statistical validation summary\n');

fprintf('=============================================\n');


disp(ValidationSummary);


fprintf('Mandatory tests passed: %d/20\n', ...
    nnz(Passed(1:20)));


fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Passed & Executed),nnz(Executed));


fprintf('Skipped tests: %d\n',nnz(~Executed));


fprintf('Total recorded checks: %d\n', ...
    sum(NumChecks(Executed)));


fprintf('Maximum numerical error: %.12g\n', ...
    max(MaxError(Executed)));


fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumRejected,NumRejected);


fprintf('Empirical archives verified: %d\n', ...
    NumEmpiricalArchives);


fprintf('Initial analysis time: %.4f seconds\n', ...
    AnalysisTime);


fprintf('Total execution time: %.4f seconds\n', ...
    TotalTime);


fprintf('\nAll executed Layer 4 validation tests passed.\n');



%% Local functions

function Archive = BuildArchive( ...
    Y,PredOpts,Cfg,K,FactorNames,SubjectIndices)
% Construct a synthetic prediction archive using
% the migrated prediction archive conventions.



    Results = struct();


    Results.R2 = Y;


    Results.R2_Cova = Y-0.15;


    Results.LambdaOpt = ...
        ones(size(Y))*PredOpts.Lambda(10);


    Results.KValues = K(:)';


    Results.ActualSpectralFractions = ...
        K(:)'/Cfg.Atlas.NumRegions;


    Results.Scale = Cfg.Atlas.Scale;


    Results.NumRegions = Cfg.Atlas.NumRegions;


    Results.FactorNames = FactorNames;


    Results.SubjectIndices = SubjectIndices(:);


    Results.Completed = true(numel(K),1);


    Archive = struct( ...
        'Results',Results, ...
        'PredOpts',PredOpts, ...
        'Cfg',Cfg);


end



function A = IndependentAUC(X,Y)
% Independently compute normalized trapezoidal
% integration without calling trapz.



    X = double(X(:));

    Y = double(Y);


    assert(size(Y,1) == numel(X));


    Width = diff(X);


    Midpoint = ...
        (Y(1:end-1,:)+Y(2:end,:))/2;


    A = sum(Width.*Midpoint,1) ...
        /(X(end)-X(1));


end



function E = CompareNumeric(A,B,Tol)
% Compare numerical arrays, including matching
% undefined values and signed infinities.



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



function Out = IndependentInference(D,Correction,Alpha)
% Independently compute the corrected resampled
% t-test from paired difference values.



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


        % Independent two-sided Student t probability
        % using the regularized incomplete beta function.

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
% Compare corrected resampled inference quantities.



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


        Current = CompareNumeric(A,B,Tol);


        E = max(E,Current);
    end


end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted probabilities
% using explicit ordered cumulative maxima.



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



function Index = FindCrossSession(Findings,Comparison,Direction)
% Identify a unique matched cross-session contrast.



    Index = find( ...
        strcmp({Findings.Comparison},Comparison) ...
        &strcmp({Findings.Direction},Direction));


    assert(isscalar(Index), ...
        'Expected exactly one cross-session comparison.');


end



function Archive = PermuteFactors(Archive,Order)
% Permute behavioral factors consistently across
% all archived prediction arrays.



    Fields = {'R2','R2_Cova','LambdaOpt'};


    for i = 1:numel(Fields)

        Field = Fields{i};


        Archive.Results.(Field) = PermuteDimension( ...
            Archive.Results.(Field),3,Order);
    end


    Archive.Results.FactorNames = ...
        Archive.Results.FactorNames(Order);


end



function Y = PermuteDimension(X,Dim,Order)
% Reorder one dimension without assuming a fixed
% number of array dimensions.



    Indices = repmat({':'},1,max(ndims(X),Dim));


    Indices{Dim} = Order;


    Y = X(Indices{:});


end



function Archive = ConvertPrecision(Archive,Precision)
% Convert prediction arrays to the requested
% numerical precision.



    Fields = {'R2','R2_Cova','LambdaOpt'};


    for i = 1:numel(Fields)

        Field = Fields{i};


        Archive.Results.(Field) = cast( ...
            Archive.Results.(Field),Precision);
    end


end



function [C,E] = CheckSummary(Stats,Archives,Tol)
% Independently verify historical behavioral
% summary table contents.



    C = 0;

    E = 0;


    K = Stats.KValues(:);


    NumCutoffs = numel(K);


    Names = lower(regexprep( ...
        string(Stats.FactorNames),'[\s_-]',''));


    Cog = find(strcmp(Names,'cognition'));

    PS = find(strcmp(Names,'processingspeed'));


    assert(isscalar(Cog) && isscalar(PS));


    TC = Stats.Summary.BehaviorCognition;

    TP = Stats.Summary.BehaviorProcessingSpeed;

    TS = Stats.Summary.CrossSession;


    assert(isequal(size(TC),[100,6]));

    assert(isequal(size(TP),[100,7]));

    assert(isequal(size(TS),[50,5]));


    assert(isequal(TC.Properties.VariableNames,{ ...
        'Affinity','Session','Direction', ...
        'AUC','MaxR2','KAtMax'}));


    assert(isequal(TP.Properties.VariableNames,{ ...
        'Affinity','Session','Direction', ...
        'MaxR2','KAtMax','NumPositive','FracPositive'}));


    assert(isequal(TS.Properties.VariableNames,{ ...
        'Affinity','Direction','Spearman','MAD','Bias'}));


    C = C+6;


    i = 0;

    j = 0;


    for p = 1:25

        Y = double(Archives{p}.Results.R2);


        Name = Stats.ConfigurationNames{p};


        for s = 1:2

            for d = 1:2

                i = i+1;


                assert(strcmp(TC.Affinity(i),Name));

                assert(strcmp(TP.Affinity(i),Name));


                assert(TC.Session(i) == s);

                assert(TP.Session(i) == s);


                assert(TC.Direction(i) == d);

                assert(TP.Direction(i) == d);


                CogY = Y(:,:,Cog,s,d);

                PSY = Y(:,:,PS,s,d);


                CogCurve = mean(CogY,2);

                PSCurve = mean(PSY,2);


                HistoricalAUC = mean( ...
                    trapz(K,CogY,1)/(K(end)-K(1)));


                [CogPeak,CogIndex] = max(CogCurve);

                [PSPeak,PSIndex] = max(PSCurve);


                NumPositive = nnz(PSCurve>0);


                Actual = [ ...
                    TC.AUC(i), ...
                    TC.MaxR2(i), ...
                    TC.KAtMax(i), ...
                    TP.MaxR2(i), ...
                    TP.KAtMax(i), ...
                    TP.NumPositive(i), ...
                    TP.FracPositive(i)];


                Expected = [ ...
                    HistoricalAUC, ...
                    CogPeak, ...
                    K(CogIndex), ...
                    PSPeak, ...
                    K(PSIndex), ...
                    NumPositive, ...
                    NumPositive/NumCutoffs];


                Current = CompareNumeric( ...
                    Actual,Expected,Tol);


                E = max(E,Current);


                C = C+13;
            end
        end


        for d = 1:2

            j = j+1;


            assert(strcmp(TS.Affinity(j),Name));

            assert(TS.Direction(j) == d);


            A = mean(Y(:,:,Cog,1,d),2);

            B = mean(Y(:,:,Cog,2,d),2);


            if all(A == A(1)) || all(B == B(1))

                Rho = NaN;

            else

                Rho = corr(A,B,'Type','Spearman');
            end


            Actual = [ ...
                TS.Spearman(j), ...
                TS.MAD(j), ...
                TS.Bias(j)];


            Expected = [ ...
                Rho, ...
                mean(abs(B-A)), ...
                mean(B-A)];


            Current = CompareNumeric( ...
                Actual,Expected,Tol);


            E = max(E,Current);


            C = C+5;
        end
    end


    assert(i == 100 && j == 50);


end



function [C,E,Diagnostics] = CheckEmpirical( ...
    Stats,Archives,Tol,TolInference)
% Independently verify empirical integration,
% factorial aggregation, inference and summaries.



    C = 0;

    E = 0;


    X = Stats.SpectralFractions(:);

    K = Stats.KValues(:);


    M = size(Stats.AUC,1);


    NK = numel(K);


    Cog = find(strcmp(Stats.FactorNames,'Cognition'));


    assert(isscalar(Cog));


    ExpectedAUC = zeros(M,4,2,2,25);


    for p = 1:25

        Y = double(Archives{p}.Results.R2);


        Historical = reshape( ...
            trapz(X,Y,1)/(X(end)-X(1)), ...
            M,4,2,2);


        ExpectedAUC(:,:,:,:,p) = Historical;


        Independent = zeros(M,4,2,2);


        for b = 1:4

            for s = 1:2

                for d = 1:2

                    Independent(:,b,s,d) = ...
                        IndependentAUC(X,Y(:,:,b,s,d))';
                end
            end
        end


        HistoricalK = reshape( ...
            trapz(K,Y,1)/(K(end)-K(1)), ...
            M,4,2,2);


        Current = max([ ...
            CompareNumeric(Stats.AUC(:,:,:,:,p),Historical,Tol), ...
            CompareNumeric(Stats.AUC(:,:,:,:,p),Independent,Tol), ...
            CompareNumeric(Stats.AUC(:,:,:,:,p),HistoricalK,Tol)]);


        E = max(E,Current);


        Curves = reshape(mean(Y,2),NK,4,2,2);


        Current = CompareNumeric( ...
            Stats.MeanCurves(:,:,:,:,p),Curves,Tol);


        E = max(E,Current);


        C = C+3*numel(Historical)+numel(Curves);


        for b = 1:4

            for d = 1:2

                A = Curves(:,b,1,d);

                B = Curves(:,b,2,d);


                if all(A == A(1)) || all(B == B(1))

                    Rho = NaN;

                    Pearson = NaN;

                else

                    Rho = corr(A,B,'Type','Spearman');

                    Pearson = corr(A,B,'Type','Pearson');
                end


                Actual = [ ...
                    Stats.CurveSpearman(b,d,p), ...
                    Stats.CurvePearson(b,d,p), ...
                    Stats.CurveMAD(b,d,p), ...
                    Stats.CurveBias(b,d,p)];


                Expected = [ ...
                    Rho,Pearson,mean(abs(B-A)),mean(B-A)];


                Current = CompareNumeric( ...
                    Actual,Expected,Tol);


                E = max(E,Current);


                C = C+4;
            end
        end
    end


    ExpectedMeanAUC = reshape( ...
        mean(ExpectedAUC,1),4,2,2,25);


    Current = CompareNumeric( ...
        Stats.MeanAUC,ExpectedMeanAUC,Tol);


    E = max(E,Current);


    C = C+numel(ExpectedMeanAUC);


    F = zeros(M,4,2,2,3,2,4);


    for k = 1:3

        for m = 1:2

            for q = 1:4

                p = 1+(k-1)*8+(m-1)*4+q;


                F(:,:,:,:,k,m,q) = ...
                    ExpectedAUC(:,:,:,:,p);
            end
        end
    end


    Current = CompareNumeric(Stats.FactorialAUC,F,Tol);


    E = max(E,Current);


    C = C+numel(F);


    D = zeros(M,4,2,2,5);


    Raw = ExpectedAUC(:,:,:,:,1);


    for k = 1:3

        Z = reshape(F(:,:,:,:,k,:,:),M,4,2,2,2,4);


        Marginal = reshape(mean(Z,[5 6]),M,4,2,2);


        D(:,:,:,:,k) = Marginal-Raw;
    end


    MethodMeans = reshape(mean(F,[5 7]),M,4,2,2,2);


    D(:,:,:,:,4) = ...
        MethodMeans(:,:,:,:,1)-MethodMeans(:,:,:,:,2);


    DensityMeans = reshape(mean(F,[5 6]),M,4,2,2,4);


    Weights = [-0.3,-0.1,0.1,0.3];


    for q = 1:4

        D(:,:,:,:,5) = D(:,:,:,:,5) ...
            +Weights(q)*DensityMeans(:,:,:,:,q);
    end


    Current = CompareNumeric( ...
        Stats.ContrastDifferences,D,Tol);


    E = max(E,Current);


    C = C+numel(D);


    ExpectedREST1 = reshape(mean(D(:,:,1,:,:),1),4,2,5);

    ExpectedREST2 = reshape(mean(D(:,:,2,:,:),1),4,2,5);


    Current = max([ ...
        CompareNumeric(Stats.ContrastEffectREST1,ExpectedREST1,Tol), ...
        CompareNumeric(Stats.ContrastEffectREST2,ExpectedREST2,Tol)]);


    E = max(E,Current);


    C = C+numel(ExpectedREST1)+numel(ExpectedREST2);


    Splits = Archives{1}.PredOpts.Splits;


    NumTrain = cellfun(@PartitionSize,Splits.tt);

    NumTest = cellfun(@PartitionSize,Splits.leftout);


    Correction = 1/M+mean(NumTest./NumTrain);


    NominalCorrection = 1/M+0.25;


    Current = CompareNumeric( ...
        Stats.CorrectionFactor,Correction,Tol);


    E = max(E,Current);


    C = C+1;


    RealizedP = zeros(20,1);

    NominalP = zeros(20,1);


    h = 0;


    for d = 1:2

        for s = 1:2

            for c = 1:5

                h = h+1;


                Delta = D(:,Cog,s,d,c);


                Actual = Stats.Tests.Results(h).Statistics;


                Realized = IndependentInference( ...
                    Delta,Correction,Stats.Alpha);


                Nominal = IndependentInference( ...
                    Delta,NominalCorrection,Stats.Alpha);


                Current = CompareInference( ...
                    Actual,Realized,TolInference);


                E = max(E,Current);


                RealizedP(h) = Realized.P;

                NominalP(h) = Nominal.P;


                C = C+10;
            end
        end
    end


    RealizedHolm = IndependentHolm(RealizedP);

    NominalHolm = IndependentHolm(NominalP);


    Current = max([ ...
        CompareNumeric(Stats.Tests.P,RealizedP,TolInference), ...
        CompareNumeric(Stats.Tests.PHolm,RealizedHolm,TolInference)]);


    E = max(E,Current);


    C = C+40;


    assert(isequal( ...
        Stats.Tests.Significant,RealizedHolm<Stats.Alpha));


    C = C+20;


    Findings = Stats.CrossSessionFindings;


    for i = 1:numel(Findings)

        Q = Findings(i);


        i1 = Q.Index_REST1;

        i2 = Q.Index_REST2;


        A = Stats.Tests.Results(i1).Statistics.MeanDifference;

        B = Stats.Tests.Results(i2).Statistics.MeanDifference;


        Replicated = ...
            RealizedHolm(i1)<Stats.Alpha ...
            &&RealizedHolm(i2)<Stats.Alpha ...
            &&sign(A)==sign(B) ...
            &&A~=0;


        Retained = Replicated ...
            &&abs(A)>=Stats.MinAbsDeltaAUC ...
            &&abs(B)>=Stats.MinAbsDeltaAUC;


        assert(Q.Replicated == Replicated);

        assert(Q.RetainInMainText == Retained);


        C = C+2;
    end


    [SummaryChecks,SummaryError] = CheckSummary( ...
        Stats,Archives,Tol);


    C = C+SummaryChecks;

    E = max(E,SummaryError);


    Diagnostics = struct();


    Diagnostics.NominalCorrection = NominalCorrection;


    Diagnostics.MaxRawPChange = ...
        max(abs(RealizedP-NominalP));


    Diagnostics.MaxHolmPChange = ...
        max(abs(RealizedHolm-NominalHolm));


    Diagnostics.NumChangedDecisions = nnz( ...
        (RealizedHolm<Stats.Alpha) ...
        ~=(NominalHolm<Stats.Alpha));


end



function N = PartitionSize(Indices)
% Support both numeric participant indices and
% logical partition masks.



    if islogical(Indices)

        N = nnz(Indices);

    else

        N = numel(Indices);
    end


end



function ExpectFailure(F)
% Require an invalid input to raise an error.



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
% Print a concise validation result.



    fprintf('Test %02d passed: %s\n',t,TestNames{t});


    fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
        NumChecks(t),MaxError(t));


end
