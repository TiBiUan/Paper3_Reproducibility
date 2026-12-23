%% Validate_ComputeCurveDissimilarity
%
% Description
% -----------
%   Validate GSPTB_ComputeCurveDissimilarity using
%   analytically defined and synthetic curves.
%
%   Verify mean absolute difference and Spearman
%   dissimilarity independently, including tied ranks,
%   identical curves, constant curves, numerical
%   precision, ordering invariance and invalid inputs.
%
%   Reproduce the historical pairwise dissimilarity
%   implementation from Paper3_EmbedPredictionCurves
%   and verify numerical equivalence on admissible
%   nondegenerate inputs.
%
% Notes
% -----
%   - Independent MAD reconstruction uses explicit
%     scalar accumulation.
%   - Independent Spearman reconstruction uses
%     independently assigned average ranks followed
%     by explicit Pearson correlation.
%   - Neither independent implementation calls corr,
%     pdist, tiedrank or squareform.
%   - Historical equivalence is assessed separately
%     from independent mathematical correctness.
%   - No empirical prediction archives are required.
%
% Dependencies
% ------------
%   GSPTB_ComputeCurveDissimilarity
%
%   Statistics and Machine Learning Toolbox:
%       corr



%% 1. Validation settings

clear;
clc;

ValidationTimer = tic;

Tol = 1e-12;

Stream = RandStream('mt19937ar','Seed',271828);

NumTests = 15;

TestNames = [ ...
    "Output dimensions, precision and defaults"; ...
    "Analytic MAD dissimilarities"; ...
    "Independent pairwise MAD reconstruction"; ...
    "Analytic Spearman dissimilarities"; ...
    "Independent Spearman reconstruction with tied ranks"; ...
    "Historical implementation equivalence"; ...
    "Dissimilarity matrix properties"; ...
    "Identical and rank-equivalent curves"; ...
    "Translation, scaling and monotonic transformations"; ...
    "Constant and near-constant curves"; ...
    "Configuration and sampling-position ordering invariance"; ...
    "Native single and explicit double precision"; ...
    "Minimum dimensions and degenerate cases"; ...
    "Invalid inputs and numerical overflow"; ...
    "Paper 3-sized joint-session dissimilarity matrices"];

Report = table( ...
    (1:NumTests)',TestNames, ...
    false(NumTests,1),false(NumTests,1), ...
    zeros(NumTests,1),zeros(NumTests,1), ...
    'VariableNames',{ ...
    'Test','Description','Executed','Passed', ...
    'NumChecks','MaxError'});

NumInvalidAttempted = 0;

NumInvalidRejected = 0;

Metrics = {'mad','spearman'};



%% 2. Generate initial synthetic curves

N = 100;

C = 12;

X = linspace(0,1,N)';

Y = zeros(N,C);

for c = 1:C

    Y(:,c) = ...
        0.02*c+ ...
        0.1*sin((1+mod(c,5))*pi*X)+ ...
        0.03*c*X.^2+ ...
        0.005*randn(Stream,N,1);
end

fprintf('Curve dissimilarity validation\n');

fprintf('Initial sampling positions: %d\n',N);

fprintf('Initial number of curves: %d\n',C);

fprintf('Numerical tolerance: %.12g\n\n',Tol);

InitialTimer = tic;

D_MAD = GSPTB_ComputeCurveDissimilarity(Y,'mad');

D_Spearman = ...
    GSPTB_ComputeCurveDissimilarity(Y,'spearman');

InitialAnalysisTime = toc(InitialTimer);

fprintf('Initial dissimilarity computation: ');

fprintf('%.4f seconds\n\n',InitialAnalysisTime);



%% 3. Test 1: Output dimensions, precision and defaults

NumChecks = 0;

MaxError = 0;

assert(isequal(size(D_MAD),[C,C]));

assert(isequal(size(D_Spearman),[C,C]));

assert(isa(D_MAD,'double'));

assert(isa(D_Spearman,'double'));

assert(isreal(D_MAD));

assert(isreal(D_Spearman));

assert(all(isfinite(D_MAD(:))));

assert(all(isfinite(D_Spearman(:))));

NumChecks = NumChecks+8;

Default = GSPTB_ComputeCurveDissimilarity(Y);

assert(isequal(Default,D_MAD));

Default = GSPTB_ComputeCurveDissimilarity(Y,[]);

assert(isequal(Default,D_MAD));

NumChecks = NumChecks+2;

MADNames = {'mad','MAD','MaD',"mad","MAD"};

SpearmanNames = { ...
    'spearman','SPEARMAN','Spearman', ...
    "spearman","SPEARMAN"};

for q = 1:numel(MADNames)

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Y,MADNames{q});

    [n,e] = CompareNumeric(Actual,D_MAD,0);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

for q = 1:numel(SpearmanNames)

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Y,SpearmanNames{q});

    [n,e] = CompareNumeric(Actual,D_Spearman,0);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

fprintf('Default metric: MAD.\n');

fprintf('Character and string metric names verified.\n');

Report = RecordPass(Report,1,NumChecks,MaxError);



%% 4. Test 2: Analytic MAD dissimilarities

NumChecks = 0;

MaxError = 0;


%% 4.1. Three analytically defined curves

Current = [ ...
    1,2,3; ...
    2,4,2; ...
    3,6,1];

Expected = [ ...
      0,  2,4/3; ...
      2,  0,8/3; ...
    4/3,8/3,  0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 4.2. Constant curves with known offsets

Current = repmat([-3,0,2,5],20,1);

Expected = [ ...
    0,3,5,8; ...
    3,0,2,5; ...
    5,2,0,3; ...
    8,5,3,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 4.3. Opposite and zero-valued curves

A = (-3:3)';

Current = [A,-A,zeros(size(A))];

Expected = [ ...
       0,24/7,12/7; ...
    24/7,   0,12/7; ...
    12/7,12/7,   0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Report = RecordPass(Report,2,NumChecks,MaxError);



%% 5. Test 3: Independent pairwise MAD reconstruction

NumChecks = 0;

MaxError = 0;

Dimensions = [ ...
      2, 2; ...
      5, 7; ...
     17, 4; ...
     40,15; ...
    100,12; ...
    200,20];

for q = 1:size(Dimensions,1)

    NumPositions = Dimensions(q,1);

    NumCurves = Dimensions(q,2);

    Current = randn( ...
        Stream,NumPositions,NumCurves);

    % Include positive and negative offsets.

    Current = Current+ ...
        linspace(-2,2,NumCurves);

    Expected = IndependentMAD(Current);

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Current,'mad');

    [n,e] = CompareNumeric(Actual,Expected,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

% Independently reconstruct the initial smooth curves.

Expected = IndependentMAD(Y);

[n,e] = CompareNumeric(D_MAD,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

fprintf('Independent scalar MAD accumulation verified.\n');

Report = RecordPass(Report,3,NumChecks,MaxError);



%% 6. Test 4: Analytic Spearman dissimilarities

NumChecks = 0;

MaxError = 0;


%% 6.1. Perfect agreement and reversed ranks

Current = [ ...
    1,2,3; ...
    2,4,2; ...
    3,6,1];

Expected = [ ...
    0,0,2; ...
    0,0,2; ...
    2,2,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 6.2. Zero rank correlation

Current = [ ...
    1,2; ...
    2,4; ...
    3,1; ...
    4,3];

Expected = [0,1;1,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 6.3. Nontrivial untied rank correlation

% For the two rank vectors below:
%
%   Sum of squared rank differences = 2
%   Number of positions = 4
%
%   rho = 1 - 6*2/(4*(4^2-1)) = 0.8
%   D   = 0.2

Current = [ ...
    1,1; ...
    2,3; ...
    3,2; ...
    4,4];

Expected = [0,0.2;0.2,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 6.4. Analytic tied-rank example

% Average ranks:
%
%   A = [1.5;1.5;3.5;3.5]
%   B = [1.5;3.5;1.5;3.5]
%
% Their centered rank vectors are orthogonal.

Current = [ ...
    1,1; ...
    1,2; ...
    2,1; ...
    2,2];

Expected = [0,1;1,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

fprintf('Analytic Spearman dissimilarities verified.\n');

Report = RecordPass(Report,4,NumChecks,MaxError);



%% 7. Test 5: Independent Spearman reconstruction

NumChecks = 0;

MaxError = 0;


%% 7.1. Independently verify average-rank assignment

Current = [4;1;1;3;4;2];

Expected = [5.5;1.5;1.5;4;5.5;3];

Actual = IndependentRanks(Current);

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Current = [8;8;8;8];

Expected = 2.5*ones(4,1);

Actual = IndependentRanks(Current);

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 7.2. Untied synthetic curves

Expected = IndependentSpearman(Y);

[n,e] = CompareNumeric(D_Spearman,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 7.3. Curves containing tied ranks

Dimensions = [ ...
     10, 5; ...
     40,12; ...
    100,20; ...
    200,15];

NumTiedCurves = 0;

for q = 1:size(Dimensions,1)

    NumPositions = Dimensions(q,1);

    NumCurves = Dimensions(q,2);

    Current = randi( ...
        Stream,5,NumPositions,NumCurves)-3;

    % Ensure nonconstant columns.

    Current(1,:) = -3;

    Current(end,:) = 3;

    for c = 1:NumCurves

        assert(numel(unique(Current(:,c))) < ...
            NumPositions);

        NumTiedCurves = NumTiedCurves+1;
    end

    Expected = IndependentSpearman(Current);

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Current,'spearman');

    [n,e] = CompareNumeric(Actual,Expected,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

NumChecks = NumChecks+NumTiedCurves;

fprintf('Curves containing tied ranks: %d\n', ...
    NumTiedCurves);

fprintf('Independent average-rank assignment verified.\n');

Report = RecordPass(Report,5,NumChecks,MaxError);



%% 8. Test 6: Historical implementation equivalence

NumChecks = 0;

MaxError = 0;

Cases = cell(6,1);

Cases{1} = Y;

Cases{2} = randn(Stream,40,15);

Cases{3} = randn(Stream,200,20);

Cases{4} = randi(Stream,8,100,12);

Cases{4}(1,:) = 0;

Cases{4}(end,:) = 9;

Cases{5} = [Y,Y(:,1),Y(:,2)];

Cases{6} = single(Y);

for q = 1:numel(Cases)

    Current = Cases{q};

    for m = 1:numel(Metrics)

        Metric = Metrics{m};

        % Historical caller converted inputs to double.

        Expected = HistoricalDistance( ...
            double(Current),string(Metric));

        Actual = GSPTB_ComputeCurveDissimilarity( ...
            Current,Metric);

        [n,e] = CompareNumeric(Actual,Expected,0);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end

fprintf('Historical numerical equivalence: exact.\n');

fprintf('Historical test cases: %d\n', ...
    numel(Cases)*numel(Metrics));

Report = RecordPass(Report,6,NumChecks,MaxError);



%% 9. Test 7: Dissimilarity matrix properties

NumChecks = 0;

MaxError = 0;

Current = randn(Stream,80,18);

for m = 1:numel(Metrics)

    Metric = Metrics{m};

    D = GSPTB_ComputeCurveDissimilarity( ...
        Current,Metric);

    NumCurves = size(Current,2);

    assert(isequal(D,D'));

    assert(all(diag(D) == 0));

    assert(all(D(:) >= 0));

    assert(all(isfinite(D(:))));

    assert(isa(D,'double'));

    assert(isreal(D));

    NumChecks = NumChecks+ ...
        3*numel(D)+NumCurves+3;

    if strcmp(Metric,'spearman')

        % Allow negligible correlation roundoff
        % at the theoretical upper bound.

        assert(all(D(:) <= 2+Tol));

        NumChecks = NumChecks+numel(D);
    end
end


%% 9.1. MAD triangle inequality

D = GSPTB_ComputeCurveDissimilarity(Current,'mad');

NumCurves = size(Current,2);

MaxViolation = 0;

for k = 1:NumCurves

    UpperBound = D(:,k)+D(k,:);

    Violation = D-UpperBound;

    MaxViolation = max( ...
        MaxViolation,max(Violation(:)));

    assert(all(Violation(:) <= Tol));

    NumChecks = NumChecks+numel(D);
end

MaxError = max(MaxError,MaxViolation);


%% 9.2. Spearman dissimilarity is not a metric

% The rank vectors below yield:
%
%   D(1,2) = 0.2
%   D(2,3) = 0.2
%   D(1,3) = 0.6
%
% Consequently, the triangle inequality is violated.

Current = [ ...
    1,2,3; ...
    2,1,1; ...
    3,3,2; ...
    4,4,4];

D = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

Expected = [ ...
      0,0.2,0.6; ...
    0.2,  0,0.2; ...
    0.6,0.2,  0];

[n,e] = CompareNumeric(D,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

TriangleViolation = D(1,3)-D(1,2)-D(2,3);

assert(TriangleViolation > 0);

NumChecks = NumChecks+1;

fprintf('Maximum MAD triangle violation: %.12g\n', ...
    MaxViolation);

fprintf('Analytic Spearman triangle violation: %.12g\n', ...
    TriangleViolation);

Report = RecordPass(Report,7,NumChecks,MaxError);



%% 10. Test 8: Identical and rank-equivalent curves

NumChecks = 0;

MaxError = 0;

A = (-5:5)';

Current = [ ...
    A,A,A+10,2*A,A.^3,-A];

D_MAD_Current = ...
    GSPTB_ComputeCurveDissimilarity(Current,'mad');

D_Spearman_Current = ...
    GSPTB_ComputeCurveDissimilarity( ...
        Current,'spearman');

assert(isequal(size(D_MAD_Current),[6,6]));

assert(isequal(size(D_Spearman_Current),[6,6]));

assert(D_MAD_Current(1,2) == 0);

assert(D_MAD_Current(1,3) == 10);

assert(D_MAD_Current(1,4) > 0);

assert(D_MAD_Current(1,5) > 0);

NumChecks = NumChecks+6;

Expected = zeros(6,6);

Expected(1:5,6) = 2;

Expected(6,1:5) = 2;

[n,e] = CompareNumeric( ...
    D_Spearman_Current,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

for m = 1:numel(Metrics)

    Metric = Metrics{m};

    D = GSPTB_ComputeCurveDissimilarity( ...
        Current,Metric);

    [n,e] = CompareNumeric(D(1,:),D(2,:),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

% Tied-rank equivalence under monotonic transforms.

A = [1;1;2;3;3;4;4];

Current = [A,A+5,A.^2,-A];

D = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

Expected = [ ...
    0,0,0,2; ...
    0,0,0,2; ...
    0,0,0,2; ...
    2,2,2,0];

[n,e] = CompareNumeric(D,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

fprintf('Identical curves retained as separate columns.\n');

fprintf('Rank-equivalent curves verified.\n');

Report = RecordPass(Report,8,NumChecks,MaxError);



%% 11. Test 9: Translation, scaling and transformations

NumChecks = 0;

MaxError = 0;


%% 11.1. Common translation and scaling for MAD

Current = randi(Stream,20,40,8)-10;

Reference = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current+32,'mad');

[n,e] = CompareNumeric(Actual,Reference,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

for Scale = [0,0.5,2,-3]

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Scale*Current,'mad');

    Expected = abs(Scale)*Reference;

    [n,e] = CompareNumeric(Actual,Expected,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end


%% 11.2. Position-dependent common offsets for MAD

CommonOffset = randi(Stream,10,40,1);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current+CommonOffset,'mad');

[n,e] = CompareNumeric(Actual,Reference,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 11.3. Independent positive affine transformations

Current = Y;

Reference = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

Scale = linspace(0.5,3,C);

Offset = linspace(-2,2,C);

Transformed = Current.*Scale+Offset;

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Transformed,'spearman');

[n,e] = CompareNumeric(Actual,Reference,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 11.4. Strictly increasing nonlinear transformations

Transformed = exp(Current);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Transformed,'spearman');

[n,e] = CompareNumeric(Actual,Reference,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 11.5. Common reversal of rank ordering

Actual = GSPTB_ComputeCurveDissimilarity( ...
    -Current,'spearman');

[n,e] = CompareNumeric(Actual,Reference,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 11.6. Reversal of one curve

Transformed = Current;

Transformed(:,1) = -Transformed(:,1);

Expected = Reference;

Expected(1,2:end) = 2-Reference(1,2:end);

Expected(2:end,1) = 2-Reference(2:end,1);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Transformed,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

fprintf('MAD translation and scaling properties verified.\n');

fprintf('Spearman monotonic invariance verified.\n');

Report = RecordPass(Report,9,NumChecks,MaxError);



%% 12. Test 10: Constant and near-constant curves

NumChecks = 0;

MaxError = 0;


%% 12.1. Constant curves accepted for MAD

Current = [ ...
    zeros(10,1), ...
    ones(10,1), ...
    3*ones(10,1)];

Expected = [ ...
    0,1,3; ...
    1,0,2; ...
    3,2,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 12.2. Constant curves rejected for Spearman

Cases = { ...
    zeros(10,1); ...
    ones(10,1); ...
    repmat([1,2,3],10,1); ...
    [Y,zeros(N,1)]; ...
    [ones(N,1),Y]; ...
    single(ones(10,2))};

for q = 1:numel(Cases)

    ExpectFailure(Cases{q},'spearman');

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumInvalidRejected = NumInvalidRejected+1;

    NumChecks = NumChecks+1;
end


%% 12.3. Near-constant double-precision curves

A = 1+(0:9)'*eps(1);

B = flipud(A);

Current = [A,B];

assert(numel(unique(A)) == 10);

Expected = [0,2;2,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n+1;

MaxError = max(MaxError,e);


%% 12.4. Near-constant single-precision curves

A = single(1)+ ...
    single((0:9)')*eps('single');

B = flipud(A);

Current = [A,B];

assert(numel(unique(A)) == 10);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n+1;

MaxError = max(MaxError,e);


%% 12.5. Nonconstant curves with tiny absolute variance

% Direct equality detects nonconstant curves even
% when a variance-based check could underflow.

A = (1:10)'*1e-200;

B = flipud(A);

Current = [A,B];

assert(all(A > 0));

assert(numel(unique(A)) == 10);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,Expected,Tol);

NumChecks = NumChecks+n+2;

MaxError = max(MaxError,e);

fprintf('Constant-curve rejection verified.\n');

fprintf('Near-constant double and single curves accepted.\n');

fprintf('Tiny-magnitude nonconstant curves accepted.\n');

Report = RecordPass(Report,10,NumChecks,MaxError);



%% 13. Test 11: Configuration and sampling ordering

NumChecks = 0;

MaxError = 0;

MaxConfigurationError = 0;

MaxSamplingError = 0;

Current = Y;

NumPositions = size(Current,1);

NumCurves = size(Current,2);

NumTrials = 20;

for m = 1:numel(Metrics)

    Metric = Metrics{m};

    Reference = GSPTB_ComputeCurveDissimilarity( ...
        Current,Metric);

    for trial = 1:NumTrials

        ConfigurationOrder = randperm( ...
            Stream,NumCurves);

        SamplingOrder = randperm( ...
            Stream,NumPositions);


        %% 13.1. Configuration ordering

        Actual = GSPTB_ComputeCurveDissimilarity( ...
            Current(:,ConfigurationOrder),Metric);

        Expected = Reference( ...
            ConfigurationOrder,ConfigurationOrder);

        [n,e] = CompareNumeric(Actual,Expected,Tol);

        NumChecks = NumChecks+n;

        MaxConfigurationError = max( ...
            MaxConfigurationError,e);


        %% 13.2. Common sampling-position ordering

        Actual = GSPTB_ComputeCurveDissimilarity( ...
            Current(SamplingOrder,:),Metric);

        [n,e] = CompareNumeric(Actual,Reference,Tol);

        NumChecks = NumChecks+n;

        MaxSamplingError = max(MaxSamplingError,e);


        %% 13.3. Combined ordering

        Actual = GSPTB_ComputeCurveDissimilarity( ...
            Current(SamplingOrder,ConfigurationOrder), ...
            Metric);

        [n,e] = CompareNumeric(Actual,Expected,Tol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end

MaxError = max([ ...
    MaxError,MaxConfigurationError,MaxSamplingError]);

fprintf('Configuration permutations per metric: %d\n', ...
    NumTrials);

fprintf('Sampling permutations per metric: %d\n', ...
    NumTrials);

fprintf('Maximum configuration-order error: %.12g\n', ...
    MaxConfigurationError);

fprintf('Maximum sampling-order error: %.12g\n', ...
    MaxSamplingError);

Report = RecordPass(Report,11,NumChecks,MaxError);



%% 14. Test 12: Native and double prediction precision

NumChecks = 0;

MaxError = 0;

SingleY = single(Y);

ConvertedY = double(SingleY);

Quantization = abs(ConvertedY-Y);

MaxQuantization = max(Quantization(:));

for m = 1:numel(Metrics)

    Metric = Metrics{m};

    SingleD = GSPTB_ComputeCurveDissimilarity( ...
        SingleY,Metric);

    ConvertedD = GSPTB_ComputeCurveDissimilarity( ...
        ConvertedY,Metric);

    assert(isa(SingleD,'double'));

    [n,e] = CompareNumeric(SingleD,ConvertedD,0);

    NumChecks = NumChecks+n+1;

    MaxError = max(MaxError,e);
end


%% 14.1. MAD sensitivity to input quantization

SingleD = GSPTB_ComputeCurveDissimilarity( ...
    SingleY,'mad');

Difference = abs(SingleD-D_MAD);

MaxMADQuantization = max(Difference(:));

% For each pair:
%
%   |MAD(Aq,Bq)-MAD(A,B)|
%       <= mean(|Aq-A|)+mean(|Bq-B|)

MeanQuantization = mean(Quantization,1);

Bound = MeanQuantization'+MeanQuantization;

assert(all(Difference(:) <= Bound(:)+Tol));

assert(MaxMADQuantization <= 2*MaxQuantization+Tol);

NumChecks = NumChecks+numel(Difference)+1;


%% 14.2. Spearman sensitivity when ranks are preserved

NumRankChanges = 0;

for c = 1:C

    OriginalRanks = IndependentRanks(Y(:,c));

    QuantizedRanks = IndependentRanks(ConvertedY(:,c));

    NumRankChanges = NumRankChanges+ ...
        nnz(OriginalRanks ~= QuantizedRanks);
end

SingleD = GSPTB_ComputeCurveDissimilarity( ...
    SingleY,'spearman');

Difference = abs(SingleD-D_Spearman);

MaxSpearmanQuantization = max(Difference(:));

if NumRankChanges == 0

    [n,e] = CompareNumeric( ...
        SingleD,D_Spearman,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end


%% 14.3. Deliberate rank changes after quantization

% Distinct double-precision values can become tied
% when converted to single precision.

A = [1;1+1e-9;2;3];

B = [1;2;3;4];

Current = [A,B];

Quantized = single(Current);

OriginalRanks = IndependentRanks(Current(:,1));

QuantizedRanks = IndependentRanks( ...
    double(Quantized(:,1)));

assert(any(OriginalRanks ~= QuantizedRanks));

OriginalD = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

QuantizedD = GSPTB_ComputeCurveDissimilarity( ...
    Quantized,'spearman');

assert(abs(QuantizedD(1,2)-OriginalD(1,2)) > Tol);

Expected = IndependentSpearman(double(Quantized));

[n,e] = CompareNumeric(QuantizedD,Expected,Tol);

NumChecks = NumChecks+n+2;

MaxError = max(MaxError,e);

fprintf('Single input versus explicit double: exact.\n');

fprintf('Maximum input quantization: %.12g\n', ...
    MaxQuantization);

fprintf('Maximum MAD quantization effect: %.12g\n', ...
    MaxMADQuantization);

fprintf('Maximum Spearman quantization effect: %.12g\n', ...
    MaxSpearmanQuantization);

fprintf('Rank changes in initial synthetic curves: %d\n', ...
    NumRankChanges);

fprintf('Deliberate rank-tie quantization effect: %.12g\n', ...
    abs(QuantizedD(1,2)-OriginalD(1,2)));

Report = RecordPass(Report,12,NumChecks,MaxError);



%% 15. Test 13: Minimum dimensions and degenerate cases

NumChecks = 0;

MaxError = 0;


%% 15.1. One nonconstant curve

Current = [1;2];

for m = 1:numel(Metrics)

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Current,Metrics{m});

    assert(isequal(size(Actual),[1,1]));

    assert(isa(Actual,'double'));

    assert(Actual == 0);

    NumChecks = NumChecks+3;
end


%% 15.2. One constant curve for MAD

Actual = GSPTB_ComputeCurveDissimilarity( ...
    [5;5],'mad');

assert(isequal(Actual,0));

NumChecks = NumChecks+1;


%% 15.3. Two sampling positions and multiple curves

Current = [ ...
    1,3,5; ...
    2,1,6];

ExpectedMAD = [ ...
      0,1.5,  4; ...
    1.5,  0,3.5; ...
      4,3.5,  0];

ExpectedSpearman = [ ...
    0,2,0; ...
    2,0,2; ...
    0,2,0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,ExpectedMAD,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'spearman');

[n,e] = CompareNumeric(Actual,ExpectedSpearman,Tol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 15.4. All curves identical and nonconstant

Current = repmat((1:10)',1,8);

for m = 1:numel(Metrics)

    Actual = GSPTB_ComputeCurveDissimilarity( ...
        Current,Metrics{m});

    [n,e] = CompareNumeric(Actual,zeros(8),Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end


%% 15.5. All curves identically zero for MAD

Actual = GSPTB_ComputeCurveDissimilarity( ...
    zeros(20,8),'mad');

[n,e] = CompareNumeric(Actual,zeros(8),0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

fprintf('Minimum admissible dimensions verified.\n');

fprintf('Degenerate zero-dissimilarity matrices verified.\n');

Report = RecordPass(Report,13,NumChecks,MaxError);



%% 16. Test 14: Invalid inputs and numerical overflow

NumChecks = 0;

MaxError = 0;


%% 16.1. Invalid curve matrices

InvalidCurves = { ...
    []; ...
    zeros(0,3); ...
    zeros(3,0); ...
    1; ...
    [1,2,3]; ...
    zeros(3,2,2); ...
    [1;NaN]; ...
    [1;Inf]; ...
    [1;-Inf]; ...
    [1;2+1i]; ...
    uint8([1;2]); ...
    int32([1;2]); ...
    logical([0;1]); ...
    sparse([1;2]); ...
    {'a';'b'}; ...
    'abc'; ...
    ["a";"b"]; ...
    struct('Y',[1;2])};

for q = 1:numel(InvalidCurves)

    for m = 1:numel(Metrics)

        ExpectFailure( ...
            InvalidCurves{q},Metrics{m});

        NumInvalidAttempted = NumInvalidAttempted+1;

        NumInvalidRejected = NumInvalidRejected+1;

        NumChecks = NumChecks+1;
    end
end


%% 16.2. Invalid metric specifications

InvalidMetrics = { ...
    'pearson'; ...
    'euclidean'; ...
    'cosine'; ...
    'manhattan'; ...
    'MAD '; ...
    ' spearman'; ...
    "unknown"; ...
    ""; ...
    string(missing); ...
    ["mad","spearman"]; ...
    ['mad';'mad']; ...
    1; ...
    true; ...
    {'mad'}; ...
    struct('Metric','mad')};

for q = 1:numel(InvalidMetrics)

    ExpectFailure(Y,InvalidMetrics{q});

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumInvalidRejected = NumInvalidRejected+1;

    NumChecks = NumChecks+1;
end


%% 16.3. Overflow during subtraction

% Both input columns contain finite values, but
% their pairwise differences exceed realmax.

Large = realmax('double');

Current = [ ...
    Large,-Large; ...
    Large,-Large];

assert(all(isfinite(Current(:))));

ExpectFailure(Current,'mad');

NumInvalidAttempted = NumInvalidAttempted+1;

NumInvalidRejected = NumInvalidRejected+1;

NumChecks = NumChecks+2;


%% 16.4. Large finite values with representable MAD

Current = [ ...
    Large/8,-Large/8; ...
    Large/8,-Large/8];

Expected = [ ...
          0,Large/4; ...
    Large/4,      0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);


%% 16.5. Large single values promoted before subtraction

LargeSingle = realmax('single');

Current = [ ...
    LargeSingle,-LargeSingle; ...
    LargeSingle,-LargeSingle];

ExpectedValue = 2*double(LargeSingle);

Expected = [ ...
                0,ExpectedValue; ...
    ExpectedValue,            0];

Actual = GSPTB_ComputeCurveDissimilarity( ...
    Current,'mad');

[n,e] = CompareNumeric(Actual,Expected,0);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

assert(NumInvalidAttempted == NumInvalidRejected);

NumChecks = NumChecks+1;

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

fprintf('Numerical overflow detection verified.\n');

fprintf('Double promotion before subtraction verified.\n');

Report = RecordPass(Report,14,NumChecks,MaxError);



%% 17. Test 15: Paper 3-sized joint-session matrices

NumChecks = 0;

MaxError = 0;

GridSizes = [40,100,200];

NumConfigurations = 55;

NumSessions = 2;

NumDirections = 2;

NumObservations = NumConfigurations*NumSessions;

for q = 1:numel(GridSizes)

    NumPositions = GridSizes(q);

    X = linspace(2/68,1,NumPositions)';

    Curves = zeros( ...
        NumPositions,NumConfigurations, ...
        NumSessions,NumDirections);


    %% 17.1. Generate synthetic harmonized curves

    for c = 1:NumConfigurations

        for session = 1:NumSessions

            for direction = 1:NumDirections

                Curves(:,c,session,direction) = ...
                    0.002*c+ ...
                    0.015*session- ...
                    0.02*direction+ ...
                    0.03*sin( ...
                    (1+mod(c,6))*pi*X)+ ...
                    0.002*c*X.^2+ ...
                    0.003*randn( ...
                    Stream,NumPositions,1);
            end
        end
    end

    % Include two distinct methodological
    % configurations with identical curves.

    Curves(:,55,:,:) = Curves(:,1,:,:);


    %% 17.2. Joint-session dissimilarity matrices

    for direction = 1:NumDirections

        Current = reshape( ...
            Curves(:,:,:,direction), ...
            NumPositions,NumObservations);

        assert(isequal(size(Current), ...
            [NumPositions,110]));

        NumChecks = NumChecks+1;

        for m = 1:numel(Metrics)

            Metric = Metrics{m};

            CurrentTimer = tic;

            Actual = GSPTB_ComputeCurveDissimilarity( ...
                Current,Metric);

            CurrentTime = toc(CurrentTimer);

            switch Metric

                case 'mad'

                    Expected = IndependentMAD(Current);

                case 'spearman'

                    Expected = IndependentSpearman( ...
                        Current);
            end

            [n,e] = CompareNumeric(Actual,Expected,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            assert(isequal(size(Actual),[110,110]));

            assert(isequal(Actual,Actual'));

            assert(all(diag(Actual) == 0));

            assert(all(Actual(:) >= 0));

            assert(all(isfinite(Actual(:))));

            NumChecks = NumChecks+5;

            % Identical configuration pair in REST1.

            assert(abs(Actual(1,55)) <= Tol);

            % Identical configuration pair in REST2.

            assert(abs(Actual(56,110)) <= Tol);

            NumChecks = NumChecks+2;

            fprintf([ ...
                'Grid %3d | Direction %d | ', ...
                '%8s | Matrix 110 x 110 | ', ...
                '%.4f seconds\n'], ...
                NumPositions,direction, ...
                Metric,CurrentTime);
        end
    end
end

fprintf('\nPaper 3-sized matrices independently verified.\n');

Report = RecordPass(Report,15,NumChecks,MaxError);



%% 18. Final validation summary

TotalExecutionTime = toc(ValidationTimer);

fprintf('\n=============================================\n');

fprintf('Curve dissimilarity validation summary\n');

fprintf('=============================================\n\n');

disp(Report);

fprintf('Mandatory tests passed: %d/%d\n', ...
    nnz(Report.Passed),NumTests);

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Report.Passed & Report.Executed), ...
    nnz(Report.Executed));

fprintf('Skipped tests: %d\n',nnz(~Report.Executed));

fprintf('Total recorded checks: %d\n', ...
    sum(Report.NumChecks));

fprintf('Maximum numerical error: %.12g\n', ...
    max(Report.MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

fprintf('Initial analysis time: %.4f seconds\n', ...
    InitialAnalysisTime);

fprintf('Total execution time: %.4f seconds\n', ...
    TotalExecutionTime);

assert(all(Report.Executed));

assert(all(Report.Passed));

fprintf('\nAll curve dissimilarity validation tests passed.\n');



%% Local functions

function D = IndependentMAD(Y)
% Independently compute pairwise MAD dissimilarities
% using explicit scalar accumulation.

    Y = double(Y);

    [N,C] = size(Y);

    D = zeros(C,C);

    for i = 1:C

        for j = i+1:C

            Total = 0;

            for k = 1:N

                Total = Total+abs(Y(k,i)-Y(k,j));
            end

            D(i,j) = Total/N;

            D(j,i) = D(i,j);
        end
    end
end



function Ranks = IndependentRanks(Y)
% Independently assign average ranks.
%
% For each observation, its average rank equals
% the number of strictly smaller observations plus
% the midpoint of the ranks occupied by its ties.
%
% No sorting or tiedrank implementation is used.

    Y = double(Y(:));

    N = numel(Y);

    Ranks = zeros(N,1);

    for k = 1:N

        NumSmaller = nnz(Y < Y(k));

        NumEqual = nnz(Y == Y(k));

        Ranks(k) = NumSmaller+(NumEqual+1)/2;
    end
end



function D = IndependentSpearman(Y)
% Independently compute Spearman dissimilarities
% through average-rank assignment and explicit
% Pearson correlation of centered rank vectors.
%
% Does not call corr, corrcoef, tiedrank or pdist.

    Y = double(Y);

    [N,C] = size(Y);

    Ranks = zeros(N,C);

    for c = 1:C

        Ranks(:,c) = IndependentRanks(Y(:,c));
    end

    Centered = Ranks-mean(Ranks,1);

    Norms = sqrt(sum(Centered.^2,1));

    assert(all(Norms > 0), ...
        'Independent Spearman received constant curves.');

    D = zeros(C,C);

    for i = 1:C

        for j = i+1:C

            Numerator = sum( ...
                Centered(:,i).*Centered(:,j));

            Denominator = Norms(i)*Norms(j);

            Rho = Numerator/Denominator;

            D(i,j) = 1-Rho;

            D(j,i) = D(i,j);
        end
    end
end



function D = HistoricalDistance(Y,Method)
% Reproduce the historical local pairwiseDistance
% implementation from Paper3_EmbedPredictionCurves.
%
% Input conversion to double is performed by the
% caller, as in the historical implementation.

    n = size(Y,2);

    D = zeros(n,n);

    if Method == "mad"

        for i = 1:n-1

            D(i,i+1:n) = mean(abs( ...
                Y(:,i)-Y(:,i+1:n)),1);
        end

        D = D+D';

    else

        assert(all(std(Y,0,1) > 0), ...
            'Spearman undefined for constant curves.');

        rho = corr(Y,'Type','Spearman');

        assert(all(isfinite(rho(:))));

        D = max(0,1-rho);

        D = (D+D')/2;
    end

    D(1:n+1:end) = 0;
end



function [NumChecks,MaxError] = CompareNumeric(A,B,Tol)
% Compare numerical dimensions, finite values and
% absolute numerical agreement.

    assert(isequal(size(A),size(B)), ...
        'Numerical comparison dimension mismatch.');

    A = double(A);

    B = double(B);

    assert(all(isfinite(A(:))), ...
        'Nonfinite actual numerical values.');

    assert(all(isfinite(B(:))), ...
        'Nonfinite expected numerical values.');

    Difference = abs(A-B);

    if isempty(Difference)

        MaxError = 0;

    else

        MaxError = max(Difference(:));
    end

    assert(all(Difference(:) <= Tol), ...
        'Maximum numerical error %.16g exceeds %.16g.', ...
        MaxError,Tol);

    NumChecks = numel(A);
end



function ExpectFailure(varargin)
% Require rejection of an invalid function input.
%
% No particular MATLAB exception identifier is
% imposed.

    Rejected = false;

    try

        GSPTB_ComputeCurveDissimilarity(varargin{:});

    catch

        Rejected = true;
    end

    assert(Rejected, ...
        'An invalid curve dissimilarity input was accepted.');
end



function Report = RecordPass( ...
    Report,Test,NumChecks,MaxError)
% Record and display a successfully completed test.

    Report.Executed(Test) = true;

    Report.Passed(Test) = true;

    Report.NumChecks(Test) = NumChecks;

    Report.MaxError(Test) = MaxError;

    fprintf('Test %02d passed: %s\n', ...
        Test,char(Report.Description(Test)));

    fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
        NumChecks,MaxError);
end