%% Validation of GSPTB_ComputeAffinityMatrix
%
% Purpose:
%   Validate affinity kernel computation against independent
%   numerical implementations, characterize edge cases and
%   establish exact equivalence with the original function.



%% 1. Initialization

Kernels = {'gaussian','cosine','pearson','spearman'};

Tolerance = 1e-12;

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');



%% Test 1 - Independent numerical references

A = [
    0 2 1 0 3;
    2 0 4 1 0;
    1 4 0 2 1;
    0 1 2 0 3;
    3 0 1 3 0
    ];

n = size(A,1);

UpperTriangle = triu(true(n),1);

% Gaussian reference using explicit pairwise distances.
D = squareform(pdist(A,'euclidean'));

PositiveDistances = D(UpperTriangle & D > 0);

MedianDistance = median(PositiveDistances);

W_Reference = exp(-D.^2/(2*MedianDistance^2));

W_Reference(1:n+1:end) = 0;

[W,Info] = GSPTB_ComputeAffinityMatrix(A,'gaussian');

assert(max(abs(W-W_Reference),[],'all') < Tolerance);

assert(abs(Info.MedianDistance-MedianDistance) < Tolerance);

assert(abs(Info.Bandwidth-MedianDistance) < Tolerance);


% Cosine reference.
W_Reference = 1-squareform(pdist(A,'cosine'));

W_Reference(1:n+1:end) = 0;

W = GSPTB_ComputeAffinityMatrix(A,'cosine');

assert(max(abs(W-W_Reference),[],'all') < Tolerance);


% Pearson and Spearman references.
CorrelationTypes = {'Pearson','Spearman'};

for k = 1:numel(CorrelationTypes)

    C = corr(A.','Type',CorrelationTypes{k});

    ExpectedNegativeFraction = ...
        nnz(C(UpperTriangle) < -1e-12)/nnz(UpperTriangle);

    W_Reference = max(C,0);

    W_Reference(1:n+1:end) = 0;

    [W,Info] = GSPTB_ComputeAffinityMatrix( ...
        A,lower(CorrelationTypes{k}));

    assert(max(abs(W-W_Reference),[],'all') < Tolerance);

    assert(Info.NegativeFraction == ExpectedNegativeFraction);
end

disp('Test 1 passed: independent numerical references.');



%% Test 2 - Output properties and kernel aliases

for k = 1:numel(Kernels)

    [W,Info] = GSPTB_ComputeAffinityMatrix(A,Kernels{k});

    assert(isequal(size(W),size(A)));

    assert(isa(W,'double'));

    assert(isreal(W));

    assert(isequal(W,W.'));

    assert(all(diag(W) == 0));

    assert(all(isfinite(W),'all'));

    assert(all(W >= 0,'all'));

    assert(all(W <= 1+Tolerance,'all'));

    assert(strcmp(Info.Kernel,Kernels{k}));

    if strcmp(Kernels{k},'gaussian')

        assert(isfinite(Info.Bandwidth));

        assert(isfinite(Info.MedianDistance));

        assert(isnan(Info.NegativeFraction));

    else

        assert(isnan(Info.Bandwidth));

        assert(isnan(Info.MedianDistance));
    end
end

W1 = GSPTB_ComputeAffinityMatrix(A,'pearson');

W2 = GSPTB_ComputeAffinityMatrix(A,'correlation');

assert(isequal(W1,W2));

W3 = GSPTB_ComputeAffinityMatrix(A,'PEARSON');

assert(isequal(W1,W3));

disp('Test 2 passed: output properties and kernel aliases.');



%% Test 3 - Diagonal and global scaling invariance

A_Diagonal = A+diag([10,20,30,40,50]);

ScalingFactors = [0.01,0.1,10,100];

for k = 1:numel(Kernels)

    W = GSPTB_ComputeAffinityMatrix(A,Kernels{k});

    W_Diagonal = GSPTB_ComputeAffinityMatrix( ...
        A_Diagonal,Kernels{k});

    assert(isequal(W,W_Diagonal));

    for p = 1:numel(ScalingFactors)

        W_Scaled = GSPTB_ComputeAffinityMatrix( ...
            ScalingFactors(p)*A,Kernels{k});

        assert(max(abs(W-W_Scaled),[],'all') < Tolerance);
    end
end

disp('Test 3 passed: diagonal and scaling invariance.');



%% Test 4 - Zero-norm and identical profiles

% Regions 1 and 2 have identical connectivity profiles.
% Region 4 has an entirely zero connectivity profile.
A_Special = [
    0 0 2 0;
    0 0 2 0;
    2 2 0 0;
    0 0 0 0
    ];

for k = 1:numel(Kernels)

    W = GSPTB_ComputeAffinityMatrix(A_Special,Kernels{k});

    % Identical nonzero profiles have unit similarity.
    assert(abs(W(1,2)-1) < Tolerance);

    if strcmp(Kernels{k},'gaussian')

        % Gaussian similarity is positive for the zero profile.
        assert(all(W(4,1:3) > 0));

    else

        % Undefined cosine/correlation similarities are zero.
        assert(all(W(4,:) == 0));

        assert(all(W(:,4) == 0));
    end
end

% Entirely zero structural adjacency matrix.
A_Zero = zeros(5);

for k = 2:numel(Kernels)

    W = GSPTB_ComputeAffinityMatrix(A_Zero,Kernels{k});

    assert(isequal(W,zeros(5)));
end

% Gaussian bandwidth must be undefined.
ErrorDetected = false;

try

    GSPTB_ComputeAffinityMatrix(A_Zero,'gaussian');

catch ME

    ErrorDetected = contains(ME.message, ...
        'Gaussian bandwidth is undefined');
end

assert(ErrorDetected);

disp('Test 4 passed: zero-norm and identical profiles.');



%% Test 5 - Gaussian bandwidth multiplier

Parameters = [0.5,1,2,4];

MeanAffinity = nan(size(Parameters));

for p = 1:numel(Parameters)

    [W,Info] = GSPTB_ComputeAffinityMatrix( ...
        A,'gaussian',Parameters(p));

    assert(abs(Info.Bandwidth- ...
        Parameters(p)*MedianDistance) < Tolerance);

    MeanAffinity(p) = mean(W(UpperTriangle));
end

% Larger bandwidths yield larger mean affinities.
assert(all(diff(MeanAffinity) > 0));

% Default and explicit unit bandwidth multipliers.
[W1,Info1] = GSPTB_ComputeAffinityMatrix(A,'gaussian');

[W2,Info2] = GSPTB_ComputeAffinityMatrix(A,'gaussian',1);

assert(isequal(W1,W2));

assert(isequaln(Info1,Info2));

disp('Test 5 passed: Gaussian bandwidth multiplier.');



%% Test 6 - Numerical symmetry tolerance

A_NearSymmetric = A;

A_NearSymmetric(1,2) = A_NearSymmetric(1,2)+1e-12;

A_Symmetric = (A_NearSymmetric+A_NearSymmetric.')/2;

for k = 1:numel(Kernels)

    W1 = GSPTB_ComputeAffinityMatrix( ...
        A_NearSymmetric,Kernels{k});

    W2 = GSPTB_ComputeAffinityMatrix( ...
        A_Symmetric,Kernels{k});

    assert(isequal(W1,W2));
end

disp('Test 6 passed: numerical symmetry tolerance.');



%% Test 7 - Gaussian cancellation characterization
%
% Characterizes the numerical behavior of the squared-distance
% identity for repeated noninteger connectivity profiles.
% This test is diagnostic rather than a strict assertion.

NumTrials = 100;

IdenticalProfileDistance = nan(NumTrials,1);

for t = 1:NumTrials

    Profile = rand(1,214);

    A_Repeated = zeros(216);

    A_Repeated(1,3:end) = Profile;

    A_Repeated(2,3:end) = Profile;

    A_Repeated(3:end,1) = Profile.';

    A_Repeated(3:end,2) = Profile.';

    squaredNorm = sum(A_Repeated.^2,2);

    D2 = max(0,squaredNorm+squaredNorm.'- ...
        2*(A_Repeated*A_Repeated.'));

    IdenticalProfileDistance(t) = sqrt(D2(1,2));
end

fprintf('\nGaussian cancellation characterization:\n');

fprintf('Nonzero distances between identical profiles: %d/%d\n', ...
    nnz(IdenticalProfileDistance > 0),NumTrials);

fprintf('Maximum spurious distance: %.16g\n', ...
    max(IdenticalProfileDistance));

disp('Test 7 completed: Gaussian cancellation characterization.');



%% Test 8 - Invalid inputs

A_Asymmetric = A;

A_Asymmetric(1,2) = 10;

A_Negative = A;

A_Negative(1,2) = -1;

A_Nonfinite = A;

A_Nonfinite(1,2) = NaN;

InvalidCalls = {
    @() GSPTB_ComputeAffinityMatrix(A);
    @() GSPTB_ComputeAffinityMatrix(A,'unknown');
    @() GSPTB_ComputeAffinityMatrix(A,'');
    @() GSPTB_ComputeAffinityMatrix(A,'gaussian',0);
    @() GSPTB_ComputeAffinityMatrix(A,'gaussian',-1);
    @() GSPTB_ComputeAffinityMatrix(A,'gaussian',Inf);
    @() GSPTB_ComputeAffinityMatrix(A,'gaussian',[1,2]);
    @() GSPTB_ComputeAffinityMatrix(A,'cosine',1);
    @() GSPTB_ComputeAffinityMatrix(A,'pearson',1);
    @() GSPTB_ComputeAffinityMatrix(A,'spearman',1);
    @() GSPTB_ComputeAffinityMatrix(A_Asymmetric,'cosine');
    @() GSPTB_ComputeAffinityMatrix(A_Negative,'cosine');
    @() GSPTB_ComputeAffinityMatrix(A_Nonfinite,'cosine');
    @() GSPTB_ComputeAffinityMatrix(ones(3,4),'cosine');
    @() GSPTB_ComputeAffinityMatrix(1,'cosine')
    };

for k = 1:numel(InvalidCalls)

    ErrorDetected = false;

    try

        InvalidCalls{k}();

    catch

        ErrorDetected = true;

    end

    assert(ErrorDetected, ...
        'Invalid input test %d failed.',k);
end

fprintf('Test 8 passed: %d invalid inputs rejected.\n', ...
    numel(InvalidCalls));



%% Test 9 - Empirical equivalence across the HCP cohort

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

NumSubjects = numel(Adj);

NumKernels = numel(Kernels);

ExactMatch = false(NumSubjects,NumKernels);

ExactInfoMatch = false(NumSubjects,NumKernels);

MaxAbsDifference = nan(NumSubjects,NumKernels);

PositiveDensity = nan(NumSubjects,NumKernels);

NegativeFraction = nan(NumSubjects,NumKernels);

Bandwidth = nan(NumSubjects,NumKernels);

for s = 1:NumSubjects

    A_Subject = Adj{s};

    R = size(A_Subject,1);

    UpperTriangle_Subject = triu(true(R),1);

    for k = 1:NumKernels

        [W_Original,Info_Original] = ...
            GSPTB_ComputeAffinityMatrix_Original( ...
                A_Subject,Kernels{k});

        [W_Revised,Info_Revised] = ...
            GSPTB_ComputeAffinityMatrix( ...
                A_Subject,Kernels{k});

        ExactMatch(s,k) = ...
            isequal(W_Original,W_Revised);

        ExactInfoMatch(s,k) = ...
            isequaln(Info_Original,Info_Revised);

        MaxAbsDifference(s,k) = ...
            max(abs(W_Original-W_Revised),[],'all');

        assert(ExactMatch(s,k));

        assert(ExactInfoMatch(s,k));

        assert(isequal(W_Revised,W_Revised.'));

        assert(all(diag(W_Revised) == 0));

        assert(all(isfinite(W_Revised),'all'));

        assert(all(W_Revised >= 0,'all'));

        assert(all(W_Revised <= 1+Tolerance,'all'));

        PositiveDensity(s,k) = ...
            nnz(W_Revised(UpperTriangle_Subject) > 0)/ ...
            nnz(UpperTriangle_Subject);

        NegativeFraction(s,k) = ...
            Info_Revised.NegativeFraction;

        Bandwidth(s,k) = Info_Revised.Bandwidth;
    end

    if mod(s,50) == 0 || s == NumSubjects

        fprintf('Participant %d/%d completed.\n', ...
            s,NumSubjects);
    end
end

fprintf('\nExact affinity matches: %d/%d\n', ...
    nnz(ExactMatch),numel(ExactMatch));

fprintf('Exact diagnostic matches: %d/%d\n', ...
    nnz(ExactInfoMatch),numel(ExactInfoMatch));

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all'));

disp('Test 9 passed: empirical equivalence.');



%% 10. Empirical affinity characterization

Summary = table( ...
    string(Kernels(:)), ...
    min(PositiveDensity,[],1).', ...
    median(PositiveDensity,1).', ...
    mean(PositiveDensity,1).', ...
    max(PositiveDensity,[],1).', ...
    mean(NegativeFraction,1,'omitnan').', ...
    'VariableNames',{ ...
        'Kernel', ...
        'MinDensity', ...
        'MedianDensity', ...
        'MeanDensity', ...
        'MaxDensity', ...
        'MeanNegativeFraction'});

disp(Summary);

fprintf('\nGaussian bandwidth across participants:\n');

fprintf('Minimum: %.8g\n',min(Bandwidth(:,1)));

fprintf('Median: %.8g\n',median(Bandwidth(:,1)));

fprintf('Maximum: %.8g\n',max(Bandwidth(:,1)));

clear RestoreRNG

disp('All affinity matrix validation tests passed.');
