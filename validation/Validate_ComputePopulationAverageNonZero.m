%% Validation of GSPTB_ComputePopulationAverageNonZero
%
% Purpose:
%   Verify nonzero-weight population averaging, participant
%   selection, preservation of numerical precision and exact
%   equivalence with the original implementation.



%% Test 1 - Analytical population average

A = {
    [2,4,0;4,0,0;0,0,6];
    [0,0,2;0,4,0;2,0,0];
    [4,2,4;2,2,0;4,0,0]
    };

Expected = [3,3,3;3,3,0;3,0,6];

A_Pop = GSPTB_ComputePopulationAverageNonZero(A,1:3);

assert(isequal(A_Pop,Expected));

% Verify preservation of the union of individual supports.
ExpectedSupport = any(cat(3,A{:}) > 0,3);

assert(isequal(A_Pop > 0,ExpectedSupport));

% Verify that entries absent in all participants remain zero.
assert(all(A_Pop(~ExpectedSupport) == 0));

% Verify that an entirely absent connectome remains zero.
A_Zero = {zeros(3);zeros(3)};

A_Pop = GSPTB_ComputePopulationAverageNonZero(A_Zero,1:2);

assert(isequal(A_Pop,zeros(3)));

disp('Test 1 passed: analytical nonzero-weight average.');



%% Test 2 - Participant selection

idx = [3,1];

Expected = [3,3,4;3,2,0;4,0,6];

A_Pop = GSPTB_ComputePopulationAverageNonZero(A,idx);

assert(isequal(A_Pop,Expected));

% Verify equivalence for a single participant.
A_Pop = GSPTB_ComputePopulationAverageNonZero(A,2);

assert(isequal(A_Pop,A{2}));

% Verify compatibility with row and column index vectors.
A_Row = GSPTB_ComputePopulationAverageNonZero(A,[3,1]);

A_Column = GSPTB_ComputePopulationAverageNonZero(A,[3;1]);

assert(isequal(A_Row,A_Column));

disp('Test 2 passed: participant selection.');



%% Test 3 - Numerical precision

A_Single = cellfun(@single,A,'UniformOutput',false);

A_Pop = GSPTB_ComputePopulationAverageNonZero( ...
    A_Single,1:3);

assert(isa(A_Pop,'single'));

assert(isequal(A_Pop,single([3,3,3;3,3,0;3,0,6])));

A_Pop = GSPTB_ComputePopulationAverageNonZero(A,1:3);

assert(isa(A_Pop,'double'));

disp('Test 3 passed: numerical precision preserved.');



%% Test 4 - Relationship between averaging strategies

A_All = GSPTB_ComputePopulationAverage(A,1:3);

A_NonZero = GSPTB_ComputePopulationAverageNonZero(A,1:3);

Prevalence = mean(cat(3,A{:}) > 0,3);

% Both averaging strategies must yield identical support.
assert(isequal(A_All > 0,A_NonZero > 0));

% AllValues = Prevalence .* NonZeroValues.
Difference = A_All - Prevalence .* A_NonZero;

assert(max(abs(Difference),[],'all') < 1e-14);

% Nonzero-weight averaging cannot reduce edge weights.
assert(all(A_NonZero >= A_All,'all'));

disp('Test 4 passed: relationship between averaging strategies.');



%% Test 5 - Exact equivalence on HCP structural data

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

SampleSizes = [1,5,10,20,50,100,200,300,500,700,875];

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');

NumRealizations = 5;

MaxAbsDifference = zeros( ...
    NumRealizations,numel(SampleSizes));

MaxRelationshipError = zeros( ...
    NumRealizations,numel(SampleSizes));

for r = 1:NumRealizations

    Order = randperm(Data.NumSubjects);

    for n = 1:numel(SampleSizes)

        idx = Order(1:SampleSizes(n));

        % Exact equivalence with the original implementation.
        A_Original = OriginalPopulationAverageNonZero( ...
            Adj,idx);

        A_Revised = GSPTB_ComputePopulationAverageNonZero( ...
            Adj,idx);

        assert(isequal(A_Original,A_Revised));

        assert(isequal(A_Revised,A_Revised.'));

        assert(all(isfinite(A_Revised),'all'));

        assert(all(A_Revised >= 0,'all'));

        MaxAbsDifference(r,n) = ...
            max(abs(A_Original-A_Revised),[],'all');

        % Relationship with conventional population averaging.
        A_All = GSPTB_ComputePopulationAverage(Adj,idx);

        Prevalence = mean(cat(3,Adj{idx}) > 0,3);

        assert(isequal(A_All > 0,A_Revised > 0));

        Difference = A_All - Prevalence .* A_Revised;

        MaxRelationshipError(r,n) = ...
            max(abs(Difference),[],'all');

        % Allow for floating-point rounding.
        Tolerance = 10*eps(max(abs(A_All),[],'all'));

        assert(MaxRelationshipError(r,n) <= Tolerance);

        assert(all(A_Revised >= A_All-Tolerance,'all'));
    end
end

clear RestoreRNG

fprintf('Number of comparisons: %d\n', ...
    numel(MaxAbsDifference));

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all'));

fprintf('Maximum averaging relationship error: %.16g\n', ...
    max(MaxRelationshipError,[],'all'));

disp('Test 5 passed: exact equivalence on HCP data.');



%% Test 6 - Invalid participant selections

InvalidSelections = {
    [];
    0;
    -1;
    1.5;
    NaN;
    Inf;
    4;
    [1,1,2]
    };

for k = 1:numel(InvalidSelections)

    ErrorDetected = false;

    try

        GSPTB_ComputePopulationAverageNonZero( ...
            A,InvalidSelections{k});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected);
end

disp('Test 6 passed: invalid selections detected.');



%% Test 7 - Invalid adjacency weights

InvalidWeights = [-1,NaN,Inf,1i];

for k = 1:numel(InvalidWeights)

    A_Invalid = A;

    A_Invalid{1}(1,1) = InvalidWeights(k);

    ErrorDetected = false;

    try

        GSPTB_ComputePopulationAverageNonZero( ...
            A_Invalid,1:3);

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected);
end

disp('Test 7 passed: invalid adjacency weights detected.');



%% Final summary

disp('All nonzero-weight population averaging tests passed.');



%% Original implementation

function [A_Pop] = OriginalPopulationAverageNonZero(A,idx)

    if isempty(idx)
        error('Vector idx should not be empty!');
    end

    A_Selected = cat(3,A{idx});

    C = sum(A_Selected > 0,3);

    A_Pop = sum(A_Selected,3)./C;

    A_Pop(C == 0) = 0;
end
