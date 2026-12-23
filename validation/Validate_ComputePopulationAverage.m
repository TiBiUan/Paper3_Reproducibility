%% Validation of GSPTB_ComputePopulationAverage
%
% Purpose:
%   Verify population averaging, participant selection,
%   preservation of numerical precision and exact equivalence
%   with the original implementation.



%% Test 1 - Analytical population average

A = {
    [2,4,0;4,0,0;0,0,6];
    [0,0,2;0,4,0;2,0,0];
    [4,2,4;2,2,0;4,0,0]
    };

Expected = [2,2,2;2,2,0;2,0,2];

A_Pop = GSPTB_ComputePopulationAverage(A,1:3);

assert(isequal(A_Pop,Expected));

% Verify preservation of the union of individual supports.
ExpectedSupport = any(cat(3,A{:}) > 0,3);

assert(isequal(A_Pop > 0,ExpectedSupport));

disp('Test 1 passed: analytical population average.');



%% Test 2 - Participant selection

idx = [3,1];

Expected = (A{3} + A{1})/2;

A_Pop = GSPTB_ComputePopulationAverage(A,idx);

assert(isequal(A_Pop,Expected));

% Verify equivalence for a single participant.
A_Pop = GSPTB_ComputePopulationAverage(A,2);

assert(isequal(A_Pop,A{2}));

% Verify compatibility with row and column index vectors.
A_Row = GSPTB_ComputePopulationAverage(A,[3,1]);

A_Column = GSPTB_ComputePopulationAverage(A,[3;1]);

assert(isequal(A_Row,A_Column));

disp('Test 2 passed: participant selection.');



%% Test 3 - Numerical precision

A_Single = cellfun(@single,A,'UniformOutput',false);

A_Pop = GSPTB_ComputePopulationAverage(A_Single,1:3);

assert(isa(A_Pop,'single'));

assert(isequal(A_Pop,single([2,2,2;2,2,0;2,0,2])));

A_Pop = GSPTB_ComputePopulationAverage(A,1:3);

assert(isa(A_Pop,'double'));

disp('Test 3 passed: numerical precision preserved.');



%% Test 4 - Exact equivalence on HCP structural data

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

for r = 1:NumRealizations

    Order = randperm(Data.NumSubjects);

    for n = 1:numel(SampleSizes)

        idx = Order(1:SampleSizes(n));

        A_Original = OriginalPopulationAverage(Adj,idx);

        A_Revised = GSPTB_ComputePopulationAverage(Adj,idx);

        assert(isequal(A_Original,A_Revised));

        assert(isequal(A_Revised,A_Revised.'));

        MaxAbsDifference(r,n) = ...
            max(abs(A_Original-A_Revised),[],'all');
    end
end

clear RestoreRNG

fprintf('Number of comparisons: %d\n', ...
    numel(MaxAbsDifference));

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all'));

disp('Test 4 passed: exact equivalence on HCP data.');



%% Test 5 - Invalid participant selections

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

        GSPTB_ComputePopulationAverage( ...
            A,InvalidSelections{k});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected);
end

disp('Test 5 passed: invalid selections detected.');



%% Final summary

disp('All population averaging tests passed.');



%% Original implementation

function [A_Pop] = OriginalPopulationAverage(A,idx)

    if isempty(idx)
        error('Vector idx should not be empty!');
    end

    A_Selected = cat(3,A{idx});

    A_Pop = mean(A_Selected,3);
end
