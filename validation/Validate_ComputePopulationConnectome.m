%% Validation of GSPTB_ComputePopulationConnectome
%
% Purpose:
%   Verify the four population connectome construction
%   strategies and establish exact equivalence between
%   the Paper 2 and Paper 3 construction frameworks.



%% 1. Initialization

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Data.Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

% Adjust the geometry path if necessary.
GeometryRoot = '/Users/bolton/Desktop/GSP_Paper3';

Loaded = load(fullfile(GeometryRoot,'dist.mat'),'dist');

Data.RegionDistances = Loaded.dist;

Loaded = load(fullfile(GeometryRoot,'hemiid.mat'),'hemiid');

Data.HemiID = Loaded.hemiid(:);

Cfg.Population.NumBins = 20;

dist = Data.RegionDistances;

hemiid = Data.HemiID;

nbins = Cfg.Population.NumBins;



%% Test 1 - Construction without geometrical inputs

idx = 1:20;

for p = 1:2

    A_Short = GSPTB_ComputePopulationConnectome( ...
        Data.Adj,idx,p);

    A_Full = GSPTB_ComputePopulationConnectome( ...
        Data.Adj,idx,p,dist,hemiid,nbins);

    assert(isequal(A_Short,A_Full));

end

disp('Test 1 passed: optional geometrical inputs.');



%% Test 2 - Equivalence between Paper 2 and Paper 3

SampleSizes = [5,10,20,50,100,200,300,500,700,875];

NumRealizations = 5;

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');

ExactMatch = false( ...
    NumRealizations,numel(SampleSizes),4);

MaxAbsDifference = nan(size(ExactMatch));

for r = 1:NumRealizations

    Order = randperm(Data.NumSubjects);

    for n = 1:numel(SampleSizes)

        idx = Order(1:SampleSizes(n));

        % Paper 2 population construction framework.
        A_Paper2 = Paper2PopulationAdjacencyMatrices( ...
            Data,Cfg,idx);

        Reference = {
            A_Paper2.AllEdges.AllValues;
            A_Paper2.AllEdges.NZValues;
            A_Paper2.ConsensusEdges.AllValues;
            A_Paper2.ConsensusEdges.NZValues
            };

        % Paper 3 population construction framework.
        for p = 1:4

            A_Paper3 = GSPTB_ComputePopulationConnectome( ...
                Data.Adj,idx,p,dist,hemiid,nbins);

            ExactMatch(r,n,p) = ...
                isequal(A_Paper3,Reference{p});

            MaxAbsDifference(r,n,p) = ...
                max(abs(A_Paper3-Reference{p}),[],'all');

            assert(ExactMatch(r,n,p));

            assert(isequal(A_Paper3,A_Paper3.'));

            assert(all(isfinite(A_Paper3),'all'));

            assert(all(A_Paper3 >= 0,'all'));

        end
    end

    fprintf('Realization %d/%d completed.\n', ...
        r,NumRealizations);
end

clear RestoreRNG

fprintf('Exact matches: %d/%d\n', ...
    nnz(ExactMatch),numel(ExactMatch));

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all'));

disp('Test 2 passed: Paper 2 and Paper 3 equivalence.');



%% Test 3 - Topology and weighting separation

idx = 1:100;

A1 = GSPTB_ComputePopulationConnectome( ...
    Data.Adj,idx,1);

A2 = GSPTB_ComputePopulationConnectome( ...
    Data.Adj,idx,2);

A3 = GSPTB_ComputePopulationConnectome( ...
    Data.Adj,idx,3,dist,hemiid,nbins);

A4 = GSPTB_ComputePopulationConnectome( ...
    Data.Adj,idx,4,dist,hemiid,nbins);

% Identical topology across weighting strategies.
assert(isequal(A1 > 0,A2 > 0));

assert(isequal(A3 > 0,A4 > 0));

% Consensus topology is a subset of the union topology.
assert(~any((A3 > 0) & (A1 == 0),'all'));

assert(~any((A4 > 0) & (A2 == 0),'all'));

% Retained connections have identical weights across
% topology strategies.
assert(isequal(A3(A3 > 0),A1(A3 > 0)));

assert(isequal(A4(A4 > 0),A2(A4 > 0)));

% Nonzero-weight averaging cannot reduce edge weights,
% apart from floating-point rounding.
Tolerance = 10*eps(max(abs(A1),[],'all'));

assert(all(A2 >= A1-Tolerance,'all'));

assert(all(A4 >= A3-Tolerance,'all'));

disp('Test 3 passed: topology and weighting separation.');



%% Test 4 - Diagonal entry treatment

A_Selected = cat(3,Data.Adj{idx});

ExpectedDiagonal = diag(mean(A_Selected,3));

assert(isequal(diag(A1),ExpectedDiagonal));

assert(isequal(diag(A2), ...
    diag(GSPTB_ComputePopulationAverageNonZero( ...
        Data.Adj,idx))));

assert(all(diag(A3) == 0));

assert(all(diag(A4) == 0));

clear A_Selected

disp('Test 4 passed: diagonal entry treatment.');



%% Test 5 - Invalid construction methods

InvalidMethods = {
    0;
    5;
    -1;
    1.5;
    NaN;
    Inf;
    [];
    [1,2];
    'InvalidMethod'
    };

for k = 1:numel(InvalidMethods)

    ErrorDetected = false;

    try

        GSPTB_ComputePopulationConnectome( ...
            Data.Adj,idx,InvalidMethods{k}, ...
            dist,hemiid,nbins);

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected);
end

disp('Test 5 passed: invalid construction methods detected.');



%% Test 6 - Missing geometrical inputs

for p = 3:4

    ErrorDetected = false;

    try

        GSPTB_ComputePopulationConnectome( ...
            Data.Adj,idx,p);

    catch ME

        ErrorDetected = contains(ME.message, ...
            'Consensus-based construction requires');
    end

    assert(ErrorDetected);
end

disp('Test 6 passed: missing geometrical inputs detected.');



%% Final summary

disp('All population connectome construction tests passed.');



%% Paper 2 implementation

function [A_Pop] = Paper2PopulationAdjacencyMatrices(Data,Cfg,id)

    % Computes the two population weight estimates
    A_All_All = GSPTB_ComputePopulationAverage(Data.Adj,id);
    A_All_NZ = GSPTB_ComputePopulationAverageNonZero(Data.Adj,id);

    % Computes the consensus mask and corresponding
    % consensus-edge population matrices
    G = GSPTB_ComputePopulationConsensusMask(Data.Adj,...
        id,Data.RegionDistances,Data.HemiID,Cfg.Population.NumBins);

    A_Cons_All = G.*A_All_All;
    A_Cons_NZ = G.*A_All_NZ;

    % Creates a structure to return that contains all the subcases
    A_Pop.AllEdges.AllValues = A_All_All;
    A_Pop.AllEdges.NZValues = A_All_NZ;

    A_Pop.ConsensusEdges.AllValues = A_Cons_All;
    A_Pop.ConsensusEdges.NZValues = A_Cons_NZ;
end
