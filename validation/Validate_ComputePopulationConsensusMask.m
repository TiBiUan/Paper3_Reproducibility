%% Validation of GSPTB_ComputePopulationConsensusMask
%
% Purpose:
%   Verify distance-dependent consensus mask construction,
%   participant selection, topological properties and exact
%   equivalence with the original implementation.



%% Test 1 - Synthetic consensus topology

A = {
    [1,1,1,0;1,1,0,0;1,0,1,1;0,0,1,1];
    [1,1,1,0;1,1,0,1;1,0,1,0;0,1,0,1];
    [1,1,1,0;1,1,0,0;1,0,1,1;0,0,1,1]
    };

dist = [
    0,1,3,4;
    1,0,4,3;
    3,4,0,1;
    4,3,1,0
    ];

hemiid = [1;1;2;2];

nbins = 2;

G = GSPTB_ComputePopulationConsensusMask( ...
    A,1:3,dist,hemiid,nbins);

Expected = [
    0,1,1,0;
    1,0,0,0;
    1,0,0,1;
    0,0,1,0
    ];

assert(isequal(G,Expected));

assert(isequal(G,G.'));

assert(all(diag(G) == 0));

assert(all(G(:) == 0 | G(:) == 1));

disp('Test 1 passed: synthetic consensus topology.');



%% Test 2 - Participant selection

idx = [3,1];

G_Selected = GSPTB_ComputePopulationConsensusMask( ...
    A,idx,dist,hemiid,nbins);

G_Subset = GSPTB_ComputePopulationConsensusMask( ...
    A(idx),1:2,dist,hemiid,nbins);

assert(isequal(G_Selected,G_Subset));

% Row and column hemisphere labels must be equivalent.
G_Row = GSPTB_ComputePopulationConsensusMask( ...
    A,idx,dist,hemiid.',nbins);

assert(isequal(G_Selected,G_Row));

disp('Test 2 passed: participant and hemisphere selection.');



%% Test 3 - Independence from positive edge magnitudes

A_Rescaled = A;

for s = 1:numel(A)

    A_Rescaled{s} = A{s} * (s+1);

end

G_Rescaled = GSPTB_ComputePopulationConsensusMask( ...
    A_Rescaled,1:3,dist,hemiid,nbins);

assert(isequal(G,G_Rescaled));

disp('Test 3 passed: independence from edge magnitudes.');



%% Test 4 - Load HCP structural and geometrical data

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

% Use the original geometry files employed in Layer 3.
GeometryRoot = '/Users/bolton/Desktop/GSP_Paper3';

Loaded = load(fullfile(GeometryRoot,'dist.mat'),'dist');

dist = Loaded.dist;

Loaded = load(fullfile(GeometryRoot,'hemiid.mat'),'hemiid');

hemiid = Loaded.hemiid(:);

nbins = 20;

fprintf('Distance matrix dimensions: %d x %d\n',size(dist));

fprintf('Maximum distance asymmetry: %.16g\n', ...
    max(abs(dist-dist.'),[],'all'));

fprintf('Maximum absolute diagonal distance: %.16g\n', ...
    max(abs(diag(dist))));

OffDiagonal = ~eye(Data.NumRegions);

fprintf('Minimum interregional distance: %.16g\n', ...
    min(dist(OffDiagonal)));

fprintf('Left hemisphere regions: %d\n',nnz(hemiid == 1));

fprintf('Right hemisphere regions: %d\n',nnz(hemiid == 2));

disp('Test 4 completed: geometry characterization.');



%% Test 5 - Exact equivalence on HCP structural data

SampleSizes = [5,10,20,50,100,200,300,500,700,875];

NumRealizations = 5;

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');

ExactMatch = false(NumRealizations,numel(SampleSizes));

DensityIndividual = zeros(size(ExactMatch));

DensityConsensus = zeros(size(ExactMatch));

DensityErrorInter = zeros(size(ExactMatch));

DensityErrorIntra = zeros(size(ExactMatch));

UpperTriangle = triu(true(Data.NumRegions),1);

InterMask = UpperTriangle & (hemiid ~= hemiid.');

IntraMask = UpperTriangle & (hemiid == hemiid.');

for r = 1:NumRealizations

    Order = randperm(Data.NumSubjects);

    for n = 1:numel(SampleSizes)

        idx = Order(1:SampleSizes(n));

        G_Original = OriginalConsensusMask( ...
            Adj,idx,dist,hemiid,nbins);

        G_Revised = GSPTB_ComputePopulationConsensusMask( ...
            Adj,idx,dist,hemiid,nbins);

        ExactMatch(r,n) = isequal(G_Original,G_Revised);

        assert(ExactMatch(r,n));

        % Verify topological properties.
        assert(isequal(G_Revised,G_Revised.'));

        assert(all(diag(G_Revised) == 0));

        assert(all(G_Revised(:) == 0 | G_Revised(:) == 1));

        A_Selected = cat(3,Adj{idx});

        Support = any(A_Selected > 0,3);

        assert(~any(logical(G_Revised) & ~Support,'all'));

        % Connection prevalence.
        Prevalence = mean(A_Selected > 0,3);

        % Overall off-diagonal density.
        DensityIndividual(r,n) = ...
            mean(Prevalence(UpperTriangle));

        DensityConsensus(r,n) = ...
            mean(G_Revised(UpperTriangle));

        % Hemisphere-specific density differences.
        DensityErrorInter(r,n) = ...
            mean(G_Revised(InterMask)) - ...
            mean(Prevalence(InterMask));

        DensityErrorIntra(r,n) = ...
            mean(G_Revised(IntraMask)) - ...
            mean(Prevalence(IntraMask));

        clear A_Selected
    end

    fprintf('Realization %d/%d completed.\n', ...
        r,NumRealizations);
end

clear RestoreRNG

assert(all(ExactMatch,'all'));

fprintf('Exact matches: %d/%d\n', ...
    nnz(ExactMatch),numel(ExactMatch));

disp('Test 5 passed: exact equivalence on HCP data.');



%% Test 6 - Consensus density characterization

DensityDifference = DensityConsensus-DensityIndividual;

Summary = table( ...
    SampleSizes(:), ...
    mean(DensityIndividual,1).', ...
    mean(DensityConsensus,1).', ...
    mean(DensityDifference,1).', ...
    max(abs(DensityDifference),[],1).', ...
    'VariableNames',{ ...
        'SampleSize', ...
        'MeanIndividualDensity', ...
        'MeanConsensusDensity', ...
        'MeanDensityDifference', ...
        'MaxAbsDensityDifference'});

disp(Summary);

fprintf('Maximum absolute overall density difference: %.8f\n', ...
    max(abs(DensityDifference),[],'all'));

fprintf('Maximum absolute interhemispheric density difference: %.8f\n', ...
    max(abs(DensityErrorInter),[],'all'));

fprintf('Maximum absolute intrahemispheric density difference: %.8f\n', ...
    max(abs(DensityErrorIntra),[],'all'));

% Rounding is performed independently for each distance bin
% and hemisphere category. Each rounding operation can
% introduce at most half an edge of discrepancy.

MaxEdgeError = nbins/2;

Tolerance = 1e-12;

assert(all(abs(DensityErrorInter)*nnz(InterMask) ...
    <= MaxEdgeError+Tolerance,'all'));

assert(all(abs(DensityErrorIntra)*nnz(IntraMask) ...
    <= MaxEdgeError+Tolerance,'all'));

assert(all(abs(DensityDifference)*nnz(UpperTriangle) ...
    <= 2*MaxEdgeError+Tolerance,'all'));

disp('Test 6 passed: consensus density preservation.');



%% Final summary

disp('All consensus mask validation tests passed.');



%% Original implementation

function [G] = OriginalConsensusMask(A,idx,dist,hemiid,nbins)

    if isempty(idx)
        error('Vector idx should not be empty!');
    end

    A_Selected = cat(3,A{idx});

    G = fcn_group_bins(A_Selected,dist,hemiid,nbins);
end
