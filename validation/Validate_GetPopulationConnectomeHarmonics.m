%% Validation of GSPTB_GetPopulationConnectomeHarmonics
%
% Purpose:
%   Validate the integration of normalized Laplacian
%   construction and harmonic decomposition within the
%   population harmonic representation wrapper.
%
%   Verify exact equivalence with the original wrapper
%   across all archived outer training partitions and
%   four population connectome construction methods.
%
%   Additionally, verify that changes to held-out
%   structural connectomes do not affect population
%   representations constructed from training subjects.



%% 1. Initialization

Tolerance = 1e-12;

SpectralTolerance = 1e-10;

PopulationMethods = 1:4;

PopulationNames = {
    'AllEdges_AllValues'
    'AllEdges_NonZeroValues'
    'ConsensusEdges_AllValues'
    'ConsensusEdges_NonZeroValues'
    };

NumMethods = numel(PopulationMethods);

ExpectedFields = {
    'L'
    'U'
    'Lambda'
    };



%% Test 1 - Analytical population connectome

A = [
    0 2 0;
    2 0 2;
    0 2 0
    ];

H = GSPTB_GetPopulationConnectomeHarmonics(A);

% Verify output structure.
assert(isequal(fieldnames(H),ExpectedFields));

assert(isequal(size(H.L),[3,3]));

assert(isequal(size(H.U),[3,3]));

assert(isequal(size(H.Lambda),[3,1]));

% Expected normalized Laplacian.
ExpectedLaplacian = [
    1          -1/sqrt(2)  0;
    -1/sqrt(2)  1         -1/sqrt(2);
    0          -1/sqrt(2)  1
    ];

assert(max(abs(H.L-ExpectedLaplacian),[],'all') ...
    < Tolerance);

% Expected eigenvalues.
ExpectedEigenvalues = [0;1;2];

assert(max(abs(H.Lambda-ExpectedEigenvalues)) ...
    < Tolerance);

CheckRepresentation(A,H,SpectralTolerance);

disp('Test 1 passed: analytical population connectome.');



%% Test 2 - Direct computational equivalence

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

Precisions = {'single','double'};

for p = 1:numel(Precisions)

    A_Current = cast(A,Precisions{p});

    % Wrapper.
    H = GSPTB_GetPopulationConnectomeHarmonics(A_Current);

    % Direct computation.
    L = GSPTB_ComputeNormalizedLaplacian(A_Current);

    [U,Lambda] = GSPTB_ComputeSortedHarmonics(L);

    assert(isequal(H.L,L));

    assert(isequal(H.U,U));

    assert(isequal(H.Lambda,Lambda));

    % Compare with the archived wrapper.
    H_Original = ...
        GSPTB_GetPopulationConnectomeHarmonics_Original( ...
            A_Current);

    assert(isequal(H,H_Original));

    assert(isequal(fieldnames(H),fieldnames(H_Original)));

    assert(strcmp(class(H.L),class(H_Original.L)));

    assert(strcmp(class(H.U),class(H_Original.U)));

    assert(strcmp(class(H.Lambda), ...
        class(H_Original.Lambda)));

    CurrentTolerance = ...
        100*size(A_Current,1)*eps(Precisions{p});

    CheckRepresentation(A_Current,H,CurrentTolerance);
end

disp('Test 2 passed: direct computational equivalence.');



%% Test 3 - Isolated nodes and degenerate spectra

% One connected pair and one isolated node.
A = [
    0 2 0;
    2 0 0;
    0 0 0
    ];

H = GSPTB_GetPopulationConnectomeHarmonics(A);

assert(all(H.L(3,:) == 0));

assert(all(H.L(:,3) == 0));

assert(max(abs(H.Lambda-[0;0;2])) < Tolerance);

CheckRepresentation(A,H,SpectralTolerance);

% Entirely zero adjacency matrix.
A = zeros(4);

H = GSPTB_GetPopulationConnectomeHarmonics(A);

assert(isequal(H.L,zeros(4)));

assert(isequal(H.Lambda,zeros(4,1)));

CheckRepresentation(A,H,SpectralTolerance);

% Graph containing exclusively self-connections.
A = diag([1,2,3,4]);

H = GSPTB_GetPopulationConnectomeHarmonics(A);

assert(isequal(H.L,zeros(4)));

assert(isequal(H.Lambda,zeros(4,1)));

CheckRepresentation(A,H,SpectralTolerance);

disp('Test 3 passed: isolated nodes and degenerate spectra.');



%% Test 4 - Invalid inputs

InvalidInputs = {
    [];
    ones(3,4);
    [0 1;2 0];
    [0 -1;-1 0];
    [0 Inf;Inf 0];
    [0 NaN;NaN 0];
    [0 1i;1i 0];
    ones(2,2,2);
    'invalid';
    uint8(eye(2))
    };

for c = 1:numel(InvalidInputs)

    ErrorDetected = false;

    try

        GSPTB_GetPopulationConnectomeHarmonics( ...
            InvalidInputs{c});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected, ...
        'Invalid input %d was not rejected.',c);
end

fprintf('Test 4 passed: %d invalid inputs rejected.\n', ...
    numel(InvalidInputs));



%% 5. Empirical data preparation

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

% Reference cohort.
Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.SubjectIndices = Data.SubjectIndices(:);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

NumSubjects = Data.NumSubjects;

R = Data.NumRegions;

% This validation uses the reference cortical Scale 3
% configuration and its existing geometry.
assert(Cfg.Atlas.Scale == 3);

assert(Cfg.Atlas.IsCortexOnly);

assert(R == 216);

% Load reference structural connectomes.
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

% Load the archived prediction partitions.
Loaded = load(fullfile(Root,'Paper3_PredictionSplits.mat'), ...
    'PredSplits','SplitInfo');

PredSplits = Loaded.PredSplits;

SplitInfo = Loaded.SplitInfo;

assert(isequal(Data.SubjectIndices, ...
    SplitInfo.SubjectIndices(:)));

NumOuterSplits = numel(PredSplits.tt);

assert(NumOuterSplits == Cfg.Prediction.NumOuterSplits);

% Temporary geometry inputs from the original archive.
% Adjust GeometryRoot to their current location.
GeometryRoot = 'Inputs';

Loaded = load(fullfile(GeometryRoot,'dist.mat'),'dist');

dist = Loaded.dist;

Loaded = load(fullfile(GeometryRoot,'hemiid.mat'),'hemiid');

hemiid = Loaded.hemiid(:);

assert(isequal(size(dist),[R,R]));

assert(isequal(size(hemiid),[R,1]));

assert(isequal(dist,dist.'));

assert(all(diag(dist) == 0));

assert(all(isfinite(dist),'all'));

assert(all(dist >= 0,'all'));

assert(isequal(unique(hemiid),[1;2]));

% Reference number of distance bins.
nbins = 20;



%% Test 6 - Full archived-partition integration

Dimensions = [NumOuterSplits,NumMethods];

ExactStructureMatch = false(Dimensions);

ExactLaplacianMatch = false(Dimensions);

ExactHarmonicMatch = false(Dimensions);

ExactEigenvalueMatch = false(Dimensions);

MaxLaplacianDifference = nan(Dimensions);

MaxHarmonicDifference = nan(Dimensions);

MaxEigenvalueDifference = nan(Dimensions);

SymmetryError = nan(Dimensions);

OrthogonalityError = nan(Dimensions);

ReconstructionError = nan(Dimensions);

EigenpairError = nan(Dimensions);

MinEigenvalue = nan(Dimensions);

MaxEigenvalue = nan(Dimensions);

MinEigengap = nan(Dimensions);

NumZeroEigenvalues = nan(Dimensions);

NumZeroDegrees = nan(Dimensions);

NetworkDensity = nan(Dimensions);

UpperTriangle = triu(true(R),1);

NumPossibleEdges = nnz(UpperTriangle);

for o = 1:NumOuterSplits

    % Outer training participants.
    idx_tt = PredSplits.tt{o};

    idx_tt = idx_tt(:);

    % Outer held-out participants.
    idx_leftout = PredSplits.leftout{o};

    idx_leftout = idx_leftout(:);

    % Verify disjointness and complete cohort coverage.
    assert(isempty(intersect(idx_tt,idx_leftout)));

    assert(isequal(sort([idx_tt;idx_leftout]), ...
        (1:NumSubjects).'));

    for m = 1:NumMethods

        PopulationMethod = PopulationMethods(m);

        % Construct the population adjacency matrix
        % exclusively from outer training participants.
        A_Pop = GSPTB_ComputePopulationConnectome( ...
            Adj,idx_tt,PopulationMethod,dist,hemiid,nbins);

        % Archived wrapper.
        H_Original = ...
            GSPTB_GetPopulationConnectomeHarmonics_Original( ...
                A_Pop);

        % Revised wrapper.
        H = GSPTB_GetPopulationConnectomeHarmonics(A_Pop);

        % Exact numerical equivalence.
        ExactStructureMatch(o,m) = ...
            isequal(H_Original,H);

        ExactLaplacianMatch(o,m) = ...
            isequal(H_Original.L,H.L);

        ExactHarmonicMatch(o,m) = ...
            isequal(H_Original.U,H.U);

        ExactEigenvalueMatch(o,m) = ...
            isequal(H_Original.Lambda,H.Lambda);

        assert(ExactStructureMatch(o,m), ...
            'Mismatch for outer split %d, method %d.',o,m);

        assert(isequal(fieldnames(H),ExpectedFields));

        MaxLaplacianDifference(o,m) = ...
            max(abs(H_Original.L-H.L),[],'all');

        MaxHarmonicDifference(o,m) = ...
            max(abs(H_Original.U-H.U),[],'all');

        MaxEigenvalueDifference(o,m) = ...
            max(abs(H_Original.Lambda-H.Lambda));

        % Mathematical properties.
        Diagnostics = CheckRepresentation( ...
            A_Pop,H,SpectralTolerance);

        SymmetryError(o,m) = Diagnostics.SymmetryError;

        OrthogonalityError(o,m) = ...
            Diagnostics.OrthogonalityError;

        ReconstructionError(o,m) = ...
            Diagnostics.ReconstructionError;

        EigenpairError(o,m) = Diagnostics.EigenpairError;

        % Spectral characterization.
        MinEigenvalue(o,m) = min(H.Lambda);

        MaxEigenvalue(o,m) = max(H.Lambda);

        MinEigengap(o,m) = min(diff(H.Lambda));

        NumZeroEigenvalues(o,m) = ...
            nnz(abs(H.Lambda) < SpectralTolerance);

        % Structural graph characterization.
        NumZeroDegrees(o,m) = ...
            nnz(sum(A_Pop,2) == 0);

        NetworkDensity(o,m) = ...
            nnz(A_Pop(UpperTriangle) > 0) / ...
            NumPossibleEdges;
    end

    if mod(o,10) == 0 || o == NumOuterSplits

        fprintf('Outer split %d/%d completed.\n', ...
            o,NumOuterSplits);
    end
end

NumConfigurations = prod(Dimensions);

assert(all(ExactStructureMatch,'all'));

assert(all(ExactLaplacianMatch,'all'));

assert(all(ExactHarmonicMatch,'all'));

assert(all(ExactEigenvalueMatch,'all'));

fprintf('\nEmpirical equivalence summary:\n');

fprintf('Total configurations: %d\n',NumConfigurations);

fprintf('Exact structure matches: %d/%d\n', ...
    nnz(ExactStructureMatch),NumConfigurations);

fprintf('Exact Laplacian matches: %d/%d\n', ...
    nnz(ExactLaplacianMatch),NumConfigurations);

fprintf('Exact harmonic matches: %d/%d\n', ...
    nnz(ExactHarmonicMatch),NumConfigurations);

fprintf('Exact eigenvalue matches: %d/%d\n', ...
    nnz(ExactEigenvalueMatch),NumConfigurations);

fprintf('Maximum Laplacian difference: %.16g\n', ...
    max(MaxLaplacianDifference,[],'all'));

fprintf('Maximum harmonic difference: %.16g\n', ...
    max(MaxHarmonicDifference,[],'all'));

fprintf('Maximum eigenvalue difference: %.16g\n', ...
    max(MaxEigenvalueDifference,[],'all'));

disp('Test 6 passed: full archived-partition integration.');



%% Test 7 - Outer training-set isolation

% Select representative archived outer partitions.
TestSplits = unique(round(linspace( ...
    1,NumOuterSplits,5)));

NumTestSplits = numel(TestSplits);

ExactIsolationMatch = false(NumTestSplits,NumMethods);

for o = 1:NumTestSplits

    OuterIndex = TestSplits(o);

    idx_tt = PredSplits.tt{OuterIndex};

    idx_leftout = PredSplits.leftout{OuterIndex};

    assert(isempty(intersect(idx_tt,idx_leftout)));

    % Modify only the held-out structural connectomes.
    %
    % Replace them with zero matrices, thereby altering
    % both their topology and their edge weights.
    Adj_Modified = Adj;

    for s = idx_leftout(:).'

        Adj_Modified{s} = zeros( ...
            size(Adj{s}),'like',Adj{s});
    end

    for m = 1:NumMethods

        PopulationMethod = PopulationMethods(m);

        % Population representation from original data.
        A_Pop = GSPTB_ComputePopulationConnectome( ...
            Adj,idx_tt,PopulationMethod,dist,hemiid,nbins);

        H = GSPTB_GetPopulationConnectomeHarmonics(A_Pop);

        % Population representation after modifying
        % all held-out structural connectomes.
        A_Pop_Modified = GSPTB_ComputePopulationConnectome( ...
            Adj_Modified,idx_tt,PopulationMethod, ...
            dist,hemiid,nbins);

        H_Modified = ...
            GSPTB_GetPopulationConnectomeHarmonics( ...
                A_Pop_Modified);

        % Neither population adjacency nor harmonic
        % representation should change.
        assert(isequal(A_Pop,A_Pop_Modified));

        ExactIsolationMatch(o,m) = ...
            isequal(H,H_Modified);

        assert(ExactIsolationMatch(o,m), ...
            'Training-set isolation failed.');
    end

    clear Adj_Modified
end

assert(all(ExactIsolationMatch,'all'));

fprintf('\nTraining-set isolation summary:\n');

fprintf('Exact matches after held-out data modification: %d/%d\n', ...
    nnz(ExactIsolationMatch),numel(ExactIsolationMatch));

disp('Test 7 passed: outer training-set isolation.');



%% 8. Empirical characterization

NumericalSummary = table( ...
    string(PopulationNames(:)), ...
    sum(ExactStructureMatch,1).', ...
    max(SymmetryError,[],1).', ...
    max(OrthogonalityError,[],1).', ...
    max(ReconstructionError,[],1).', ...
    max(EigenpairError,[],1).', ...
    'VariableNames',{ ...
        'PopulationMethod', ...
        'ExactMatches', ...
        'MaxSymmetryError', ...
        'MaxOrthogonalityError', ...
        'MaxReconstructionError', ...
        'MaxEigenpairError'});

disp(NumericalSummary);

SpectralSummary = table( ...
    string(PopulationNames(:)), ...
    min(MinEigenvalue,[],1).', ...
    max(MaxEigenvalue,[],1).', ...
    min(MinEigengap,[],1).', ...
    sum(NumZeroEigenvalues == 1,1).', ...
    max(NumZeroEigenvalues,[],1).', ...
    sum(NumZeroDegrees > 0,1).', ...
    'VariableNames',{ ...
        'PopulationMethod', ...
        'MinEigenvalue', ...
        'MaxEigenvalue', ...
        'MinEigengap', ...
        'SplitsWithOneZeroEigenvalue', ...
        'MaxNumZeroEigenvalues', ...
        'SplitsWithZeroDegreeNodes'});

disp(SpectralSummary);

DensitySummary = table( ...
    string(PopulationNames(:)), ...
    min(NetworkDensity,[],1).', ...
    mean(NetworkDensity,1).', ...
    max(NetworkDensity,[],1).', ...
    'VariableNames',{ ...
        'PopulationMethod', ...
        'MinDensity', ...
        'MeanDensity', ...
        'MaxDensity'});

disp(DensitySummary);

disp('All population harmonic validation tests passed.');



%% Local function

function Diagnostics = CheckRepresentation(A,H,Tolerance)

    R = size(A,1);

    % Verify output structure and dimensions.
    assert(isequal(fieldnames(H),{'L';'U';'Lambda'}));

    assert(isequal(size(H.L),[R,R]));

    assert(isequal(size(H.U),[R,R]));

    assert(isequal(size(H.Lambda),[R,1]));

    % Real-valuedness and finiteness.
    assert(isreal(H.L));

    assert(isreal(H.U));

    assert(isreal(H.Lambda));

    assert(all(isfinite(H.L),'all'));

    assert(all(isfinite(H.U),'all'));

    assert(all(isfinite(H.Lambda)));

    % Ascending eigenvalue ordering.
    assert(all(diff(H.Lambda) >= 0));

    % Symmetrize in the original numerical precision,
    % as performed during harmonic decomposition.
    L_Symmetric = (H.L+H.L.')/2;

    % Convert to double for diagnostic calculations.
    L = double(H.L);

    L_Symmetric = double(L_Symmetric);

    U = double(H.U);

    Lambda = double(H.Lambda);

    % Numerical symmetry of the stored Laplacian.
    Diagnostics.SymmetryError = ...
        max(abs(L-L.'),[],'all');

    % Harmonic orthonormality.
    Diagnostics.OrthogonalityError = ...
        norm(U.'*U-eye(R),'fro');

    % Operator reconstruction.
    L_Reconstructed = U*diag(Lambda)*U.';

    OperatorNorm = norm(L_Symmetric,'fro');

    if OperatorNorm > 0

        Diagnostics.ReconstructionError = ...
            norm(L_Symmetric-L_Reconstructed,'fro') / ...
            OperatorNorm;

        Diagnostics.EigenpairError = ...
            norm(L_Symmetric*U-U.*Lambda.','fro') / ...
            OperatorNorm;

    else

        Diagnostics.ReconstructionError = ...
            norm(L_Symmetric-L_Reconstructed,'fro');

        Diagnostics.EigenpairError = ...
            norm(L_Symmetric*U-U.*Lambda.','fro');
    end

    assert(Diagnostics.SymmetryError < Tolerance);

    assert(Diagnostics.OrthogonalityError < Tolerance);

    assert(Diagnostics.ReconstructionError < Tolerance);

    assert(Diagnostics.EigenpairError < Tolerance);

    % Normalized Laplacian spectral bounds.
    assert(min(Lambda) >= -Tolerance);

    assert(max(Lambda) <= 2+Tolerance);

    % Degree-weighted constant null vector.
    Degrees = sum(double(A),2);

    NullVector = sqrt(Degrees);

    NullVectorError = norm(L*NullVector) / ...
        max(norm(NullVector),eps);

    assert(NullVectorError < Tolerance);
end


function [H] = GSPTB_GetPopulationConnectomeHarmonics_Original(A)

    % Computations are carried for the input adjacency 
    L = GSPTB_ComputeNormalizedLaplacian(A);
    [U,Lambda] = GSPTB_ComputeSortedHarmonics(L);

    H.L = L;
    H.U = U;
    H.Lambda = Lambda;
end
