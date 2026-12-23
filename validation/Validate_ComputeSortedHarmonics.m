%% Validation of GSPTB_ComputeSortedHarmonics
%
% Purpose:
%   Validate harmonic decomposition, spectral ordering,
%   numerical symmetrization, eigenvector orthonormality,
%   operator reconstruction, and exact equivalence with
%   the original implementation.
%
%   Additionally, characterize the spectral correspondence
%   between normalized Laplacian and Alpha = 0 diffusion
%   operators, including individual harmonics, eigengaps,
%   and low- and high-frequency spectral projectors.
%
%   Finally, revisit Gaussian affinity graph configurations
%   for which numerical asymmetry was previously observed.



%% 1. Initialization

Tolerance = 1e-12;

SpectralTolerance = 1e-10;

Methods = {
    'laplacian'
    'normalized'
    'adjacency'
    'modularity'
    'diffusion'
    'diffusion'
    'diffusion'
    };

Alphas = [0,0,0,0,0,0.5,1];

Names = {
    'Laplacian'
    'Normalized'
    'Adjacency'
    'Modularity'
    'Diffusion_0'
    'Diffusion_05'
    'Diffusion_1'
    };

NumOperators = numel(Methods);



%% Test 1 - Analytical eigendecomposition

% Three-node path graph.
A = [
    0 2 0;
    2 0 2;
    0 2 0
    ];

G = GSPTB_ComputeNormalizedLaplacian(A);

[U,Lambda] = GSPTB_ComputeSortedHarmonics(G);

ExpectedEigenvalues = [0;1;2];

ExpectedHarmonics = [
    1/2          1/sqrt(2)    1/2;
    1/sqrt(2)    0           -1/sqrt(2);
    1/2         -1/sqrt(2)    1/2
    ];

assert(max(abs(Lambda-ExpectedEigenvalues)) < Tolerance);

% Account for eigenvector sign ambiguity.
Similarity = abs(diag(ExpectedHarmonics.'*U));

assert(max(abs(Similarity-1)) < Tolerance);

CheckHarmonics(G,U,Lambda,'ascend',SpectralTolerance);

disp('Test 1 passed: analytical eigendecomposition.');



%% Test 2 - Algebraic spectral ordering

% Indefinite operator with distinct eigenvalues.
G = diag([-5,2,-1,3]);

[U_Asc,Lambda_Asc] = ...
    GSPTB_ComputeSortedHarmonics(G,'ascend');

[U_Desc,Lambda_Desc] = ...
    GSPTB_ComputeSortedHarmonics(G,'descend');

assert(isequal(Lambda_Asc,[-5;-1;2;3]));

assert(isequal(Lambda_Desc,[3;2;-1;-5]));

CheckHarmonics(G,U_Asc,Lambda_Asc, ...
    'ascend',SpectralTolerance);

CheckHarmonics(G,U_Desc,Lambda_Desc, ...
    'descend',SpectralTolerance);

% Corresponding eigenvectors must span the same
% one-dimensional eigenspaces.
Similarity = abs(diag(U_Asc.'*fliplr(U_Desc)));

assert(max(abs(Similarity-1)) < Tolerance);

% Default and empty ordering.
[U_Default,Lambda_Default] = ...
    GSPTB_ComputeSortedHarmonics(G);

[U_Empty,Lambda_Empty] = ...
    GSPTB_ComputeSortedHarmonics(G,[]);

assert(isequal(U_Default,U_Asc));

assert(isequal(Lambda_Default,Lambda_Asc));

assert(isequal(U_Empty,U_Asc));

assert(isequal(Lambda_Empty,Lambda_Asc));

disp('Test 2 passed: algebraic spectral ordering.');



%% Test 3 - Numerical symmetrization

G = [
    2  1 -1;
    1  3  2;
   -1  2  4
    ];

G_NearSymmetric = G;

G_NearSymmetric(1,2) = ...
    G_NearSymmetric(1,2)+1e-12;

G_Symmetric = ...
    (G_NearSymmetric+G_NearSymmetric.')/2;

[U1,Lambda1] = ...
    GSPTB_ComputeSortedHarmonics(G_NearSymmetric);

[U2,Lambda2] = ...
    GSPTB_ComputeSortedHarmonics(G_Symmetric);

assert(isequal(U1,U2));

assert(isequal(Lambda1,Lambda2));

CheckHarmonics(G_NearSymmetric,U1,Lambda1, ...
    'ascend',SpectralTolerance);

disp('Test 3 passed: numerical symmetrization.');



%% Test 4 - Eigenvector sign ambiguity

G = [
    2  1 -1;
    1  3  2;
   -1  2  4
    ];

[U,Lambda] = GSPTB_ComputeSortedHarmonics(G);

% Change the signs of selected eigenvectors.
Signs = [-1,1,-1];

V = U.*Signs;

% Both bases must be valid eigendecompositions.
CheckHarmonics(G,U,Lambda,'ascend',SpectralTolerance);

CheckHarmonics(G,V,Lambda,'ascend',SpectralTolerance);

% All low- and high-frequency projectors must be invariant
% to these sign changes.
R = size(G,1);

for K = 1:R

    U_Low = U(:,1:K);

    V_Low = V(:,1:K);

    U_High = U(:,end-K+1:end);

    V_High = V(:,end-K+1:end);

    P_U_Low = U_Low*U_Low.';

    P_V_Low = V_Low*V_Low.';

    P_U_High = U_High*U_High.';

    P_V_High = V_High*V_High.';

    assert(norm(P_U_Low-P_V_Low,'fro') < Tolerance);

    assert(norm(P_U_High-P_V_High,'fro') < Tolerance);
end

disp('Test 4 passed: eigenvector sign ambiguity.');



%% Test 5 - Degenerate eigenspaces

% The first two eigenvalues are identical.
G = diag([1,1,3,4]);

[U,Lambda] = GSPTB_ComputeSortedHarmonics(G);

% Rotate the basis within the degenerate eigenspace.
Theta = pi/4;

Rotation = [
    cos(Theta) -sin(Theta);
    sin(Theta)  cos(Theta)
    ];

V = U;

V(:,1:2) = U(:,1:2)*Rotation;

% Both decompositions are mathematically valid.
CheckHarmonics(G,U,Lambda,'ascend',SpectralTolerance);

CheckHarmonics(G,V,Lambda,'ascend',SpectralTolerance);

% Retaining the entire degenerate eigenspace.
P_U = U(:,1:2)*U(:,1:2).';

P_V = V(:,1:2)*V(:,1:2).';

assert(norm(P_U-P_V,'fro') < Tolerance);

% Cutting through the degenerate eigenspace.
P_U_Partial = U(:,1)*U(:,1).';

P_V_Partial = V(:,1)*V(:,1).';

PartialProjectorDifference = ...
    norm(P_U_Partial-P_V_Partial,'fro');

assert(PartialProjectorDifference > Tolerance);

fprintf('Partial degenerate projector difference: %.16g\n', ...
    PartialProjectorDifference);

% Fully degenerate zero operator.
G = zeros(4);

[U,Lambda] = GSPTB_ComputeSortedHarmonics(G);

assert(isequal(Lambda,zeros(4,1)));

CheckHarmonics(G,U,Lambda,'ascend',SpectralTolerance);

% Single-node operator.
G = 2;

[U,Lambda] = GSPTB_ComputeSortedHarmonics(G);

assert(isequal(Lambda,2));

CheckHarmonics(G,U,Lambda,'ascend',SpectralTolerance);

disp('Test 5 passed: degenerate eigenspaces.');



%% Test 6 - Efficient projector comparison

% Verify the cumulative overlap implementation against
% explicitly constructed spectral projectors.

PreviousRNG = rng;

rng(42,'twister');

R = 20;

[U,~] = qr(randn(R));

[V,~] = qr(randn(R));

KValues_Test = 1:R;

[Error_Low,Error_High] = ...
    CompareSpectralProjectors(U,V,KValues_Test);

for k = 1:numel(KValues_Test)

    K = KValues_Test(k);

    U_Low = U(:,1:K);

    V_Low = V(:,1:K);

    U_High = U(:,end-K+1:end);

    V_High = V(:,end-K+1:end);

    ExpectedLow = norm( ...
        U_Low*U_Low.'-V_Low*V_Low.','fro')/sqrt(K);

    ExpectedHigh = norm( ...
        U_High*U_High.'-V_High*V_High.','fro')/sqrt(K);

    assert(abs(Error_Low(k)-ExpectedLow) < Tolerance);

    assert(abs(Error_High(k)-ExpectedHigh) < Tolerance);
end

% Also verify the method for almost identical subspaces.
Theta = 1e-9;

Rotation = eye(R);

Rotation(1:2,1:2) = [
    cos(Theta) -sin(Theta);
    sin(Theta)  cos(Theta)
    ];

V = U*Rotation;

[Error_Low,Error_High] = ...
    CompareSpectralProjectors(U,V,KValues_Test);

ExpectedLow = norm( ...
    U(:,1)*U(:,1).'-V(:,1)*V(:,1).','fro');

ExpectedHigh = norm( ...
    U(:,2:end)*U(:,2:end).'- ...
    V(:,2:end)*V(:,2:end).','fro')/sqrt(R-1);

assert(abs(Error_Low(1)-ExpectedLow) < Tolerance);

assert(abs(Error_High(R-1)-ExpectedHigh) < Tolerance);

assert(Error_Low(1) > 0);

assert(Error_High(R-1) > 0);

rng(PreviousRNG);

disp('Test 6 passed: efficient projector comparison.');



%% Test 7 - Input precision and original equivalence

G = [
    2  1 -1;
    1  3  2;
   -1  2  4
    ];

Precisions = {'single','double'};

Orders = {'ascend','descend'};

for p = 1:numel(Precisions)

    G_Current = cast(G,Precisions{p});

    for o = 1:numel(Orders)

        Order = Orders{o};

        [U_Original,Lambda_Original] = ...
            GSPTB_ComputeSortedHarmonics_Original( ...
                G_Current,Order);

        [U_Revised,Lambda_Revised] = ...
            GSPTB_ComputeSortedHarmonics( ...
                G_Current,Order);

        assert(strcmp(class(U_Original),class(U_Revised)));

        assert(strcmp(class(Lambda_Original), ...
            class(Lambda_Revised)));

        assert(isequal(U_Original,U_Revised));

        assert(isequal(Lambda_Original,Lambda_Revised));

        % Precision-specific mathematical tolerance.
        CurrentTolerance = ...
            100*size(G_Current,1)*eps(Precisions{p});

        CheckHarmonics(G_Current,U_Revised,Lambda_Revised, ...
            Order,CurrentTolerance);
    end

    fprintf('%s input: U class = %s; Lambda class = %s\n', ...
        Precisions{p},class(U_Revised),class(Lambda_Revised));
end

disp('Test 7 passed: input precision and original equivalence.');



%% Test 8 - Invalid inputs

InvalidCalls = {
    @() GSPTB_ComputeSortedHarmonics([]);
    @() GSPTB_ComputeSortedHarmonics(ones(3,4));
    @() GSPTB_ComputeSortedHarmonics([0 1;2 0]);
    @() GSPTB_ComputeSortedHarmonics([0 Inf;Inf 0]);
    @() GSPTB_ComputeSortedHarmonics([0 NaN;NaN 0]);
    @() GSPTB_ComputeSortedHarmonics([0 1i;1i 0]);
    @() GSPTB_ComputeSortedHarmonics(ones(2,2,2));
    @() GSPTB_ComputeSortedHarmonics('invalid');
    @() GSPTB_ComputeSortedHarmonics(uint8(eye(2)));
    @() GSPTB_ComputeSortedHarmonics(eye(2),'unknown');
    @() GSPTB_ComputeSortedHarmonics(eye(2),1)
    };

for c = 1:numel(InvalidCalls)

    ErrorDetected = false;

    try

        InvalidCalls{c}();

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected, ...
        'Invalid input %d was not rejected.',c);
end

fprintf('Test 8 passed: %d invalid inputs rejected.\n', ...
    numel(InvalidCalls));



%% Test 9 - Full-cohort empirical equivalence

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

% Load reference structural connectivity matrices.
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

NumSubjects = Data.NumSubjects;

R = Data.NumRegions;

KValues = Cfg.Filtering.KValues(:).';

NumK = numel(KValues);

Dimensions = [NumSubjects,NumOperators];

ExactHarmonicMatch = false(Dimensions);

ExactEigenvalueMatch = false(Dimensions);

MaxHarmonicDifference = nan(Dimensions);

MaxEigenvalueDifference = nan(Dimensions);

OrthogonalityError = nan(Dimensions);

ReconstructionError = nan(Dimensions);

EigenpairError = nan(Dimensions);

MinEigenvalue = nan(Dimensions);

MaxEigenvalue = nan(Dimensions);

MinEigengap = nan(Dimensions);

NumNearDegenerateGaps = zeros(Dimensions);

% Threshold used for descriptive characterization of
% nearly degenerate adjacent eigenvalues.
RelativeEigengapTolerance = 1e-10;

% Normalized Laplacian-diffusion correspondence.
ComplementEigenvalueError = nan(NumSubjects,1);

HarmonicSimilarity = nan(NumSubjects,R);

ProjectorError_Low = nan(NumSubjects,NumK);

ProjectorError_High = nan(NumSubjects,NumK);

Eigengap_Low = nan(NumSubjects,NumK);

Eigengap_High = nan(NumSubjects,NumK);

% Also validate the historical reference pathway.
ExactReferenceHarmonicMatch = false(NumSubjects,1);

ExactReferenceEigenvalueMatch = false(NumSubjects,1);

ReferenceOrthogonalityError = nan(NumSubjects,1);

ReferenceReconstructionError = nan(NumSubjects,1);

ReferenceEigenpairError = nan(NumSubjects,1);

ReferenceSymmetryError = nan(NumSubjects,1);

for s = 1:NumSubjects

    A = Adj{s};

    %% 9.1. Alternative graph operators

    for m = 1:NumOperators

        Method = Methods{m};

        Alpha = Alphas(m);

        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,Method,Alpha);

        % Original harmonic decomposition.
        [U_Original,Lambda_Original] = ...
            GSPTB_ComputeSortedHarmonics_Original( ...
                G,Info.Order);

        % Revised harmonic decomposition.
        [U,Lambda] = GSPTB_ComputeSortedHarmonics( ...
            G,Info.Order);

        % Exact numerical equivalence.
        ExactHarmonicMatch(s,m) = ...
            isequal(U_Original,U);

        ExactEigenvalueMatch(s,m) = ...
            isequal(Lambda_Original,Lambda);

        MaxHarmonicDifference(s,m) = ...
            max(abs(U_Original-U),[],'all');

        MaxEigenvalueDifference(s,m) = ...
            max(abs(Lambda_Original-Lambda));

        assert(ExactHarmonicMatch(s,m), ...
            'Harmonic mismatch: subject %d, %s.', ...
            s,Names{m});

        assert(ExactEigenvalueMatch(s,m), ...
            'Eigenvalue mismatch: subject %d, %s.', ...
            s,Names{m});

        % Mathematical properties.
        Diagnostics = CheckHarmonics( ...
            G,U,Lambda,Info.Order,SpectralTolerance);

        OrthogonalityError(s,m) = ...
            Diagnostics.OrthogonalityError;

        ReconstructionError(s,m) = ...
            Diagnostics.ReconstructionError;

        EigenpairError(s,m) = ...
            Diagnostics.EigenpairError;

        MinEigenvalue(s,m) = min(Lambda);

        MaxEigenvalue(s,m) = max(Lambda);

        % Characterize adjacent eigengaps.
        Gaps = abs(diff(Lambda));

        MinEigengap(s,m) = min(Gaps);

        SpectrumScale = max(abs(Lambda));

        GapTolerance = RelativeEigengapTolerance* ...
            max(SpectrumScale,eps);

        NumNearDegenerateGaps(s,m) = ...
            nnz(Gaps <= GapTolerance);

        % Retain the two theoretically equivalent bases.
        if strcmp(Method,'normalized')

            U_Normalized = U;

            Lambda_Normalized = Lambda;

        elseif strcmp(Method,'diffusion') && Alpha == 0

            U_Diffusion = U;

            Lambda_Diffusion = Lambda;
        end
    end


    %% 9.2. Normalized Laplacian-diffusion correspondence

    ComplementEigenvalueError(s) = ...
        max(abs(Lambda_Normalized+Lambda_Diffusion-1));

    assert(ComplementEigenvalueError(s) < SpectralTolerance);

    % Corresponding individual harmonic similarities.
    Similarity = abs(sum(U_Normalized.*U_Diffusion,1));

    % Remove numerical overshoots above one.
    HarmonicSimilarity(s,:) = min(Similarity,1);

    % Compare low- and high-frequency projectors.
    [ProjectorError_Low(s,:),ProjectorError_High(s,:)] = ...
        CompareSpectralProjectors( ...
            U_Normalized,U_Diffusion,KValues);

    % Characterize the eigengap at each filtering boundary.
    for k = 1:NumK

        K = KValues(k);

        if K < R

            Eigengap_Low(s,k) = ...
                Lambda_Normalized(K+1)- ...
                Lambda_Normalized(K);

            Eigengap_High(s,k) = ...
                Lambda_Normalized(R-K+1)- ...
                Lambda_Normalized(R-K);
        end
    end


    %% 9.3. Historical reference pathway

    % This pathway differs numerically from the alternative
    % normalized Laplacian construction.
    G_Reference = GSPTB_ComputeNormalizedLaplacian(A);

    [U_Original,Lambda_Original] = ...
        GSPTB_ComputeSortedHarmonics_Original(G_Reference);

    [U,Lambda] = ...
        GSPTB_ComputeSortedHarmonics(G_Reference);

    ExactReferenceHarmonicMatch(s) = ...
        isequal(U_Original,U);

    ExactReferenceEigenvalueMatch(s) = ...
        isequal(Lambda_Original,Lambda);

    assert(ExactReferenceHarmonicMatch(s));

    assert(ExactReferenceEigenvalueMatch(s));

    Diagnostics = CheckHarmonics( ...
        G_Reference,U,Lambda,'ascend',SpectralTolerance);

    ReferenceOrthogonalityError(s) = ...
        Diagnostics.OrthogonalityError;

    ReferenceReconstructionError(s) = ...
        Diagnostics.ReconstructionError;

    ReferenceEigenpairError(s) = ...
        Diagnostics.EigenpairError;

    ReferenceSymmetryError(s) = ...
        max(abs(G_Reference-G_Reference.'),[],'all');

    if mod(s,100) == 0 || s == NumSubjects

        fprintf('Participant %d/%d completed.\n', ...
            s,NumSubjects);
    end
end

NumConfigurations = prod(Dimensions);

assert(all(ExactHarmonicMatch,'all'));

assert(all(ExactEigenvalueMatch,'all'));

assert(all(ExactReferenceHarmonicMatch));

assert(all(ExactReferenceEigenvalueMatch));

fprintf('\nEmpirical equivalence summary:\n');

fprintf('Alternative graph operator configurations: %d\n', ...
    NumConfigurations);

fprintf('Exact harmonic matches: %d/%d\n', ...
    nnz(ExactHarmonicMatch),NumConfigurations);

fprintf('Exact eigenvalue matches: %d/%d\n', ...
    nnz(ExactEigenvalueMatch),NumConfigurations);

fprintf('Maximum harmonic difference: %.16g\n', ...
    max(MaxHarmonicDifference,[],'all'));

fprintf('Maximum eigenvalue difference: %.16g\n', ...
    max(MaxEigenvalueDifference,[],'all'));

fprintf('Reference pathway harmonic matches: %d/%d\n', ...
    nnz(ExactReferenceHarmonicMatch),NumSubjects);

fprintf('Reference pathway eigenvalue matches: %d/%d\n', ...
    nnz(ExactReferenceEigenvalueMatch),NumSubjects);

disp('Test 9 passed: full-cohort empirical equivalence.');



%% 10. Empirical spectral characterization

Summary = table( ...
    string(Names(:)), ...
    sum(ExactHarmonicMatch,1).', ...
    sum(ExactEigenvalueMatch,1).', ...
    max(OrthogonalityError,[],1).', ...
    max(ReconstructionError,[],1).', ...
    max(EigenpairError,[],1).', ...
    min(MinEigenvalue,[],1).', ...
    max(MaxEigenvalue,[],1).', ...
    min(MinEigengap,[],1).', ...
    sum(NumNearDegenerateGaps > 0,1).', ...
    max(NumNearDegenerateGaps,[],1).', ...
    'VariableNames',{ ...
        'Operator', ...
        'ExactHarmonicMatches', ...
        'ExactEigenvalueMatches', ...
        'MaxOrthogonalityError', ...
        'MaxReconstructionError', ...
        'MaxEigenpairError', ...
        'MinEigenvalue', ...
        'MaxEigenvalue', ...
        'MinEigengap', ...
        'SubjectsWithNearDegeneracy', ...
        'MaxNumNearDegenerateGaps'});

disp(Summary);

fprintf('\nHistorical reference pathway:\n');

fprintf('Maximum input symmetry error: %.16g\n', ...
    max(ReferenceSymmetryError));

fprintf('Maximum orthogonality error: %.16g\n', ...
    max(ReferenceOrthogonalityError));

fprintf('Maximum reconstruction error: %.16g\n', ...
    max(ReferenceReconstructionError));

fprintf('Maximum eigenpair error: %.16g\n', ...
    max(ReferenceEigenpairError));



%% 11. Normalized Laplacian-diffusion characterization

fprintf('\nNormalized Laplacian-diffusion correspondence:\n');

fprintf('Maximum eigenvalue complement error: %.16g\n', ...
    max(ComplementEigenvalueError));

fprintf('Minimum individual harmonic similarity: %.16g\n', ...
    min(HarmonicSimilarity,[],'all'));

fprintf('Mean individual harmonic similarity: %.16g\n', ...
    mean(HarmonicSimilarity,'all'));

fprintf('Harmonic similarities below 0.999999: %d/%d\n', ...
    nnz(HarmonicSimilarity < 0.999999), ...
    numel(HarmonicSimilarity));

fprintf('Maximum low-pass projector error: %.16g\n', ...
    max(ProjectorError_Low,[],'all'));

fprintf('Maximum high-pass projector error: %.16g\n', ...
    max(ProjectorError_High,[],'all'));

fprintf('Median low-pass projector error: %.16g\n', ...
    median(ProjectorError_Low(:)));

fprintf('Median high-pass projector error: %.16g\n', ...
    median(ProjectorError_High(:)));

fprintf('Minimum low-pass boundary eigengap: %.16g\n', ...
    min(Eigengap_Low,[],'all','omitnan'));

fprintf('Minimum high-pass boundary eigengap: %.16g\n', ...
    min(Eigengap_High,[],'all','omitnan'));

% Identify the largest low-pass projector discrepancy.
[MaxError_Low,Index_Low] = max(ProjectorError_Low(:));

[Subject_Low,Cutoff_Low] = ...
    ind2sub(size(ProjectorError_Low),Index_Low);

fprintf('\nLargest low-pass projector discrepancy:\n');

fprintf('Participant index: %d\n',Subject_Low);

fprintf('K: %d\n',KValues(Cutoff_Low));

fprintf('Projector error: %.16g\n',MaxError_Low);

fprintf('Boundary eigengap: %.16g\n', ...
    Eigengap_Low(Subject_Low,Cutoff_Low));

% Identify the largest high-pass projector discrepancy.
[MaxError_High,Index_High] = max(ProjectorError_High(:));

[Subject_High,Cutoff_High] = ...
    ind2sub(size(ProjectorError_High),Index_High);

fprintf('\nLargest high-pass projector discrepancy:\n');

fprintf('Participant index: %d\n',Subject_High);

fprintf('K: %d\n',KValues(Cutoff_High));

fprintf('Projector error: %.16g\n',MaxError_High);

fprintf('Boundary eigengap: %.16g\n', ...
    Eigengap_High(Subject_High,Cutoff_High));

% Projector discrepancies are characterized rather than
% subjected to a universal tolerance, since spectral
% boundaries may intersect poorly separated eigenspaces.



%% Test 12 - Gaussian affinity graph decomposition

% Revisit the graph configurations associated with the
% numerical asymmetry issue encountered during development.

NumAffinitySubjects = min(10,NumSubjects);

% Include participant 75 when available, since this
% participant previously exhibited complex harmonics.
if NumSubjects >= 75

    AffinitySubjects = [1:NumAffinitySubjects-1,75];

else

    AffinitySubjects = 1:NumAffinitySubjects;
end

SparsificationMethods = {'knn','mst'};

Densities = [0.1,0.2,0.3,0.4];

AffinityDimensions = [
    NumAffinitySubjects, ...
    numel(SparsificationMethods), ...
    numel(Densities)
    ];

AffinityExactHarmonicMatch = false(AffinityDimensions);

AffinityExactEigenvalueMatch = false(AffinityDimensions);

AffinitySymmetryError = nan(AffinityDimensions);

AffinityOrthogonalityError = nan(AffinityDimensions);

AffinityReconstructionError = nan(AffinityDimensions);

AffinityEigenpairError = nan(AffinityDimensions);

AffinityImaginaryMagnitude = nan(AffinityDimensions);

for s = 1:NumAffinitySubjects

    A = Adj{AffinitySubjects(s)};

    % Gaussian affinity with the reference bandwidth
    % multiplier used in Paper 3.
    W = GSPTB_ComputeAffinityMatrix(A,'gaussian',1);

    for m = 1:numel(SparsificationMethods)

        for d = 1:numel(Densities)

            Ws = GSPTB_SparsifyAffinityMatrix( ...
                W,Densities(d),SparsificationMethods{m});

            % Historical normalized Laplacian pathway.
            G = GSPTB_ComputeNormalizedLaplacian(Ws);

            [U_Original,Lambda_Original] = ...
                GSPTB_ComputeSortedHarmonics_Original(G);

            [U,Lambda] = ...
                GSPTB_ComputeSortedHarmonics(G);

            AffinityExactHarmonicMatch(s,m,d) = ...
                isequal(U_Original,U);

            AffinityExactEigenvalueMatch(s,m,d) = ...
                isequal(Lambda_Original,Lambda);

            assert(AffinityExactHarmonicMatch(s,m,d));

            assert(AffinityExactEigenvalueMatch(s,m,d));

            Diagnostics = CheckHarmonics( ...
                G,U,Lambda,'ascend',SpectralTolerance);

            AffinitySymmetryError(s,m,d) = ...
                max(abs(G-G.'),[],'all');

            AffinityOrthogonalityError(s,m,d) = ...
                Diagnostics.OrthogonalityError;

            AffinityReconstructionError(s,m,d) = ...
                Diagnostics.ReconstructionError;

            AffinityEigenpairError(s,m,d) = ...
                Diagnostics.EigenpairError;

            AffinityImaginaryMagnitude(s,m,d) = ...
                max(abs(imag(U)),[],'all');
        end
    end
end

NumAffinityConfigurations = prod(AffinityDimensions);

assert(all(AffinityExactHarmonicMatch,'all'));

assert(all(AffinityExactEigenvalueMatch,'all'));

assert(all(AffinityImaginaryMagnitude == 0,'all'));

fprintf('\nGaussian affinity graph characterization:\n');

fprintf('Configurations: %d\n',NumAffinityConfigurations);

fprintf('Exact harmonic matches: %d/%d\n', ...
    nnz(AffinityExactHarmonicMatch),NumAffinityConfigurations);

fprintf('Exact eigenvalue matches: %d/%d\n', ...
    nnz(AffinityExactEigenvalueMatch),NumAffinityConfigurations);

fprintf('Maximum input symmetry error: %.16g\n', ...
    max(AffinitySymmetryError,[],'all'));

fprintf('Maximum orthogonality error: %.16g\n', ...
    max(AffinityOrthogonalityError,[],'all'));

fprintf('Maximum reconstruction error: %.16g\n', ...
    max(AffinityReconstructionError,[],'all'));

fprintf('Maximum eigenpair error: %.16g\n', ...
    max(AffinityEigenpairError,[],'all'));

fprintf('Maximum imaginary component: %.16g\n', ...
    max(AffinityImaginaryMagnitude,[],'all'));

disp('Test 12 passed: Gaussian affinity graph decomposition.');

disp('All sorted harmonics validation tests passed.');



%% Local functions

function Diagnostics = CheckHarmonics( ...
    G,U,Lambda,Order,Tolerance)

    R = size(G,1);

    % The eigendecomposition targets the explicitly
    % symmetrized operator.
    G = (G+G.')/2;

    % Verify dimensions.
    assert(isequal(size(U),[R,R]));

    assert(isequal(size(Lambda),[R,1]));

    % Verify real-valuedness and finiteness.
    assert(isreal(U));

    assert(isreal(Lambda));

    assert(all(isfinite(U),'all'));

    assert(all(isfinite(Lambda)));

    % Verify algebraic eigenvalue ordering.
    switch Order

        case 'ascend'

            assert(all(diff(Lambda) >= 0));

        case 'descend'

            assert(all(diff(Lambda) <= 0));
    end

    % Convert to double precision for diagnostic calculations.
    G = double(G);

    U = double(U);

    Lambda = double(Lambda);

    % Orthonormality.
    Diagnostics.OrthogonalityError = ...
        norm(U.'*U-eye(R),'fro');

    % Relative operator reconstruction.
    G_Reconstructed = U*diag(Lambda)*U.';

    OperatorNorm = norm(G,'fro');

    if OperatorNorm > 0

        Diagnostics.ReconstructionError = ...
            norm(G-G_Reconstructed,'fro')/OperatorNorm;

        Diagnostics.EigenpairError = ...
            norm(G*U-U.*Lambda.','fro')/OperatorNorm;

    else

        % Absolute errors for the zero operator.
        Diagnostics.ReconstructionError = ...
            norm(G-G_Reconstructed,'fro');

        Diagnostics.EigenpairError = ...
            norm(G*U-U.*Lambda.','fro');
    end

    assert(Diagnostics.OrthogonalityError < Tolerance);

    assert(Diagnostics.ReconstructionError < Tolerance);

    assert(Diagnostics.EigenpairError < Tolerance);
end


function [Error_Low,Error_High] = ...
    CompareSpectralProjectors(U,V,KValues)

    % Compare the projectors of two complete orthonormal
    % bases at multiple low- and high-frequency cutoffs.
    %
    % For rank-K projectors:
    %
    % ||P_U-P_V||_F^2 = 2*||U_Perpendicular'*V_K||_F^2
    %
    % The result is normalized by sqrt(K), the Frobenius
    % norm of a rank-K orthogonal projector.

    R = size(U,1);

    assert(isequal(size(U),[R,R]));

    assert(isequal(size(V),[R,R]));

    % Squared overlaps between the two complete bases.
    C2 = abs(U.'*V).^2;

    % Low-pass:
    % Sum rows K+1:R and columns 1:K.
    %
    % Reverse row cumulative sums avoid subtracting
    % quantities close to one.
    CumLow = cumsum(flipud(C2),1);

    CumLow = flipud(CumLow);

    CumLow = cumsum(CumLow,2);

    % High-pass:
    % Sum rows 1:R-K and columns R-K+1:R.
    CumHigh = cumsum(C2,1);

    CumHigh = cumsum(fliplr(CumHigh),2);

    CumHigh = fliplr(CumHigh);

    Error_Low = zeros(1,numel(KValues));

    Error_High = zeros(1,numel(KValues));

    for k = 1:numel(KValues)

        K = KValues(k);

        assert(K >= 1 && K <= R && K == round(K));

        if K == R

            % Both complete bases span the full space.
            Error_Low(k) = 0;

            Error_High(k) = 0;

        else

            Leakage_Low = CumLow(K+1,K);

            Leakage_High = CumHigh(R-K,R-K+1);

            Error_Low(k) = sqrt(2*Leakage_Low/K);

            Error_High(k) = sqrt(2*Leakage_High/K);
        end
    end
end
