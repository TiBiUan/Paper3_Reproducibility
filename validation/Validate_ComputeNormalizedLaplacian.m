%% Validation of GSPTB_ComputeNormalizedLaplacian
%
% Purpose:
%   Validate the normalized graph Laplacian formulation,
%   treatment of self-connections and isolated nodes,
%   spectral properties, and exact equivalence with the
%   original implementation.
%
%   Additionally, compare the reference implementation
%   with the alternative normalized Laplacian formulation
%   used by GSPTB_ComputeGraphOperator.



%% 1. Initialization

Tolerance = 1e-12;

SpectralTolerance = 1e-10;



%% Test 1 - Analytical solution

% Three-node weighted path.
A = [
    0 2 0;
    2 0 2;
    0 2 0
    ];

Expected = [
    1           -1/sqrt(2)  0;
    -1/sqrt(2)   1         -1/sqrt(2);
    0           -1/sqrt(2)  1
    ];

Ln = GSPTB_ComputeNormalizedLaplacian(A);

assert(max(abs(Ln-Expected),[],'all') < Tolerance);

% The expected eigenvalues are 0, 1, and 2.
Eigenvalues = sort(eig((Ln+Ln.')/2));

assert(max(abs(Eigenvalues-[0;1;2])) < Tolerance);

CheckLaplacian(A,Ln,SpectralTolerance);

disp('Test 1 passed: analytical solution.');



%% Test 2 - Self-connections

% Weighted edge with nonzero diagonal entries.
A = [
    2  1;
    1  3
    ];

% Degrees are 3 and 4.
Expected = [
    1/3          -1/sqrt(12);
    -1/sqrt(12)   1/4
    ];

Ln = GSPTB_ComputeNormalizedLaplacian(A);

assert(max(abs(Ln-Expected),[],'all') < Tolerance);

% The expected eigenvalues are 0 and 7/12.
Eigenvalues = sort(eig((Ln+Ln.')/2));

assert(max(abs(Eigenvalues-[0;7/12])) < Tolerance);

% Removing self-connections changes the normalized Laplacian.
A_NoDiagonal = A-diag(diag(A));

Ln_NoDiagonal = ...
    GSPTB_ComputeNormalizedLaplacian(A_NoDiagonal);

assert(norm(Ln-Ln_NoDiagonal,'fro') > Tolerance);

% However, the unnormalized Laplacian is unchanged.
L1 = diag(sum(A,2))-A;

L2 = diag(sum(A_NoDiagonal,2))-A_NoDiagonal;

assert(isequal(L1,L2));

CheckLaplacian(A,Ln,SpectralTolerance);

disp('Test 2 passed: treatment of self-connections.');



%% Test 3 - Isolated nodes and disconnected graphs

% One connected pair and one zero-degree node.
A = [
    0 2 0;
    2 0 0;
    0 0 0
    ];

Expected = [
     1 -1 0;
    -1  1 0;
     0  0 0
    ];

Ln = GSPTB_ComputeNormalizedLaplacian(A);

assert(max(abs(Ln-Expected),[],'all') < Tolerance);

assert(all(Ln(3,:) == 0));

assert(all(Ln(:,3) == 0));

Eigenvalues = sort(eig((Ln+Ln.')/2));

assert(max(abs(Eigenvalues-[0;0;2])) < Tolerance);

CheckLaplacian(A,Ln,SpectralTolerance);

% Entirely zero adjacency matrix.
A = zeros(4);

Ln = GSPTB_ComputeNormalizedLaplacian(A);

assert(isequal(Ln,zeros(4)));

CheckLaplacian(A,Ln,SpectralTolerance);

% Self-connections without interregional edges.
A = diag([1,2,3,4]);

Ln = GSPTB_ComputeNormalizedLaplacian(A);

assert(isequal(Ln,zeros(4)));

CheckLaplacian(A,Ln,SpectralTolerance);

% Disconnected graph with strictly positive degrees.
A = [
    0 2 0 0;
    2 0 0 0;
    0 0 0 3;
    0 0 3 0
    ];

Ln = GSPTB_ComputeNormalizedLaplacian(A);

Eigenvalues = sort(eig((Ln+Ln.')/2));

assert(max(abs(Eigenvalues-[0;0;2;2])) < Tolerance);

% The alternative formulation also accepts this graph.
G = GSPTB_ComputeGraphOperator(A,'normalized');

assert(max(abs(Ln-G),[],'all') < Tolerance);

CheckLaplacian(A,Ln,SpectralTolerance);

disp('Test 3 passed: isolated and disconnected nodes.');



%% Test 4 - Invariance to uniform positive rescaling

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

Ln = GSPTB_ComputeNormalizedLaplacian(A);

ScaleFactors = [1e-6,0.1,2,10,1e6];

for s = 1:numel(ScaleFactors)

    Ln_Scaled = GSPTB_ComputeNormalizedLaplacian( ...
        ScaleFactors(s)*A);

    assert(max(abs(Ln-Ln_Scaled),[],'all') < Tolerance);

end

disp('Test 4 passed: invariance to weight rescaling.');



%% Test 5 - Input precision and original equivalence

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

Precisions = {'single','double'};

for p = 1:numel(Precisions)

    A_Current = cast(A,Precisions{p});

    Ln_Original = ...
        GSPTB_ComputeNormalizedLaplacian_Original(A_Current);

    Ln_Revised = ...
        GSPTB_ComputeNormalizedLaplacian(A_Current);

    assert(strcmp(class(Ln_Original),class(Ln_Revised)));

    assert(isequal(Ln_Original,Ln_Revised));

    fprintf('%s input: output class = %s\n', ...
        Precisions{p},class(Ln_Revised));
end

disp('Test 5 passed: input precision preserved.');



%% Test 6 - Invalid inputs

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
    uint8([0 1;1 0])
    };

for c = 1:numel(InvalidInputs)

    ErrorDetected = false;

    try

        GSPTB_ComputeNormalizedLaplacian(InvalidInputs{c});

    catch

        ErrorDetected = true;
    end

    assert(ErrorDetected, ...
        'Invalid input %d was not rejected.',c);
end

fprintf('Test 6 passed: %d invalid inputs rejected.\n', ...
    numel(InvalidInputs));



%% Test 7 - Empirical equivalence across the full cohort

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

ExactMatch = false(NumSubjects,1);

MaxAbsDifference = nan(NumSubjects,1);

SymmetryError = nan(NumSubjects,1);

MinEigenvalue = nan(NumSubjects,1);

MaxEigenvalue = nan(NumSubjects,1);

NullVectorError = nan(NumSubjects,1);

NumZeroDegrees = zeros(NumSubjects,1);

NumZeroEigenvalues = zeros(NumSubjects,1);

AlternativeMaxAbsDifference = nan(NumSubjects,1);

AlternativeRelativeDifference = nan(NumSubjects,1);

AlternativeExactMatch = false(NumSubjects,1);

for s = 1:NumSubjects

    A = Adj{s};

    % Original and revised reference implementations.
    Ln_Original = ...
        GSPTB_ComputeNormalizedLaplacian_Original(A);

    Ln_Revised = ...
        GSPTB_ComputeNormalizedLaplacian(A);

    ExactMatch(s) = isequal(Ln_Original,Ln_Revised);

    MaxAbsDifference(s) = max( ...
        abs(Ln_Original-Ln_Revised),[],'all');

    assert(ExactMatch(s), ...
        'Original and revised outputs differ for subject %d.',s);

    % Independently verify mathematical properties.
    CheckLaplacian(A,Ln_Revised,SpectralTolerance);

    % Characterize numerical symmetry.
    SymmetryError(s) = max( ...
        abs(Ln_Revised-Ln_Revised.'),[],'all');

    % Characterize the eigenvalue spectrum.
    Ln_Symmetric = (Ln_Revised+Ln_Revised.')/2;

    Eigenvalues = eig(Ln_Symmetric);

    MinEigenvalue(s) = min(Eigenvalues);

    MaxEigenvalue(s) = max(Eigenvalues);

    NumZeroEigenvalues(s) = ...
        nnz(abs(Eigenvalues) < SpectralTolerance);

    % The square root of the degree vector belongs to
    % the null space of the normalized Laplacian.
    Degrees = sum(A,2);

    NumZeroDegrees(s) = nnz(Degrees == 0);

    NullVector = sqrt(Degrees);

    NullVectorError(s) = norm(Ln_Revised*NullVector) / ...
        max(norm(NullVector),eps);

    % Compare with the Layer 5 implementation whenever
    % all node degrees are strictly positive.
    if all(Degrees > 0)

        G = GSPTB_ComputeGraphOperator(A,'normalized');

        AlternativeExactMatch(s) = isequal(Ln_Revised,G);

        AlternativeMaxAbsDifference(s) = ...
            max(abs(Ln_Revised-G),[],'all');

        AlternativeRelativeDifference(s) = ...
            norm(Ln_Revised-G,'fro') / ...
            max(norm(Ln_Revised,'fro'),eps);

        assert(AlternativeMaxAbsDifference(s) < Tolerance);

        assert(AlternativeRelativeDifference(s) < Tolerance);
    end

    if mod(s,100) == 0 || s == NumSubjects

        fprintf('Participant %d/%d completed.\n', ...
            s,NumSubjects);
    end
end

assert(all(ExactMatch));

fprintf('\nEmpirical equivalence summary:\n');

fprintf('Exact matrix matches: %d/%d\n', ...
    nnz(ExactMatch),NumSubjects);

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference));

disp('Test 7 passed: empirical equivalence.');



%% 8. Empirical characterization

fprintf('\nReference normalized Laplacian:\n');

fprintf('Maximum symmetry error: %.16g\n', ...
    max(SymmetryError));

fprintf('Minimum eigenvalue across participants: %.16g\n', ...
    min(MinEigenvalue));

fprintf('Maximum eigenvalue across participants: %.16g\n', ...
    max(MaxEigenvalue));

fprintf('Maximum relative null-vector error: %.16g\n', ...
    max(NullVectorError));

fprintf('Participants with zero-degree nodes: %d/%d\n', ...
    nnz(NumZeroDegrees > 0),NumSubjects);

fprintf('Maximum number of zero-degree nodes: %d\n', ...
    max(NumZeroDegrees));

fprintf('Participants with exactly one numerical zero eigenvalue: %d/%d\n', ...
    nnz(NumZeroEigenvalues == 1),NumSubjects);

fprintf('Maximum number of numerical zero eigenvalues: %d\n', ...
    max(NumZeroEigenvalues));



%% 9. Comparison of normalized Laplacian formulations

Valid = isfinite(AlternativeMaxAbsDifference);

fprintf('\nComparison with GSPTB_ComputeGraphOperator:\n');

fprintf('Participants eligible for comparison: %d/%d\n', ...
    nnz(Valid),NumSubjects);

fprintf('Exact matrix matches: %d/%d\n', ...
    nnz(AlternativeExactMatch & Valid),nnz(Valid));

fprintf('Maximum absolute difference: %.16g\n', ...
    max(AlternativeMaxAbsDifference,[],'omitnan'));

fprintf('Maximum relative Frobenius difference: %.16g\n', ...
    max(AlternativeRelativeDifference,[],'omitnan'));

disp('All normalized Laplacian validation tests passed.');



%% Local function

function CheckLaplacian(A,Ln,Tolerance)

    % Matrix properties.
    assert(isequal(size(A),size(Ln)));

    assert(isreal(Ln));

    assert(all(isfinite(Ln),'all'));

    assert(max(abs(Ln-Ln.'),[],'all') < Tolerance);

    % Diagonal and off-diagonal signs.
    Diagonal = diag(Ln);

    OffDiagonal = Ln(~eye(size(Ln,1)));

    assert(all(Diagonal >= -Tolerance));

    assert(all(Diagonal <= 1+Tolerance));

    assert(all(OffDiagonal <= Tolerance));

    % Spectral properties.
    Ln_Symmetric = (Ln+Ln.')/2;

    Eigenvalues = eig(Ln_Symmetric);

    assert(min(Eigenvalues) >= -Tolerance);

    assert(max(Eigenvalues) <= 2+Tolerance);

    % Null-space property.
    Degrees = sum(A,2);

    NullVector = sqrt(Degrees);

    RelativeError = norm(Ln*NullVector) / ...
        max(norm(NullVector),eps);

    assert(RelativeError < Tolerance);

    % Zero-degree nodes must have zero rows and columns.
    Isolated = Degrees == 0;

    assert(all(Ln(Isolated,:) == 0,'all'));

    assert(all(Ln(:,Isolated) == 0,'all'));
end
