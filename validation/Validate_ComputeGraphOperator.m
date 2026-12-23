%% Validation of GSPTB_ComputeGraphOperator
%
% Purpose:
%   Validate graph operator construction, spectral properties,
%   eigenvalue ordering conventions, diffusion normalization,
%   treatment of self-connections and zero-degree nodes,
%   and exact equivalence with the original implementation.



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



%% Test 1 - Analytical solutions

% Two-node graph with self-connections.
A = [
    2 1;
    1 3
    ];

% Weighted degrees: 3 and 4.
% Sum of weighted degrees: 7.

ExpectedLaplacian = [
     1 -1;
    -1  1
    ];

ExpectedNormalized = [
     1/3         -1/sqrt(12);
    -1/sqrt(12)   1/4
    ];

ExpectedAdjacency = A;

ExpectedModularity = [
     5/7 -5/7;
    -5/7  5/7
    ];

ExpectedDiffusion = [
    2/3          1/sqrt(12);
    1/sqrt(12)   3/4
    ];

Expected = {
    ExpectedLaplacian
    ExpectedNormalized
    ExpectedAdjacency
    ExpectedModularity
    ExpectedDiffusion
    };

for m = 1:5

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,Methods{m},Alphas(m));

    assert(max(abs(G-Expected{m}),[],'all') < Tolerance);

    CheckOperator(A,G,Info,Methods{m},Alphas(m), ...
        SpectralTolerance);
end

disp('Test 1 passed: analytical solutions.');



%% Test 2 - Independent diffusion normalization

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

d = sum(A,2);

DiffusionAlphas = [0,0.25,0.5,0.75,1];

for a = 1:numel(DiffusionAlphas)

    Alpha = DiffusionAlphas(a);

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,'diffusion',Alpha);

    % Independently construct the normalized affinity using
    % explicit diagonal matrix multiplication.
    D_Alpha = diag(d.^(-Alpha));

    W = D_Alpha*A*D_Alpha;

    q = sum(W,2);

    Q_InvSqrt = diag(1./sqrt(q));

    Q_Sqrt = diag(sqrt(q));

    % Independently construct the Markov operator.
    P = diag(1./q)*W;

    % Verify row-stochasticity.
    assert(max(abs(sum(P,2)-1)) < Tolerance);

    % Verify symmetric conjugacy.
    G_Expected = Q_Sqrt*P*Q_InvSqrt;

    assert(max(abs(G-G_Expected),[],'all') < Tolerance);

    % Verify diffusion metadata.
    assert(max(abs(Info.DiffusionDegree-q)) < Tolerance);

    assert(max(abs(Info.RightEigenvectorScale- ...
        1./sqrt(q))) < Tolerance);

    % Verify the recovery of right eigenvectors of P.
    [U,E] = eig(G);

    V = Info.RightEigenvectorScale.*U;

    Residual = norm(P*V-V*E,'fro') / ...
        max(norm(V,'fro'),eps);

    assert(Residual < Tolerance);

    CheckOperator(A,G,Info,'diffusion',Alpha, ...
        SpectralTolerance);
end

disp('Test 2 passed: independent diffusion normalization.');



%% Test 3 - Normalized Laplacian and diffusion equivalence

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

Ln = GSPTB_ComputeGraphOperator(A,'normalized');

S0 = GSPTB_ComputeGraphOperator(A,'diffusion',0);

R = size(A,1);

% Operator-level equivalence.
assert(max(abs(Ln+S0-eye(R)),[],'all') < Tolerance);

% Eigenvalue-level equivalence.
Lambda = sort(eig(Ln),'ascend');

Mu = sort(eig(S0),'descend');

assert(max(abs(Lambda+Mu-1)) < Tolerance);

% Default and empty Alpha must correspond to Alpha = 0.
[G_Default,Info_Default] = ...
    GSPTB_ComputeGraphOperator(A,'diffusion');

[G_Empty,Info_Empty] = ...
    GSPTB_ComputeGraphOperator(A,'diffusion',[]);

[G_Zero,Info_Zero] = ...
    GSPTB_ComputeGraphOperator(A,'diffusion',0);

assert(isequal(G_Default,G_Zero));

assert(isequal(G_Empty,G_Zero));

assert(isequaln(Info_Default,Info_Zero));

assert(isequaln(Info_Empty,Info_Zero));

disp('Test 3 passed: normalized Laplacian-diffusion equivalence.');



%% Test 4 - Self-connections

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

A_NoDiagonal = A-diag(diag(A));

for m = 1:NumOperators

    G = GSPTB_ComputeGraphOperator( ...
        A,Methods{m},Alphas(m));

    G_NoDiagonal = GSPTB_ComputeGraphOperator( ...
        A_NoDiagonal,Methods{m},Alphas(m));

    Difference = norm(G-G_NoDiagonal,'fro');

    if strcmp(Methods{m},'laplacian')

        % Self-connections cancel in D-A.
        assert(Difference < Tolerance);

    else

        % Self-connections affect the other operators
        % for this particular synthetic example.
        assert(Difference > Tolerance);
    end
end

% A graph consisting exclusively of self-connections.
A = diag([1,2,3]);

R = size(A,1);

G = GSPTB_ComputeGraphOperator(A,'laplacian');

assert(isequal(G,zeros(R)));

G = GSPTB_ComputeGraphOperator(A,'normalized');

assert(max(abs(G),[],'all') < Tolerance);

G = GSPTB_ComputeGraphOperator(A,'adjacency');

assert(isequal(G,A));

for Alpha = [0,0.5,1]

    G = GSPTB_ComputeGraphOperator(A,'diffusion',Alpha);

    assert(max(abs(G-eye(R)),[],'all') < Tolerance);
end

disp('Test 4 passed: treatment of self-connections.');



%% Test 5 - Zero-degree nodes and disconnected graphs

% One connected pair and one zero-degree node.
A = [
    0 2 0;
    2 0 0;
    0 0 0
    ];

% These operators permit zero-degree nodes.
ValidMethods = {'laplacian','adjacency','modularity'};

for m = 1:numel(ValidMethods)

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,ValidMethods{m});

    assert(all(G(3,:) == 0));

    assert(all(G(:,3) == 0));

    CheckOperator(A,G,Info,ValidMethods{m},0, ...
        SpectralTolerance);
end

% These operators require strictly positive degrees.
AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'normalized'),'positive degrees');

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'diffusion',0),'positive degrees');

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'diffusion',0.5),'positive degrees');

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'diffusion',1),'positive degrees');

% Entirely zero adjacency matrix.
A = zeros(3);

G = GSPTB_ComputeGraphOperator(A,'laplacian');

assert(isequal(G,zeros(3)));

G = GSPTB_ComputeGraphOperator(A,'adjacency');

assert(isequal(G,zeros(3)));

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'modularity'),'Graph has no edges');

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'normalized'),'positive degrees');

AssertError(@() GSPTB_ComputeGraphOperator( ...
    A,'diffusion'),'positive degrees');

% Disconnected graph with strictly positive degrees.
A = [
    0 2 0 0;
    2 0 0 0;
    0 0 0 3;
    0 0 3 0
    ];

% All seven configurations must accept this graph.
for m = 1:NumOperators

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,Methods{m},Alphas(m));

    CheckOperator(A,G,Info,Methods{m},Alphas(m), ...
        SpectralTolerance);
end

% Two connected components imply two zero eigenvalues
% for the normalized Laplacian.
G = GSPTB_ComputeGraphOperator(A,'normalized');

assert(nnz(abs(eig(G)) < SpectralTolerance) == 2);

% The corresponding diffusion operator has two
% eigenvalues equal to one.
G = GSPTB_ComputeGraphOperator(A,'diffusion');

assert(nnz(abs(eig(G)-1) < SpectralTolerance) == 2);

disp('Test 5 passed: zero-degree and disconnected graphs.');



%% Test 6 - Uniform positive rescaling

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

ScaleFactors = [1e-6,0.1,2,10,1e6];

for m = 1:NumOperators

    Method = Methods{m};

    Alpha = Alphas(m);

    G = GSPTB_ComputeGraphOperator(A,Method,Alpha);

    for s = 1:numel(ScaleFactors)

        c = ScaleFactors(s);

        G_Scaled = GSPTB_ComputeGraphOperator( ...
            c*A,Method,Alpha);

        switch Method

            case {'laplacian','adjacency','modularity'}

                % These operators scale linearly with A.
                Expected = c*G;

            case {'normalized','diffusion'}

                % These operators are invariant to uniform
                % positive rescaling of A.
                Expected = G;
        end

        RelativeDifference = ...
            norm(G_Scaled-Expected,'fro') / ...
            max(norm(Expected,'fro'),eps);

        assert(RelativeDifference < Tolerance);
    end
end

disp('Test 6 passed: weight rescaling properties.');



%% Test 7 - Input preparation and interface

A = [
    1 2 3;
    2 0 4;
    3 4 2
    ];

A_NearSymmetric = A;

A_NearSymmetric(1,2) = ...
    A_NearSymmetric(1,2)+1e-12;

A_Symmetric = (A_NearSymmetric+A_NearSymmetric.')/2;

Precisions = {'single','double'};

for m = 1:NumOperators

    Method = Methods{m};

    Alpha = Alphas(m);

    % Input symmetrization.
    [G1,Info1] = GSPTB_ComputeGraphOperator( ...
        A_NearSymmetric,Method,Alpha);

    [G2,Info2] = GSPTB_ComputeGraphOperator( ...
        A_Symmetric,Method,Alpha);

    assert(isequal(G1,G2));

    assert(isequaln(Info1,Info2));

    % Case-insensitive method names.
    [G1,Info1] = GSPTB_ComputeGraphOperator( ...
        A,upper(Method),Alpha);

    [G2,Info2] = GSPTB_ComputeGraphOperator( ...
        A,Method,Alpha);

    assert(isequal(G1,G2));

    assert(isequaln(Info1,Info2));

    % Preserve the original behavior for each precision.
    for p = 1:numel(Precisions)

        A_Current = cast(A,Precisions{p});

        [G_Original,Info_Original] = ...
            GSPTB_ComputeGraphOperator_Original( ...
                A_Current,Method,Alpha);

        [G_Revised,Info_Revised] = ...
            GSPTB_ComputeGraphOperator( ...
                A_Current,Method,Alpha);

        assert(strcmp(class(G_Original),class(G_Revised)));

        assert(isequal(G_Original,G_Revised));

        assert(isequaln(Info_Original,Info_Revised));

        assert(isequal(fieldnames(Info_Original), ...
            fieldnames(Info_Revised)));
    end

    % Alpha is stored but does not affect nondiffusion
    % operators.
    if ~strcmp(Method,'diffusion')

        [G1,Info1] = GSPTB_ComputeGraphOperator( ...
            A,Method,0);

        [G2,Info2] = GSPTB_ComputeGraphOperator( ...
            A,Method,1);

        assert(isequal(G1,G2));

        assert(Info1.Alpha == 0);

        assert(Info2.Alpha == 1);
    end
end

% Unambiguous abbreviated method names.
[G1,Info1] = GSPTB_ComputeGraphOperator(A,'norm');

[G2,Info2] = GSPTB_ComputeGraphOperator(A,'normalized');

assert(isequal(G1,G2));

assert(isequaln(Info1,Info2));

disp('Test 7 passed: input preparation and interface.');



%% Test 8 - Invalid inputs

A = [
    0 1;
    1 0
    ];

InvalidCalls = {
    @() GSPTB_ComputeGraphOperator([],'laplacian');
    @() GSPTB_ComputeGraphOperator(ones(3,4),'laplacian');
    @() GSPTB_ComputeGraphOperator([0 1;2 0],'laplacian');
    @() GSPTB_ComputeGraphOperator([0 -1;-1 0],'laplacian');
    @() GSPTB_ComputeGraphOperator([0 Inf;Inf 0],'laplacian');
    @() GSPTB_ComputeGraphOperator([0 NaN;NaN 0],'laplacian');
    @() GSPTB_ComputeGraphOperator([0 1i;1i 0],'laplacian');
    @() GSPTB_ComputeGraphOperator(ones(2,2,2),'laplacian');
    @() GSPTB_ComputeGraphOperator(uint8(A),'laplacian');
    @() GSPTB_ComputeGraphOperator('invalid','laplacian');
    @() GSPTB_ComputeGraphOperator(A,'unknown');
    @() GSPTB_ComputeGraphOperator(A,'diffusion',-0.1);
    @() GSPTB_ComputeGraphOperator(A,'diffusion',1.1);
    @() GSPTB_ComputeGraphOperator(A,'diffusion',NaN);
    @() GSPTB_ComputeGraphOperator(A,'diffusion',Inf);
    @() GSPTB_ComputeGraphOperator(A,'diffusion',[0,1]);
    @() GSPTB_ComputeGraphOperator(A,'diffusion',1i);
    @() GSPTB_ComputeGraphOperator(A,'laplacian',2)
    };

for c = 1:numel(InvalidCalls)

    AssertError(InvalidCalls{c},'');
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

Dimensions = [NumSubjects,NumOperators];

ExactMatch = false(Dimensions);

ExactInfoMatch = false(Dimensions);

ExactFieldOrder = false(Dimensions);

MaxAbsDifference = nan(Dimensions);

SymmetryError = nan(Dimensions);

MinEigenvalue = nan(Dimensions);

MaxEigenvalue = nan(Dimensions);

NullVectorError = nan(Dimensions);

MarkovRowSumError = nan(Dimensions);

MarkovConjugacyError = nan(Dimensions);

DiffusionDegreeError = nan(Dimensions);

ComplementOperatorError = nan(NumSubjects,1);

ComplementEigenvalueError = nan(NumSubjects,1);

for s = 1:NumSubjects

    A = Adj{s};

    R = size(A,1);

    for m = 1:NumOperators

        Method = Methods{m};

        Alpha = Alphas(m);

        % Original implementation.
        [G_Original,Info_Original] = ...
            GSPTB_ComputeGraphOperator_Original( ...
                A,Method,Alpha);

        % Revised implementation.
        [G,Info] = GSPTB_ComputeGraphOperator( ...
            A,Method,Alpha);

        % Exact numerical equivalence.
        ExactMatch(s,m) = isequal(G_Original,G);

        ExactInfoMatch(s,m) = isequaln(Info_Original,Info);

        ExactFieldOrder(s,m) = isequal( ...
            fieldnames(Info_Original),fieldnames(Info));

        MaxAbsDifference(s,m) = max( ...
            abs(G_Original-G),[],'all');

        assert(ExactMatch(s,m), ...
            'Operator mismatch: subject %d, %s.', ...
            s,Names{m});

        assert(ExactInfoMatch(s,m), ...
            'Metadata mismatch: subject %d, %s.', ...
            s,Names{m});

        assert(ExactFieldOrder(s,m));

        % Independently verify mathematical properties.
        Diagnostics = CheckOperator( ...
            A,G,Info,Method,Alpha,SpectralTolerance);

        SymmetryError(s,m) = Diagnostics.SymmetryError;

        MinEigenvalue(s,m) = Diagnostics.MinEigenvalue;

        MaxEigenvalue(s,m) = Diagnostics.MaxEigenvalue;

        NullVectorError(s,m) = Diagnostics.NullVectorError;

        MarkovRowSumError(s,m) = ...
            Diagnostics.MarkovRowSumError;

        MarkovConjugacyError(s,m) = ...
            Diagnostics.MarkovConjugacyError;

        DiffusionDegreeError(s,m) = ...
            Diagnostics.DiffusionDegreeError;

        % Retain the normalized Laplacian and Alpha = 0
        % diffusion operator for direct comparison.
        if strcmp(Method,'normalized')

            Ln = G;

            Lambda = Diagnostics.Eigenvalues;

        elseif strcmp(Method,'diffusion') && Alpha == 0

            S0 = G;

            Mu = Diagnostics.Eigenvalues;

        end

    end

    % Normalized Laplacian-diffusion correspondence.
    ComplementOperatorError(s) = ...
        max(abs(Ln+S0-eye(R)),[],'all');

    ComplementEigenvalueError(s) = ...
        max(abs(sort(Lambda,'ascend') + ...
                sort(Mu,'descend')-1));

    assert(ComplementOperatorError(s) < Tolerance);

    assert(ComplementEigenvalueError(s) < SpectralTolerance);

    if mod(s,100) == 0 || s == NumSubjects

        fprintf('Participant %d/%d completed.\n', ...
            s,NumSubjects);
    end
end

NumConfigurations = prod(Dimensions);

assert(all(ExactMatch,'all'));

assert(all(ExactInfoMatch,'all'));

assert(all(ExactFieldOrder,'all'));

fprintf('\nEmpirical equivalence summary:\n');

fprintf('Total configurations: %d\n',NumConfigurations);

fprintf('Exact operator matches: %d/%d\n', ...
    nnz(ExactMatch),NumConfigurations);

fprintf('Exact metadata matches: %d/%d\n', ...
    nnz(ExactInfoMatch),NumConfigurations);

fprintf('Exact metadata field order: %d/%d\n', ...
    nnz(ExactFieldOrder),NumConfigurations);

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all'));

disp('Test 9 passed: full-cohort empirical equivalence.');



%% 10. Empirical characterization

Summary = table( ...
    string(Names(:)), ...
    sum(ExactMatch,1).', ...
    max(SymmetryError,[],1).', ...
    min(MinEigenvalue,[],1).', ...
    max(MaxEigenvalue,[],1).', ...
    max(NullVectorError,[],1,'omitnan').', ...
    max(MarkovRowSumError,[],1,'omitnan').', ...
    max(MarkovConjugacyError,[],1,'omitnan').', ...
    max(DiffusionDegreeError,[],1,'omitnan').', ...
    'VariableNames',{ ...
        'Operator', ...
        'NumExactMatches', ...
        'MaxSymmetryError', ...
        'MinEigenvalue', ...
        'MaxEigenvalue', ...
        'MaxNullVectorError', ...
        'MaxMarkovRowSumError', ...
        'MaxMarkovConjugacyError', ...
        'MaxDiffusionDegreeError'});

disp(Summary);

fprintf('\nNormalized Laplacian-diffusion correspondence:\n');

fprintf('Maximum operator complement error: %.16g\n', ...
    max(ComplementOperatorError));

fprintf('Maximum eigenvalue complement error: %.16g\n', ...
    max(ComplementEigenvalueError));

disp('All graph operator validation tests passed.');



%% Local functions

function AssertError(FunctionHandle,ExpectedMessage)

    ErrorDetected = false;

    try

        FunctionHandle();

    catch ME

        ErrorDetected = isempty(ExpectedMessage) || ...
            contains(ME.message,ExpectedMessage);
    end

    assert(ErrorDetected,'Expected error was not detected.');
end


function Diagnostics = CheckOperator( ...
    A,G,Info,Method,Alpha,Tolerance)

    R = size(A,1);

    % Reproduce the input preparation convention.
    A = (A+A.')/2;

    d = sum(A,2);

    D = diag(d);

    % General matrix properties.
    assert(isequal(size(G),[R,R]));

    assert(isreal(G));

    assert(all(isfinite(G),'all'));

    assert(isequal(G,G.'));

    % General metadata.
    assert(strcmp(Info.Method,Method));

    assert(Info.Alpha == Alpha);

    assert(isequal(Info.Degree,d));

    % Initialize diagnostics.
    Diagnostics = struct();

    Diagnostics.SymmetryError = ...
        max(abs(G-G.'),[],'all');

    Eigenvalues = eig(G);

    Diagnostics.Eigenvalues = Eigenvalues;

    Diagnostics.MinEigenvalue = min(Eigenvalues);

    Diagnostics.MaxEigenvalue = max(Eigenvalues);

    Diagnostics.NullVectorError = NaN;

    Diagnostics.MarkovRowSumError = NaN;

    Diagnostics.MarkovConjugacyError = NaN;

    Diagnostics.DiffusionDegreeError = NaN;

    % Operator-specific checks.
    switch Method

        case 'laplacian'

            assert(strcmp(Info.Order,'ascend'));

            % Independent operator definition.
            Expected = D-A;

            CheckRelativeDifference(G,Expected,Tolerance);

            % Positive semidefiniteness.
            assert(min(Eigenvalues) >= ...
                -Tolerance*max(1,norm(G,'fro')));

            % Constant null vector.
            Diagnostics.NullVectorError = ...
                RelativeResidual(G,ones(R,1),0);

        case 'normalized'

            assert(strcmp(Info.Order,'ascend'));

            assert(all(d > 0));

            % Independent matrix multiplication formulation.
            D_InvSqrt = diag(1./sqrt(d));

            Expected = D_InvSqrt*(D-A)*D_InvSqrt;

            CheckRelativeDifference(G,Expected,Tolerance);

            % The normalized Laplacian spectrum is in [0,2].
            assert(min(Eigenvalues) >= -Tolerance);

            assert(max(Eigenvalues) <= 2+Tolerance);

            % Degree-weighted constant null vector.
            Diagnostics.NullVectorError = ...
                RelativeResidual(G,sqrt(d),0);

        case 'adjacency'

            assert(strcmp(Info.Order,'descend'));

            assert(isequal(G,A));

            % The spectral radius cannot exceed the maximum
            % absolute row sum.
            assert(max(abs(Eigenvalues)) <= ...
                max(d)+Tolerance*max(1,max(d)));

        case 'modularity'

            assert(strcmp(Info.Order,'descend'));

            assert(sum(d) > 0);

            % Independent expression using normalized degrees.
            Expected = A-d*(d.'/sum(d));

            CheckRelativeDifference(G,Expected,Tolerance);

            % Constant null vector.
            Diagnostics.NullVectorError = ...
                RelativeResidual(G,ones(R,1),0);

        case 'diffusion'

            assert(strcmp(Info.Order,'descend'));

            assert(all(d > 0));

            % Independent construction using diagonal matrices.
            D_Alpha = diag(d.^(-Alpha));

            W = D_Alpha*A*D_Alpha;

            q = sum(W,2);

            assert(all(q > 0));

            Q_Sqrt = diag(sqrt(q));

            Q_InvSqrt = diag(1./sqrt(q));

            P = diag(1./q)*W;

            Expected = Q_InvSqrt*W*Q_InvSqrt;

            CheckRelativeDifference(G,Expected,Tolerance);

            % The symmetric diffusion operator has real
            % eigenvalues between -1 and 1.
            assert(min(Eigenvalues) >= -1-Tolerance);

            assert(max(Eigenvalues) <= 1+Tolerance);

            assert(abs(max(Eigenvalues)-1) < Tolerance);

            % The shifted operator G-I has sqrt(q)
            % as a null-space vector.
            Diagnostics.NullVectorError = ...
                RelativeResidual(G,sqrt(q),1);

            % Diffusion metadata.
            Diagnostics.DiffusionDegreeError = ...
                norm(Info.DiffusionDegree-q) / ...
                max(norm(q),eps);

            assert(Diagnostics.DiffusionDegreeError < Tolerance);

            CheckRelativeDifference( ...
                Info.RightEigenvectorScale, ...
                1./sqrt(q),Tolerance);

            % Markov row-stochasticity.
            Diagnostics.MarkovRowSumError = ...
                max(abs(sum(P,2)-1));

            assert(Diagnostics.MarkovRowSumError < Tolerance);

            % Symmetric conjugacy.
            G_Conjugate = Q_Sqrt*P*Q_InvSqrt;

            Diagnostics.MarkovConjugacyError = ...
                norm(G-G_Conjugate,'fro') / ...
                max(norm(G,'fro'),eps);

            assert(Diagnostics.MarkovConjugacyError < Tolerance);
    end

    % Verify the appropriate null-space or eigenvector
    % property whenever applicable.
    if isfinite(Diagnostics.NullVectorError)

        assert(Diagnostics.NullVectorError < Tolerance);
    end

    % Diffusion-specific fields must not be present
    % for other operators.
    if ~strcmp(Method,'diffusion')

        assert(~isfield(Info,'DiffusionDegree'));

        assert(~isfield(Info,'RightEigenvectorScale'));
    end
end


function Error = RelativeResidual(G,v,Lambda)

    Error = norm(G*v-Lambda*v) / ...
        max(norm(v),eps);
end


function CheckRelativeDifference(X,Y,Tolerance)

    Difference = norm(X-Y,'fro') / ...
        max(norm(Y,'fro'),eps);

    assert(Difference < Tolerance);
end
