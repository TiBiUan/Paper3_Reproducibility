%% Validation of GSPTB_SparsifyAffinityMatrix
%
% Purpose:
%   Validate the three affinity sparsification procedures,
%   their graph diagnostics, density selection, connectivity
%   properties, and equivalence with the original implementation.



%% 1. Initialization

Methods = {'global','knn','mst'};

Kernels = {'gaussian','cosine','pearson','spearman'};

Densities = [0.1,0.2,0.3,0.4];

Tolerance = 1e-12;

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');

% Synthetic complete weighted graph.
W = [
    0 9 8 1;
    9 0 7 2;
    8 7 0 3;
    1 2 3 0
    ];

n = size(W,1);

NumPossible = n*(n-1)/2;



%% Test 1 - Global thresholding

[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.5,'global');

% The three strongest edges form a triangle.
Expected = [
    0 9 8 0;
    9 0 7 0;
    8 7 0 0;
    0 0 0 0
    ];

assert(isequal(Ws,Expected));

assert(Info.NumRetained == 3);

assert(Info.NumPossible == 6);

assert(Info.AchievedDensity == 0.5);

assert(Info.NumComponents == 2);

assert(Info.NumIsolated == 1);

assert(Info.MinDegree == 0);

assert(Info.MaxDegree == 2);

assert(Info.MeanDegree == 1.5);

assert(isnan(Info.K));

% Default method.
[Ws_Default,Info_Default] = ...
    GSPTB_SparsifyAffinityMatrix(W,0.5);

assert(isequal(Ws,Ws_Default));

assert(isequaln(Info,Info_Default));

disp('Test 1 passed: global thresholding.');



%% Test 2 - kNN selection

% At k = 1, the selected directed edges are:
% 1 -> 2
% 2 -> 1
% 3 -> 1
% 4 -> 3
%
% Their union contains three undirected edges.

Expected = [
    0 9 8 0;
    9 0 0 0;
    8 0 0 3;
    0 0 3 0
    ];

[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.5,'knn');

assert(isequal(Ws,Expected));

assert(Info.K == 1);

assert(Info.NumRetained == 3);

assert(Info.AchievedDensity == 0.5);

assert(Info.NumComponents == 1);

assert(Info.NumIsolated == 0);

assert(Info.MinDegree == 1);

assert(Info.MaxDegree == 2);

assert(Info.MeanDegree == 1.5);

% Approximate density attainment.
[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.55,'knn');

assert(isequal(Ws,Expected));

assert(Info.K == 1);

assert(Info.AchievedDensity == 0.5);

% Equal discrepancy between k = 0 and k = 1.
[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.25,'knn');

assert(Info.K == 0);

assert(isequal(Ws,zeros(n)));

disp('Test 2 passed: kNN selection and density matching.');



%% Test 3 - Maximum spanning tree construction

% The maximum spanning tree consists of edges
% (1,2), (1,3), and (3,4), with total weight 20.

ExpectedTree = [
    0 9 8 0;
    9 0 0 0;
    8 0 0 3;
    0 0 3 0
    ];

[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.5,'mst');

assert(isequal(Ws,ExpectedTree));

assert(sum(Ws(:))/2 == 20);

assert(Info.NumRetained == n-1);

assert(Info.NumComponents == 1);

assert(Info.NumIsolated == 0);

assert(isnan(Info.K));

% Independently enumerate all possible three-edge subsets.
EdgeIndices = find(triu(true(n),1));

Candidates = nchoosek(EdgeIndices,n-1);

MaximumTreeWeight = -Inf;

for c = 1:size(Candidates,1)

    W_Candidate = zeros(n);

    W_Candidate(Candidates(c,:)) = W(Candidates(c,:));

    W_Candidate = W_Candidate+W_Candidate.';

    if max(conncomp(graph(W_Candidate))) == 1

        MaximumTreeWeight = max(MaximumTreeWeight, ...
            sum(W_Candidate(:))/2);
    end
end

assert(sum(Ws(:))/2 == MaximumTreeWeight);

% Add the strongest remaining edge, (2,3).
Expected = ExpectedTree;

Expected(2,3) = 7;

Expected(3,2) = 7;

[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,4/6,'mst');

assert(isequal(Ws,Expected));

assert(Info.NumRetained == 4);

assert(Info.NumComponents == 1);

% Feasibility is based on rounded edge count.
[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.49,'mst');

assert(isequal(Ws,ExpectedTree));

assert(Info.AchievedDensity == 0.5);

disp('Test 3 passed: maximum spanning tree construction.');



%% Test 4 - Tied affinity values

W_Tied = ones(4)-eye(4);

% Global thresholding: ascending linear index.
Expected = zeros(4);

Expected(1,2) = 1;

Expected(1,3) = 1;

Expected = Expected+Expected.';

Ws = GSPTB_SparsifyAffinityMatrix(W_Tied,2/6,'global');

assert(isequal(Ws,Expected));

% kNN: stable row-wise sorting.
Expected = [
    0 1 1 1;
    1 0 0 0;
    1 0 0 0;
    1 0 0 0
    ];

[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W_Tied,0.5,'knn');

assert(isequal(Ws,Expected));

assert(Info.K == 1);

% MST: compare with the original implementation rather than
% imposing a particular choice among equally optimal trees.
[Ws,Info] = GSPTB_SparsifyAffinityMatrix(W_Tied,0.5,'mst');

[Ws_Original,Info_Original] = ...
    GSPTB_SparsifyAffinityMatrix_Original(W_Tied,0.5,'mst');

assert(isequal(Ws,Ws_Original));

assert(isequaln(Info,Info_Original));

assert(Info.NumComponents == 1);

assert(Info.NumRetained == 3);

assert(sum(Ws(:))/2 == 3);

disp('Test 4 passed: tied affinity values.');



%% Test 5 - Insufficient positive support

% Connected graph with only three positive edges.
W_Sparse = [
    0 2 0 0;
    2 0 3 0;
    0 3 0 4;
    0 0 4 0
    ];

for m = 1:numel(Methods)

    [Ws,Info] = GSPTB_SparsifyAffinityMatrix( ...
        W_Sparse,1,Methods{m});

    assert(isequal(Ws,W_Sparse));

    assert(Info.NumRetained == 3);

    assert(Info.AchievedDensity == 0.5);

    assert(Info.NumComponents == 1);
end

% Disconnected graph.
W_Disconnected = [
    0 2 0 0;
    2 0 0 0;
    0 0 0 3;
    0 0 3 0
    ];

for m = 1:2

    [Ws,Info] = GSPTB_SparsifyAffinityMatrix( ...
        W_Disconnected,1,Methods{m});

    assert(isequal(Ws,W_Disconnected));

    assert(Info.NumComponents == 2);
end

AssertError(@() GSPTB_SparsifyAffinityMatrix( ...
    W_Disconnected,1,'mst'),'disconnected');

% Entirely zero graph.
for m = 1:2

    [Ws,Info] = GSPTB_SparsifyAffinityMatrix( ...
        zeros(n),1,Methods{m});

    assert(isequal(Ws,zeros(n)));

    assert(Info.NumRetained == 0);

    assert(Info.NumComponents == n);

    assert(Info.NumIsolated == n);
end

disp('Test 5 passed: insufficient positive support.');



%% Test 6 - Output properties and input preparation

W_Diagonal = W+diag([10,20,30,40]);

W_NearSymmetric = W;

W_NearSymmetric(1,2) = W_NearSymmetric(1,2)+1e-12;

W_Symmetric = (W_NearSymmetric+W_NearSymmetric.')/2;

for m = 1:numel(Methods)

    Method = Methods{m};

    [Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0.5,Method);

    CheckOutput(W,Ws,Info,Tolerance);

    % Diagonal invariance.
    [Ws_Diagonal,Info_Diagonal] = ...
        GSPTB_SparsifyAffinityMatrix(W_Diagonal,0.5,Method);

    assert(isequal(Ws,Ws_Diagonal));

    assert(isequaln(Info,Info_Diagonal));

    % Symmetry tolerance.
    [Ws1,Info1] = GSPTB_SparsifyAffinityMatrix( ...
        W_NearSymmetric,0.5,Method);

    [Ws2,Info2] = GSPTB_SparsifyAffinityMatrix( ...
        W_Symmetric,0.5,Method);

    assert(isequal(Ws1,Ws2));

    assert(isequaln(Info1,Info2));

    % Single-precision input.
    Ws_Single = GSPTB_SparsifyAffinityMatrix( ...
        single(W),0.5,Method);

    assert(isa(Ws_Single,'double'));

    assert(isequal(Ws,Ws_Single));

    % Case-insensitive method names.
    Ws_Uppercase = GSPTB_SparsifyAffinityMatrix( ...
        W,0.5,upper(Method));

    assert(isequal(Ws,Ws_Uppercase));

    % Complete graph at density one.
    Ws_Full = GSPTB_SparsifyAffinityMatrix(W,1,Method);

    assert(isequal(Ws_Full,W));
end

% Empty graphs at density zero.
for m = 1:2

    [Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,0,Methods{m});

    assert(isequal(Ws,zeros(n)));

    assert(Info.NumIsolated == n);
end

disp('Test 6 passed: output properties and input preparation.');



%% Test 7 - Invalid inputs

W_Asymmetric = W;

W_Asymmetric(1,2) = 5;

W_Negative = W;

W_Negative(1,2) = -1;

W_Nonfinite = W;

W_Nonfinite(1,2) = Inf;

InvalidCalls = {
    @() GSPTB_SparsifyAffinityMatrix(W,-0.1,'global');
    @() GSPTB_SparsifyAffinityMatrix(W,1.1,'global');
    @() GSPTB_SparsifyAffinityMatrix(W,NaN,'global');
    @() GSPTB_SparsifyAffinityMatrix(W,[0.1,0.2],'global');
    @() GSPTB_SparsifyAffinityMatrix(W,0.5,'unknown');
    @() GSPTB_SparsifyAffinityMatrix(W_Asymmetric,0.5,'global');
    @() GSPTB_SparsifyAffinityMatrix(W_Negative,0.5,'global');
    @() GSPTB_SparsifyAffinityMatrix(W_Nonfinite,0.5,'global');
    @() GSPTB_SparsifyAffinityMatrix(ones(3,4),0.5,'global');
    @() GSPTB_SparsifyAffinityMatrix(1,0.5,'global');
    @() GSPTB_SparsifyAffinityMatrix(W,0.1,'mst')
    };

for c = 1:numel(InvalidCalls)

    AssertError(InvalidCalls{c},'');
end

fprintf('Test 7 passed: %d invalid inputs rejected.\n', ...
    numel(InvalidCalls));



%% Test 8 - Empirical equivalence

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

% Select ten participants from the configured cohort.
NumParticipants = 10;

Selected = randperm(numel(Cfg.Data.ToLoad),NumParticipants);

Data.SubjectIndices = Loaded.Subject_Indices( ...
    Cfg.Data.ToLoad(Selected));

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

NumKernels = numel(Kernels);

NumMethods = numel(Methods);

NumDensities = numel(Densities);

Dimensions = [NumParticipants,NumKernels, ...
    NumMethods,NumDensities];

ExactMatch = false(Dimensions);

ExactInfoMatch = false(Dimensions);

MatchingError = false(Dimensions);

MaxAbsDifference = nan(Dimensions);

AchievedDensity = nan(Dimensions);

NumComponents = nan(Dimensions);

NumIsolated = nan(Dimensions);

SelectedK = nan(Dimensions);

for s = 1:NumParticipants

    for k = 1:NumKernels

        W = GSPTB_ComputeAffinityMatrix(Adj{s},Kernels{k});

        for m = 1:NumMethods

            for d = 1:NumDensities

                Density = Densities(d);

                Method = Methods{m};

                % Evaluate the original implementation.
                OriginalError = [];

                try

                    [Ws_Original,Info_Original] = ...
                        GSPTB_SparsifyAffinityMatrix_Original( ...
                            W,Density,Method);

                catch ME

                    OriginalError = ME;
                end

                % Evaluate the revised implementation.
                RevisedError = [];

                try

                    [Ws_Revised,Info_Revised] = ...
                        GSPTB_SparsifyAffinityMatrix( ...
                            W,Density,Method);

                catch ME

                    RevisedError = ME;
                end

                % Both implementations must either succeed or fail.
                assert(isempty(OriginalError) == ...
                    isempty(RevisedError));

                if ~isempty(OriginalError)

                    % Permit only expected MST feasibility errors.
                    assert(strcmp(Method,'mst'));

                    ExpectedError = ...
                        contains(OriginalError.message, ...
                            'disconnected') || ...
                        contains(OriginalError.message, ...
                            'minimum required');

                    assert(ExpectedError);

                    assert(strcmp(OriginalError.message, ...
                        RevisedError.message));

                    MatchingError(s,k,m,d) = true;

                    continue
                end

                % Compare successful outputs exactly.
                ExactMatch(s,k,m,d) = ...
                    isequal(Ws_Original,Ws_Revised);

                ExactInfoMatch(s,k,m,d) = ...
                    isequaln(Info_Original,Info_Revised);

                MaxAbsDifference(s,k,m,d) = ...
                    max(abs(Ws_Original-Ws_Revised),[],'all');

                assert(ExactMatch(s,k,m,d));

                assert(ExactInfoMatch(s,k,m,d));

                % Independently verify output properties.
                CheckOutput(W,Ws_Revised,Info_Revised,Tolerance);

                assert(strcmp(Info_Revised.Method,Method));

                assert(Info_Revised.RequestedDensity == Density);

                NumPossible = size(W,1)*(size(W,1)-1)/2;

                NumRequested = round(Density*NumPossible);

                NumAvailable = nnz(triu(W,1));

                if strcmp(Method,'global') || strcmp(Method,'mst')

                    assert(Info_Revised.NumRetained == ...
                        min(NumRequested,NumAvailable));
                end

                if strcmp(Method,'mst')

                    assert(Info_Revised.NumComponents == 1);

                    assert(Info_Revised.NumIsolated == 0);
                end

                % Store graph characteristics.
                AchievedDensity(s,k,m,d) = ...
                    Info_Revised.AchievedDensity;

                NumComponents(s,k,m,d) = ...
                    Info_Revised.NumComponents;

                NumIsolated(s,k,m,d) = ...
                    Info_Revised.NumIsolated;

                SelectedK(s,k,m,d) = Info_Revised.K;
            end
        end
    end

    fprintf('Participant %d/%d completed.\n', ...
        s,NumParticipants);
end

NumConfigurations = prod(Dimensions);

NumSuccessful = nnz(ExactMatch);

NumMatchingErrors = nnz(MatchingError);

assert(NumSuccessful+NumMatchingErrors == NumConfigurations);

fprintf('\nEmpirical validation summary:\n');

fprintf('Total configurations: %d\n',NumConfigurations);

fprintf('Exact matrix matches: %d/%d\n', ...
    NumSuccessful,NumConfigurations-NumMatchingErrors);

fprintf('Exact diagnostic matches: %d/%d\n', ...
    nnz(ExactInfoMatch),NumSuccessful);

fprintf('Matching expected errors: %d\n',NumMatchingErrors);

fprintf('Maximum absolute difference: %.16g\n', ...
    max(MaxAbsDifference,[],'all','omitnan'));

disp('Test 8 passed: empirical equivalence.');



%% 9. Empirical graph characterization

% Summarize each kernel, sparsification method, and target density.
NumRows = NumKernels*NumMethods*NumDensities;

KernelName = strings(NumRows,1);

MethodName = strings(NumRows,1);

TargetDensity = nan(NumRows,1);

MeanAchievedDensity = nan(NumRows,1);

MaxDensityError = nan(NumRows,1);

NumDisconnected = zeros(NumRows,1);

MaxIsolatedNodes = nan(NumRows,1);

NumErrors = zeros(NumRows,1);

MeanK = nan(NumRows,1);

Row = 0;

for k = 1:NumKernels

    for m = 1:NumMethods

        for d = 1:NumDensities

            Row = Row+1;

            KernelName(Row) = string(Kernels{k});

            MethodName(Row) = string(Methods{m});

            TargetDensity(Row) = Densities(d);

            Values = AchievedDensity(:,k,m,d);

            MeanAchievedDensity(Row) = mean(Values,'omitnan');

            MaxDensityError(Row) = max( ...
                abs(Values-Densities(d)),[],'omitnan');

            NumDisconnected(Row) = ...
                nnz(NumComponents(:,k,m,d)>1);

            MaxIsolatedNodes(Row) = ...
                max(NumIsolated(:,k,m,d),[],'omitnan');

            NumErrors(Row) = nnz(MatchingError(:,k,m,d));

            MeanK(Row) = mean(SelectedK(:,k,m,d),'omitnan');

        end
    end
end

Summary = table(KernelName,MethodName,TargetDensity, ...
    MeanAchievedDensity,MaxDensityError,NumDisconnected, ...
    MaxIsolatedNodes,NumErrors,MeanK);

disp(Summary);

clear RestoreRNG

disp('All affinity sparsification validation tests passed.');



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


function CheckOutput(W,Ws,Info,Tolerance)

    n = size(W,1);

    % Matrix properties.
    assert(isequal(size(Ws),size(W)));

    assert(isa(Ws,'double'));

    assert(isreal(Ws));

    assert(all(isfinite(Ws),'all'));

    assert(all(Ws >= 0,'all'));

    assert(isequal(Ws,Ws.'));

    assert(all(diag(Ws) == 0));

    % Retained edges must preserve their original weights.
    Retained = Ws > 0;

    assert(all(W(Retained) > 0));

    assert(isequal(Ws(Retained),W(Retained)));

    % Independent graph diagnostics.
    NumPossible = n*(n-1)/2;

    NumRetained = nnz(triu(Ws,1));

    Degrees = sum(Ws > 0,2);

    Components = conncomp(graph(Ws));

    assert(Info.NumPossible == NumPossible);

    assert(Info.NumRetained == NumRetained);

    assert(Info.AchievedDensity == NumRetained/NumPossible);

    assert(Info.NumComponents == max(Components));

    assert(Info.NumIsolated == nnz(Degrees == 0));

    assert(Info.MinDegree == min(Degrees));

    assert(Info.MaxDegree == max(Degrees));

    assert(abs(Info.MeanDegree-mean(Degrees)) < Tolerance);

    if strcmp(Info.Method,'knn')

        assert(Info.K >= 0 && Info.K <= n-1);

        assert(Info.K == round(Info.K));

    else

        assert(isnan(Info.K));
    end
end
