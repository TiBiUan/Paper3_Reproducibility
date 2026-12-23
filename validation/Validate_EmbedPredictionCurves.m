%% Validate_EmbedPredictionCurves
%
% Description
% -----------
%   Validate Paper3_EmbedPredictionCurves using
%   analytically defined and synthetic harmonized
%   prediction curves.
%
%   Verify joint-session dissimilarities, classical
%   multidimensional scaling, embedding geometry,
%   eigenvalue diagnostics and cross-session
%   reproducibility measures.
%
%   Assess numerical equivalence to the historical
%   embedding implementation separately from
%   independent mathematical correctness.
%
% Notes
% -----
%   - Independent dissimilarity reconstruction does
%     not call GSPTB_ComputeCurveDissimilarity.
%
%   - Independent double centering uses row, column
%     and grand means rather than multiplication by
%     an explicit centering matrix.
%
%   - Embedding geometry is compared using Gram
%     matrices, distances and subspace projectors.
%
%   - Repeated eigenvalues are not required to
%     produce identical coordinate orientations.
%
%   - Historical numerical expressions are
%     reconstructed locally without plotting.
%
%   - Optional empirical verification requires a
%     saved consolidation output.
%
% Dependencies
% ------------
%   Paper3_EmbedPredictionCurves
%   GSPTB_ComputeCurveDissimilarity
%
%   Statistics and Machine Learning Toolbox:
%       corr



%% 1. Validation settings

clear;
clc;

ValidationTimer = tic;

Tol = 1e-12;

GeometryTol = 1e-10;

DistanceTol = 1e-7;

Stream = RandStream('mt19937ar','Seed',271828);

ValidationOpts = struct();

% Optional MAT file containing the consolidation
% output as a structure with Curves and
% ConfigurationMetadata fields.

ValidationOpts.EmpiricalFile = '';

NumMandatoryTests = 19;

NumTests = 20;

Metrics = {'mad','spearman'};

TestNames = [ ...
    "Output structure, metadata and defaults"; ...
    "Configuration selection and joint-feature exclusion"; ...
    "Joint-session stacking and axis identification"; ...
    "Independent dissimilarity reconstruction"; ...
    "Within-session and cross-session matrix extraction"; ...
    "Independent double-centering reconstruction"; ...
    "Analytic Euclidean embedding recovery"; ...
    "Eigenvalue ordering, classification and eigenspace recovery"; ...
    "Historical numerical and geometric equivalence"; ...
    "Session coordinates and configuration centroids"; ...
    "Cross-session reproducibility measures"; ...
    "Independent embedded-distance reconstruction"; ...
    "Stress and eigenvalue-mass diagnostics"; ...
    "Non-Euclidean dissimilarity matrices"; ...
    "Repeated eigenvalues and rotational ambiguity"; ...
    "Configuration and session ordering invariance"; ...
    "Identical curves and numerical precision"; ...
    "Invalid inputs and insufficient positive dimensions"; ...
    "Paper 3-sized embeddings and grid resolution"; ...
    "Optional empirical verification"];

Report = table( ...
    (1:NumTests)',TestNames, ...
    false(NumTests,1),false(NumTests,1), ...
    zeros(NumTests,1),zeros(NumTests,1), ...
    'VariableNames',{ ...
    'Test','Description','Executed','Passed', ...
    'NumChecks','MaxError'});

NumInvalidAttempted = 0;

NumInvalidRejected = 0;

NumEmpiricalEmbeddings = 0;



%% 2. Generate initial synthetic curves

K = 100;

C = 12;

[Curves,Metadata] = BuildSyntheticCurves( ...
    Stream,K,C);

fprintf('Joint-session prediction embedding validation\n');

fprintf('Spectral positions: %d\n',K);

fprintf('Configurations: %d\n',C);

fprintf('Joint observations: %d\n',2*C);

fprintf('Numerical tolerance: %.12g\n',Tol);

fprintf('Geometry tolerance: %.12g\n',GeometryTol);

fprintf('Distance tolerance: %.12g\n\n',DistanceTol);

InitialTimer = tic;

Outputs = cell(2,1);

for m = 1:2

    Outputs{m} = Paper3_EmbedPredictionCurves( ...
        Curves,Metadata,Metrics{m});
end

InitialAnalysisTime = toc(InitialTimer);

fprintf('Initial joint-session embeddings: ');

fprintf('%.4f seconds\n\n',InitialAnalysisTime);



%% 3. Test 1: Output structure and defaults

NumChecks = 0;

MaxError = 0;

RequiredFields = { ...
    'FormatVersion','Method', ...
    'NumSpectralPositions', ...
    'NumInputConfigurations', ...
    'NumConfigurations','NumObservations', ...
    'NumSessions','NumDirections', ...
    'NumEmbeddingDimensions', ...
    'SessionNames','DirectionNames', ...
    'OriginalIndices','ExcludedIndices', ...
    'Metadata','Direction'};

RequiredDirectionFields = { ...
    'Direction','OriginalIndices','Metadata', ...
    'DJoint','DSession','DMean','DCrossSession', ...
    'XYJoint','XYSession','XY', ...
    'SessionDisplacement','CrossSessionMAD', ...
    'CrossSessionDissimilarity', ...
    'CenteredGram','EmbeddedDistances', ...
    'Eigenvalues','EigenvalueTolerance', ...
    'PositiveEigenvalueCount', ...
    'NegativeEigenvalueCount', ...
    'ZeroEigenvalueCount', ...
    'NegativeEigenvalueFraction', ...
    'Stress1','PositiveVariance2D'};

for m = 1:2

    Out = Outputs{m};

    assert(all(isfield(Out,RequiredFields)));

    assert(Out.FormatVersion == 1);

    assert(strcmp(Out.Method,Metrics{m}));

    assert(Out.NumSpectralPositions == K);

    assert(Out.NumInputConfigurations == C);

    assert(Out.NumConfigurations == C);

    assert(Out.NumObservations == 2*C);

    assert(Out.NumSessions == 2);

    assert(Out.NumDirections == 2);

    assert(Out.NumEmbeddingDimensions == 2);

    assert(isequal(Out.SessionNames, ...
        {'REST1','REST2'}));

    assert(isequal(Out.DirectionNames, ...
        {'Low-pass','High-pass'}));

    assert(isequal(Out.OriginalIndices,(1:C)'));

    assert(isempty(Out.ExcludedIndices));

    assert(isequal(Out.Metadata,Metadata));

    assert(isequal(size(Out.Direction),[2,1]));

    assert(~isfield(Out,'Figure'));

    NumChecks = NumChecks+16+numel(RequiredFields);

    for d = 1:2

        R = Out.Direction(d);

        assert(all(isfield(R, ...
            RequiredDirectionFields)));

        assert(strcmp(R.Direction, ...
            Out.DirectionNames{d}));

        assert(isequal(R.Metadata,Metadata));

        assert(isequal(R.OriginalIndices,(1:C)'));

        assert(isequal(size(R.DJoint),[2*C,2*C]));

        assert(isequal(size(R.DSession),[C,C,2]));

        assert(isequal(size(R.DMean),[C,C]));

        assert(isequal(size(R.DCrossSession),[C,C]));

        assert(isequal(size(R.XYJoint),[2*C,2]));

        assert(isequal(size(R.XYSession),[C,2,2]));

        assert(isequal(size(R.XY),[C,2]));

        assert(isequal(size(R.Eigenvalues),[2*C,1]));

        assert(isa(R.DJoint,'double'));

        assert(isa(R.XYJoint,'double'));

        assert(isa(R.Eigenvalues,'double'));

        NumChecks = NumChecks+14+ ...
            numel(RequiredDirectionFields);
    end
end

Default = Paper3_EmbedPredictionCurves( ...
    Curves,Metadata);

[n,e] = CompareEmbedding( ...
    Default,Outputs{1},Tol,GeometryTol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Default = Paper3_EmbedPredictionCurves( ...
    Curves,Metadata,[]);

[n,e] = CompareEmbedding( ...
    Default,Outputs{1},Tol,GeometryTol);

NumChecks = NumChecks+n;

MaxError = max(MaxError,e);

Names = {'MAD',"MaD",'SPEARMAN',"Spearman"};

for q = 1:numel(Names)

    Actual = Paper3_EmbedPredictionCurves( ...
        Curves,Metadata,Names{q});

    if q <= 2

        Expected = Outputs{1};

    else

        Expected = Outputs{2};
    end

    [n,e] = CompareEmbedding( ...
        Actual,Expected,Tol,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

fprintf('Default metric: MAD.\n');

fprintf('No figures generated by production function.\n');

Report = RecordPass(Report,1,NumChecks,MaxError);



%% 4. Test 2: Configuration selection and exclusion

NumChecks = 0;

MaxError = 0;


%% 4.1. Insert joint configurations

JointCurves = NaN(K,C+3,2,2);

Retained = [1:3,5:8,10:C+2]';

Excluded = [4;9;C+3];

JointCurves(:,Retained,:,:) = Curves;

JointMetadata = Metadata( ...
    ones(C+3,1),:);

JointMetadata(Retained,:) = Metadata;

JointMetadata.Label(Excluded) = [ ...
    "Joint_A";"Joint_B";"Joint_C"];

JointMetadata.DirectionType(Excluded) = [ ...
    "Joint";"joint";"JOINT"];

JointMetadata.IsBaseline(Excluded) = false;

JointMetadata.ConfigurationID(Excluded) = [ ...
    "J01";"J02";"J03"];

for m = 1:2

    Actual = Paper3_EmbedPredictionCurves( ...
        JointCurves,JointMetadata,Metrics{m});

    assert(Actual.NumInputConfigurations == C+3);

    assert(Actual.NumConfigurations == C);

    assert(isequal(Actual.OriginalIndices,Retained));

    assert(isequal(Actual.ExcludedIndices,Excluded));

    assert(isequal(Actual.Metadata,Metadata));

    NumChecks = NumChecks+5;

    [n,e] = CompareEmbedding( ...
        Actual,Outputs{m},Tol,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    for d = 1:2

        assert(isequal( ...
            Actual.Direction(d).OriginalIndices, ...
            Retained));

        assert(isequal( ...
            Actual.Direction(d).Metadata,Metadata));

        NumChecks = NumChecks+2;
    end
end


%% 4.2. Perturb excluded joint configurations

Perturbed = JointCurves;

Perturbed(:,Excluded,:,1) = ...
    100*randn(Stream,K,3,2);

Perturbed(:,Excluded,:,2) = Inf;

for m = 1:2

    Actual = Paper3_EmbedPredictionCurves( ...
        Perturbed,JointMetadata,Metrics{m});

    [n,e] = CompareEmbedding( ...
        Actual,Outputs{m},Tol,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);
end

fprintf('Joint, joint and JOINT exclusions verified.\n');

fprintf('Excluded-curve perturbations have no effect.\n');

Report = RecordPass(Report,2,NumChecks,MaxError);



%% 5. Test 3: Joint-session stacking

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        for i = 1:2*C

            [ci,si] = ObservationIndex(i,C);

            for j = 1:2*C

                [cj,sj] = ObservationIndex(j,C);

                A = Curves(:,ci,si,d);

                B = Curves(:,cj,sj,d);

                if i == j

                    Expected = 0;

                else

                    Expected = IndependentPair( ...
                        A,B,Metrics{m});
                end

                [n,e] = CompareNumeric( ...
                    R.DJoint(i,j),Expected,Tol);

                NumChecks = NumChecks+n;

                MaxError = max(MaxError,e);
            end
        end
    end
end

fprintf('REST1 followed by REST2 stacking verified.\n');

fprintf('Configuration and direction axes verified.\n');

Report = RecordPass(Report,3,NumChecks,MaxError);



%% 6. Test 4: Independent dissimilarity reconstruction

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        Y = reshape(Curves(:,:,:,d),K,2*C);

        Expected = IndependentDistance( ...
            Y,Metrics{m});

        Actual = Outputs{m}.Direction(d).DJoint;

        [n,e] = CompareNumeric( ...
            Actual,Expected,Tol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        assert(isequal(Actual,Actual'));

        assert(all(diag(Actual) == 0));

        assert(all(Actual(:) >= 0));

        NumChecks = NumChecks+3;
    end
end

Report = RecordPass(Report,4,NumChecks,MaxError);



%% 7. Test 5: Dissimilarity matrix extraction

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        for i = 1:C

            for j = 1:C

                A = Curves(:,i,1,d);

                B = Curves(:,j,1,d);

                E1 = IndependentPair( ...
                    A,B,Metrics{m});

                A = Curves(:,i,2,d);

                B = Curves(:,j,2,d);

                E2 = IndependentPair( ...
                    A,B,Metrics{m});

                A = Curves(:,i,1,d);

                B = Curves(:,j,2,d);

                ECross = IndependentPair( ...
                    A,B,Metrics{m});

                if i == j

                    E1 = 0;

                    E2 = 0;
                end

                Expected = [ ...
                    E1;E2;(E1+E2)/2;ECross];

                Actual = [ ...
                    R.DSession(i,j,1); ...
                    R.DSession(i,j,2); ...
                    R.DMean(i,j); ...
                    R.DCrossSession(i,j)];

                [n,e] = CompareNumeric( ...
                    Actual,Expected,Tol);

                NumChecks = NumChecks+n;

                MaxError = max(MaxError,e);
            end
        end
    end
end

fprintf('Within-session and between-session blocks verified.\n');

Report = RecordPass(Report,5,NumChecks,MaxError);



%% 8. Test 6: Independent double centering

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        Expected = IndependentCentering(R.DJoint);

        [n,e] = CompareNumeric( ...
            R.CenteredGram,Expected,Tol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        N = size(Expected,1);

        [n,e] = CompareNumeric( ...
            sum(R.CenteredGram,1), ...
            zeros(1,N),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            sum(R.CenteredGram,2), ...
            zeros(N,1),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        assert(isequal( ...
            R.CenteredGram,R.CenteredGram'));

        NumChecks = NumChecks+1;
    end
end

fprintf('Independent mean-based double centering verified.\n');

Report = RecordPass(Report,6,NumChecks,MaxError);



%% 9. Test 7: Analytic Euclidean embedding

NumChecks = 0;

MaxError = 0;

% Three curves:
%
%   A = [1;0;0]
%   B = [0;1;0]
%   C = [0;0;1]
%
% After multiplication by 1.5, their pairwise
% MAD dissimilarities are exactly one.
%
% Each configuration is duplicated across sessions.

TriangleCurves = repmat( ...
    1.5*eye(3),[1,1,2,2]);

TriangleMetadata = BuildMetadata(3);

Triangle = Paper3_EmbedPredictionCurves( ...
    TriangleCurves,TriangleMetadata,'mad');

Coordinates = [ ...
    0,0; ...
    1,0; ...
    0.5,sqrt(3)/2];

Coordinates = [Coordinates;Coordinates];

Coordinates = Coordinates-mean(Coordinates,1);

ExpectedGram = Coordinates*Coordinates';

ExpectedDistance = IndependentEmbeddedDistances( ...
    Coordinates);

ExpectedEigenvalues = [1;1;0;0;0;0];

for d = 1:2

    R = Triangle.Direction(d);

    [n,e] = CompareNumeric( ...
        R.DJoint,ExpectedDistance,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.CenteredGram,ExpectedGram,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.XYJoint*R.XYJoint', ...
        ExpectedGram,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.Eigenvalues,ExpectedEigenvalues,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.EmbeddedDistances, ...
        ExpectedDistance,DistanceTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    assert(R.PositiveEigenvalueCount == 2);

    assert(R.NegativeEigenvalueCount == 0);

    assert(R.ZeroEigenvalueCount == 4);

    assert(R.Stress1 <= DistanceTol);

    assert(abs(R.PositiveVariance2D-1) <= Tol);

    assert(R.NegativeEigenvalueFraction == 0);

    assert(max(R.SessionDisplacement) <= GeometryTol);

    NumChecks = NumChecks+7;
end

fprintf('Analytic equilateral triangle recovered.\n');

fprintf('Expected positive eigenvalues: [1 1].\n');

fprintf('Maximum analytic embedding stress: %.12g\n', ...
    max([Triangle.Direction.Stress1]));

Report = RecordPass(Report,7,NumChecks,MaxError);



%% 10. Test 8: Eigenvalues and eigenspace recovery

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        E = R.Eigenvalues;

        B = R.CenteredGram;

        N = numel(E);

        assert(all(diff(E) <= 0));

        ExpectedTolerance = ...
            max(1,max(abs(E)))*1e-10;

        assert(R.EigenvalueTolerance == ...
            ExpectedTolerance);

        assert(R.PositiveEigenvalueCount == ...
            nnz(E > ExpectedTolerance));

        assert(R.NegativeEigenvalueCount == ...
            nnz(E < -ExpectedTolerance));

        assert(R.ZeroEigenvalueCount == ...
            nnz(abs(E) <= ExpectedTolerance));

        assert(R.PositiveEigenvalueCount+ ...
            R.NegativeEigenvalueCount+ ...
            R.ZeroEigenvalueCount == N);

        NumChecks = NumChecks+6;


        %% 10.1. Recover eigenvectors from coordinates

        U = R.XYJoint./sqrt(E(1:2))';

        [n,e] = CompareNumeric( ...
            U'*U,eye(2),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            B*U,U*diag(E(1:2)),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);


        %% 10.2. Independent eigenvalue spectrum

        Expected = sort(eig(B),'descend');

        [n,e] = CompareNumeric( ...
            E,Expected,GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);


        %% 10.3. Verify retained eigenspace

        [V,L] = eig(B);

        [Lambda,Order] = sort( ...
            diag(L),'descend');

        % The leading two-dimensional subspace is
        % unique only when a spectral gap separates
        % the second and third eigenvalues.

        Gap = Lambda(2)-Lambda(3);

        if Gap > 100*ExpectedTolerance

            V = V(:,Order(1:2));

            [n,e] = CompareNumeric( ...
                U*U',V*V',GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end


        %% 10.4. Verify orientation convention

        for ax = 1:2

            [~,Index] = max(abs(R.XYJoint(:,ax)));

            assert(R.XYJoint(Index,ax) >= 0);

            NumChecks = NumChecks+1;
        end
    end
end

fprintf('Eigenvalue classification verified.\n');

fprintf('Eigenpair residuals and projectors verified.\n');

Report = RecordPass(Report,8,NumChecks,MaxError);



%% 11. Test 9: Historical equivalence

NumChecks = 0;

MaxError = 0;

HistoricalMaxError = 0;

HistoricalCases = cell(3,1);

HistoricalCases{1} = Curves;

HistoricalCases{2} = single(Curves);

HistoricalCases{3} = Curves;

HistoricalCases{3}(:,C,:,:) = ...
    HistoricalCases{3}(:,1,:,:);

for q = 1:numel(HistoricalCases)

    Current = HistoricalCases{q};

    for m = 1:2

        Actual = Paper3_EmbedPredictionCurves( ...
            Current,Metadata,Metrics{m});

        for d = 1:2

            X = double(Current(:,:,:,d));

            Expected = HistoricalEmbedding( ...
                X,Metrics{m});

            R = Actual.Direction(d);

            ExactFields = { ...
                'DJoint','DSession','DMean', ...
                'CrossSessionMAD'};

            for f = 1:numel(ExactFields)

                Name = ExactFields{f};

                [n,e] = CompareNumeric( ...
                    R.(Name),Expected.(Name),0);

                NumChecks = NumChecks+n;

                MaxError = max(MaxError,e);
            end

            NumericFields = { ...
                'Eigenvalues','Stress1', ...
                'PositiveVariance2D', ...
                'NegativeEigenvalueCount'};

            for f = 1:numel(NumericFields)

                Name = NumericFields{f};

                [n,e] = CompareNumeric( ...
                    R.(Name),Expected.(Name),Tol);

                NumChecks = NumChecks+n;

                MaxError = max(MaxError,e);

                HistoricalMaxError = max( ...
                    HistoricalMaxError,e);
            end

            [n,e] = CompareNumeric( ...
                R.XYJoint*R.XYJoint', ...
                Expected.XYJoint*Expected.XYJoint', ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                R.SessionDisplacement, ...
                Expected.SessionDisplacement, ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end
    end
end

fprintf('Historical dissimilarity equivalence: exact.\n');

fprintf('Historical embedding geometry verified.\n');

fprintf('Maximum historical diagnostic error: %.12g\n', ...
    HistoricalMaxError);

Report = RecordPass(Report,9,NumChecks,MaxError);



%% 12. Test 10: Session coordinates and centroids

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        for c = 1:C

            ExpectedREST1 = R.XYJoint(c,:);

            ExpectedREST2 = R.XYJoint(C+c,:);

            ExpectedCentroid = ...
                (ExpectedREST1+ExpectedREST2)/2;

            [n,e] = CompareNumeric( ...
                R.XYSession(c,:,1), ...
                ExpectedREST1,0);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                R.XYSession(c,:,2), ...
                ExpectedREST2,0);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                R.XY(c,:),ExpectedCentroid,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end

        [n,e] = CompareNumeric( ...
            mean(R.XYJoint,1),zeros(1,2), ...
            GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            mean(R.XY,1),zeros(1,2), ...
            GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end

Report = RecordPass(Report,10,NumChecks,MaxError);



%% 13. Test 11: Cross-session reproducibility

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        for c = 1:C

            A = Curves(:,c,1,d);

            B = Curves(:,c,2,d);

            ExpectedMAD = IndependentPair( ...
                A,B,'mad');

            ExpectedDissimilarity = IndependentPair( ...
                A,B,Metrics{m});

            ExpectedDisplacement = hypot( ...
                R.XYJoint(c,1)-R.XYJoint(C+c,1), ...
                R.XYJoint(c,2)-R.XYJoint(C+c,2));

            Expected = [ ...
                ExpectedMAD; ...
                ExpectedDissimilarity; ...
                ExpectedDisplacement];

            Actual = [ ...
                R.CrossSessionMAD(c); ...
                R.CrossSessionDissimilarity(c); ...
                R.SessionDisplacement(c)];

            [n,e] = CompareNumeric( ...
                Actual,Expected,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end

        if m == 1

            [n,e] = CompareNumeric( ...
                R.CrossSessionMAD, ...
                R.CrossSessionDissimilarity,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end
    end
end


%% 13.1. Rank-equivalent cross-session curves

Current = Curves;

Current(:,:,2,:) = ...
    2*Current(:,:,1,:)+0.5;

Actual = Paper3_EmbedPredictionCurves( ...
    Current,Metadata,'spearman');

for d = 1:2

    R = Actual.Direction(d);

    assert(all(R.CrossSessionMAD > 0));

    assert(all(abs( ...
        R.CrossSessionDissimilarity) <= Tol));

    assert(all(R.SessionDisplacement <= GeometryTol));

    NumChecks = NumChecks+3*C;
end

fprintf('Original-space and embedding-space measures verified.\n');

fprintf('Rank-equivalent session curves distinguished from MAD.\n');

Report = RecordPass(Report,11,NumChecks,MaxError);



%% 14. Test 12: Independent embedded distances

NumChecks = 0;

MaxError = 0;

MaxSquaredDistanceError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        Expected = IndependentEmbeddedDistances( ...
            R.XYJoint);

        [n,e] = CompareNumeric( ...
            R.EmbeddedDistances,Expected, ...
            DistanceTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            R.EmbeddedDistances.^2, ...
            Expected.^2,GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        MaxSquaredDistanceError = max( ...
            MaxSquaredDistanceError,e);

        assert(all(diag(R.EmbeddedDistances) == 0));

        assert(all(R.EmbeddedDistances(:) >= 0));

        [n,e] = CompareNumeric( ...
            R.EmbeddedDistances, ...
            R.EmbeddedDistances',DistanceTol);

        NumChecks = NumChecks+n+2;

        MaxError = max(MaxError,e);
    end
end

fprintf('Independent coordinate-distance reconstruction verified.\n');

fprintf('Maximum squared-distance error: %.12g\n', ...
    MaxSquaredDistanceError);

Report = RecordPass(Report,12,NumChecks,MaxError);



%% 15. Test 13: Embedding quality diagnostics

NumChecks = 0;

MaxError = 0;

for m = 1:2

    for d = 1:2

        R = Outputs{m}.Direction(d);

        [n,e] = CheckDiagnostics( ...
            R,Tol,DistanceTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        fprintf([ ...
            '%8s | Direction %d | Stress %.6f | ', ...
            'Positive mass 2D %.6f | ', ...
            'Negative mass %.6f\n'], ...
            Metrics{m},d,R.Stress1, ...
            R.PositiveVariance2D, ...
            R.NegativeEigenvalueFraction);
    end
end

Report = RecordPass(Report,13,NumChecks,MaxError);



%% 16. Test 14: Non-Euclidean dissimilarities

NumChecks = 0;

MaxError = 0;

% Four vertices of a Manhattan square:
%
%   A = [0;0]
%   B = [2;0]
%   C = [2;2]
%   D = [0;2]
%
% Adjacent MAD distances are one.
% Opposite MAD distances are two.

SquareY = [ ...
    0,2,2,0; ...
    0,0,2,2];

SquareCurves = repmat(SquareY,[1,1,2,2]);

SquareMetadata = BuildMetadata(4);

Square = Paper3_EmbedPredictionCurves( ...
    SquareCurves,SquareMetadata,'mad');

ExpectedD = [ ...
    0,1,2,1; ...
    1,0,1,2; ...
    2,1,0,1; ...
    1,2,1,0];

ExpectedD = repmat(ExpectedD,2,2);

ExpectedEigenvalues = [ ...
    4;4;0;0;0;0;0;-2];

% Positive eigenvalue mass = 8.
% Absolute negative eigenvalue mass = 2.

ExpectedNegativeFraction = 0.2;

% The 2D positive-eigenvalue embedding has
% adjacent distances sqrt(2) and opposite
% distances 2.

ExpectedStress = (sqrt(2)-1)/sqrt(3);

for d = 1:2

    R = Square.Direction(d);

    [n,e] = CompareNumeric( ...
        R.DJoint,ExpectedD,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.Eigenvalues,ExpectedEigenvalues,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.NegativeEigenvalueFraction, ...
        ExpectedNegativeFraction,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.Stress1,ExpectedStress,DistanceTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    assert(R.PositiveEigenvalueCount == 2);

    assert(R.NegativeEigenvalueCount == 1);

    assert(R.ZeroEigenvalueCount == 5);

    assert(abs(R.PositiveVariance2D-1) <= Tol);

    assert(R.Stress1 > 0);

    NumChecks = NumChecks+5;
end

fprintf('Analytic non-Euclidean eigenvalues verified.\n');

fprintf('Expected negative eigenvalue fraction: %.6f\n', ...
    ExpectedNegativeFraction);

fprintf('Expected nonzero stress: %.12g\n', ...
    ExpectedStress);

Report = RecordPass(Report,14,NumChecks,MaxError);



%% 17. Test 15: Repeated eigenvalues

NumChecks = 0;

MaxError = 0;

% The equilateral triangle has two equal positive
% eigenvalues and therefore admits arbitrary
% rotations within its leading eigenspace.

Order = [3,1,2];

Permuted = Paper3_EmbedPredictionCurves( ...
    TriangleCurves(:,Order,:,:), ...
    TriangleMetadata(Order,:),'mad');

ObservationOrder = [Order,3+Order];

for d = 1:2

    A = Triangle.Direction(d);

    B = Permuted.Direction(d);

    assert(abs(A.Eigenvalues(1)- ...
        A.Eigenvalues(2)) <= Tol);

    NumChecks = NumChecks+1;

    ExpectedGram = A.XYJoint*A.XYJoint';

    ExpectedGram = ExpectedGram( ...
        ObservationOrder,ObservationOrder);

    ActualGram = B.XYJoint*B.XYJoint';

    [n,e] = CompareNumeric( ...
        ActualGram,ExpectedGram,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);


    %% 17.1. Compare eigenspace projectors

    U = A.XYJoint./sqrt(A.Eigenvalues(1:2))';

    V = B.XYJoint./sqrt(B.Eigenvalues(1:2))';

    P = U*U';

    P = P(ObservationOrder,ObservationOrder);

    [n,e] = CompareNumeric( ...
        V*V',P,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);


    %% 17.2. Explicitly rotate the embedding

    for Angle = [pi/7,pi/3,pi/2,pi]

        Q = [ ...
            cos(Angle),-sin(Angle); ...
            sin(Angle), cos(Angle)];

        Rotated = A.XYJoint*Q;

        [n,e] = CompareNumeric( ...
            Rotated*Rotated', ...
            A.XYJoint*A.XYJoint',GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            IndependentEmbeddedDistances(Rotated), ...
            IndependentEmbeddedDistances(A.XYJoint), ...
            GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end

fprintf('Repeated-eigenvalue geometry verified.\n');

fprintf('Rotational invariance independently verified.\n');

Report = RecordPass(Report,15,NumChecks,MaxError);



%% 18. Test 16: Ordering invariance

NumChecks = 0;

MaxError = 0;

NumTrials = 20;

MaxPermutationDistanceError = 0;

MaxPermutationGramError = 0;

for m = 1:2

    Reference = Outputs{m};

    for trial = 1:NumTrials

        Order = randperm(Stream,C);

        Current = Curves(:,Order,:,:);

        CurrentMetadata = Metadata(Order,:);

        % Alternate between configuration-only
        % permutations and combined session swaps.

        SwapSessions = mod(trial,2) == 0;

        if SwapSessions

            Current = Current(:,:,[2,1],:);

            ObservationOrder = [C+Order,Order];

        else

            ObservationOrder = [Order,C+Order];
        end

        Actual = Paper3_EmbedPredictionCurves( ...
            Current,CurrentMetadata,Metrics{m});

        assert(isequal(Actual.Metadata, ...
            CurrentMetadata));

        NumChecks = NumChecks+1;

        for d = 1:2

            A = Reference.Direction(d);

            B = Actual.Direction(d);

            ExpectedD = A.DJoint( ...
                ObservationOrder,ObservationOrder);

            [n,e] = CompareNumeric( ...
                B.DJoint,ExpectedD,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            ExpectedGram = A.CenteredGram( ...
                ObservationOrder,ObservationOrder);

            [n,e] = CompareNumeric( ...
                B.CenteredGram,ExpectedGram, ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                B.Eigenvalues,A.Eigenvalues, ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            % The leading two-dimensional embedding
            % is unique up to rotation/reflection
            % when the second eigenvalue is separated
            % from the third.

            Gap = A.Eigenvalues(2)- ...
                A.Eigenvalues(3);

            assert(Gap > ...
                100*A.EigenvalueTolerance, ...
                'Synthetic ordering case lacks spectral gap.');

            NumChecks = NumChecks+1;

            ExpectedGram = A.XYJoint*A.XYJoint';

            ExpectedGram = ExpectedGram( ...
                ObservationOrder,ObservationOrder);

            [n,e] = CompareNumeric( ...
                B.XYJoint*B.XYJoint', ...
                ExpectedGram,GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            MaxPermutationGramError = max( ...
                MaxPermutationGramError,e);

            ExpectedDistances = A.EmbeddedDistances( ...
                ObservationOrder,ObservationOrder);

            [n,e] = CompareNumeric( ...
                B.EmbeddedDistances, ...
                ExpectedDistances,DistanceTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            MaxPermutationDistanceError = max( ...
                MaxPermutationDistanceError,e);

            [n,e] = CompareNumeric( ...
                B.CrossSessionMAD, ...
                A.CrossSessionMAD(Order),Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                B.CrossSessionDissimilarity, ...
                A.CrossSessionDissimilarity(Order),Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                B.SessionDisplacement, ...
                A.SessionDisplacement(Order), ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                B.Stress1,A.Stress1,DistanceTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end
    end
end

fprintf('Ordering permutations per metric: %d\n', ...
    NumTrials);

fprintf('Maximum permutation Gram error: %.12g\n', ...
    MaxPermutationGramError);

fprintf('Maximum permutation distance error: %.12g\n', ...
    MaxPermutationDistanceError);

Report = RecordPass(Report,16,NumChecks,MaxError);



%% 19. Test 17: Identical curves and precision

NumChecks = 0;

MaxError = 0;


%% 19.1. Distinct identical configurations

Current = Curves;

Current(:,C,:,:) = Current(:,1,:,:);

for m = 1:2

    Actual = Paper3_EmbedPredictionCurves( ...
        Current,Metadata,Metrics{m});

    assert(Actual.NumConfigurations == C);

    assert(isequal(Actual.Metadata,Metadata));

    NumChecks = NumChecks+2;

    for d = 1:2

        R = Actual.Direction(d);

        assert(abs(R.DJoint(1,C)) <= Tol);

        assert(abs(R.DJoint(C+1,2*C)) <= Tol);

        NumChecks = NumChecks+2;

        [n,e] = CompareNumeric( ...
            R.XYJoint(1,:), ...
            R.XYJoint(C,:),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            R.XYJoint(C+1,:), ...
            R.XYJoint(2*C,:),GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end


%% 19.2. Native single versus explicit double

SingleCurves = single(Curves);

ConvertedCurves = double(SingleCurves);

MaxInputQuantization = max(abs( ...
    ConvertedCurves(:)-Curves(:)));

for m = 1:2

    SingleOut = Paper3_EmbedPredictionCurves( ...
        SingleCurves,Metadata,Metrics{m});

    DoubleOut = Paper3_EmbedPredictionCurves( ...
        ConvertedCurves,Metadata,Metrics{m});

    [n,e] = CompareEmbedding( ...
        SingleOut,DoubleOut,0,GeometryTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    for d = 1:2

        assert(isa( ...
            SingleOut.Direction(d).XYJoint,'double'));

        NumChecks = NumChecks+1;
    end
end


%% 19.3. Quantization effects in MAD space

SingleOut = Paper3_EmbedPredictionCurves( ...
    SingleCurves,Metadata,'mad');

MaxMADQuantization = 0;

for d = 1:2

    Difference = abs( ...
        SingleOut.Direction(d).DJoint- ...
        Outputs{1}.Direction(d).DJoint);

    MaxMADQuantization = max( ...
        MaxMADQuantization,max(Difference(:)));

    assert(all(Difference(:) <= ...
        2*MaxInputQuantization+Tol));

    NumChecks = NumChecks+numel(Difference);
end

fprintf('Distinct identical configurations retained.\n');

fprintf('Single input versus explicit double verified.\n');

fprintf('Maximum input quantization: %.12g\n', ...
    MaxInputQuantization);

fprintf('Maximum MAD quantization effect: %.12g\n', ...
    MaxMADQuantization);

Report = RecordPass(Report,17,NumChecks,MaxError);



%% 20. Test 18: Invalid inputs

NumChecks = 0;

MaxError = 0;

Cases = cell(0,1);


%% 20.1. Invalid prediction arrays

Cases{end+1} = {[],Metadata,'mad'};

Cases{end+1} = { ...
    Curves(:,:,1,1),Metadata,'mad'};

Cases{end+1} = { ...
    Curves(:,:,1,:),Metadata,'mad'};

Cases{end+1} = { ...
    Curves(:,:,:,1),Metadata,'mad'};

Cases{end+1} = { ...
    Curves(1,:,:,:),Metadata,'mad'};

Cases{end+1} = { ...
    uint8(Curves),Metadata,'mad'};

Cases{end+1} = { ...
    complex(Curves,ones(size(Curves))), ...
    Metadata,'mad'};

Current = Curves;

Current(1,1,1,1) = NaN;

Cases{end+1} = {Current,Metadata,'mad'};

Current(1,1,1,1) = Inf;

Cases{end+1} = {Current,Metadata,'mad'};

Current(1,1,1,1) = -Inf;

Cases{end+1} = {Current,Metadata,'spearman'};


%% 20.2. Invalid metadata

Cases{end+1} = {Curves,struct(),'mad'};

Cases{end+1} = { ...
    Curves,Metadata(1:end-1,:),'mad'};

Required = { ...
    'Layer','Label','DirectionType','IsBaseline'};

for q = 1:numel(Required)

    CurrentMetadata = removevars( ...
        Metadata,Required{q});

    Cases{end+1} = { ...
        Curves,CurrentMetadata,'mad'};
end

for InvalidLayer = [0,8,1.5,NaN,Inf]

    CurrentMetadata = Metadata;

    CurrentMetadata.Layer(1) = InvalidLayer;

    Cases{end+1} = { ...
        Curves,CurrentMetadata,'mad'};
end

CurrentMetadata = Metadata;

CurrentMetadata.IsBaseline = ...
    double(CurrentMetadata.IsBaseline);

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata = Metadata;

CurrentMetadata.Label(1) = "";

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata.Label(1) = "   ";

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata.Label(1) = string(missing);

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata = Metadata;

CurrentMetadata.DirectionType(1) = "";

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata.DirectionType(1) = ...
    string(missing);

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};


%% 20.3. Invalid dissimilarity methods

InvalidMethods = { ...
    'pearson'; ...
    'euclidean'; ...
    'MAD '; ...
    ""; ...
    string(missing); ...
    ["mad","spearman"]; ...
    1; ...
    true; ...
    {'mad'}};

for q = 1:numel(InvalidMethods)

    Cases{end+1} = { ...
        Curves,Metadata,InvalidMethods{q}};
end


%% 20.4. Insufficient retained configurations

CurrentMetadata = Metadata;

CurrentMetadata.DirectionType(:) = "Joint";

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};

CurrentMetadata.DirectionType(1) = ...
    "direction-specific";

Cases{end+1} = { ...
    Curves,CurrentMetadata,'mad'};


%% 20.5. Degenerate zero-dimensional embedding

Current = repmat( ...
    Curves(:,1,1,1),[1,C,2,2]);

Cases{end+1} = {Current,Metadata,'mad'};

Cases{end+1} = {Current,Metadata,'spearman'};


%% 20.6. One-dimensional Euclidean embedding

% Constant curves with different offsets yield
% distances along a single Euclidean axis.

Current = repmat( ...
    reshape(1:C,1,C,1,1),[K,1,2,2]);

Cases{end+1} = {Current,Metadata,'mad'};


%% 20.7. Constant curves under Spearman

Current = Curves;

Current(:,1,1,1) = 0.1;

Cases{end+1} = {Current,Metadata,'spearman'};


%% 20.8. Historical absolute eigenvalue threshold

% The analytic triangle has two positive
% eigenvalues equal to one before rescaling.
%
% Scaling its curves by 1e-6 yields eigenvalues
% equal to 1e-12, below the historical 1e-10
% numerical threshold.

Current = 1e-6*TriangleCurves;

Cases{end+1} = { ...
    Current,TriangleMetadata,'mad'};


%% 20.9. Overflow during double centering

Current = 1e155*TriangleCurves;

Cases{end+1} = { ...
    Current,TriangleMetadata,'mad'};


%% 20.10. Execute invalid-input cases

for q = 1:numel(Cases)

    ExpectFailure(Cases{q}{:});

    NumInvalidAttempted = NumInvalidAttempted+1;

    NumInvalidRejected = NumInvalidRejected+1;

    NumChecks = NumChecks+1;
end


%% 20.11. Admissible rescaled triangle

% Scaling by 1e-3 gives positive eigenvalues
% equal to 1e-6, above the historical threshold.

Current = 1e-3*TriangleCurves;

Actual = Paper3_EmbedPredictionCurves( ...
    Current,TriangleMetadata,'mad');

for d = 1:2

    R = Actual.Direction(d);

    assert(R.PositiveEigenvalueCount == 2);

    [n,e] = CompareNumeric( ...
        R.Eigenvalues(1:2), ...
        1e-6*ones(2,1),Tol);

    NumChecks = NumChecks+n+1;

    MaxError = max(MaxError,e);
end

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

fprintf('Insufficient positive dimensions rejected.\n');

fprintf('Historical eigenvalue threshold verified.\n');

Report = RecordPass(Report,18,NumChecks,MaxError);



%% 21. Test 19: Paper 3-sized embeddings

NumChecks = 0;

MaxError = 0;

GridSizes = [40,100,200];

NumConfigurations = 55;

NumObservations = 110;

% Generate one continuous synthetic family and
% evaluate it at each spectral grid resolution.
%
% This avoids conflating grid sensitivity with
% independent random perturbations.

Coefficients = randn( ...
    Stream,5,NumConfigurations,2,2);

GridOutputs = cell(numel(GridSizes),2);

PaperMetadata = BuildMetadata(NumConfigurations);

for q = 1:numel(GridSizes)

    NumPositions = GridSizes(q);

    X = linspace(2/68,1,NumPositions)';

    Basis = [ ...
        ones(NumPositions,1), ...
        X,X.^2,sin(pi*X),cos(2*pi*X)];

    Current = zeros( ...
        NumPositions,NumConfigurations,2,2);

    for c = 1:NumConfigurations

        for s = 1:2

            for d = 1:2

                Current(:,c,s,d) = ...
                    0.02*c+ ...
                    0.01*s- ...
                    0.02*d+ ...
                    0.03*Basis* ...
                    Coefficients(:,c,s,d);
            end
        end
    end

    % Retain two methodologically distinct but
    % numerically identical configurations.

    Current(:,55,:,:) = Current(:,1,:,:);

    for m = 1:2

        CurrentTimer = tic;

        Actual = Paper3_EmbedPredictionCurves( ...
            Current,PaperMetadata,Metrics{m});

        CurrentTime = toc(CurrentTimer);

        GridOutputs{q,m} = Actual;

        assert(Actual.NumConfigurations == 55);

        assert(Actual.NumObservations == 110);

        NumChecks = NumChecks+2;

        for d = 1:2

            R = Actual.Direction(d);

            Y = reshape( ...
                Current(:,:,:,d), ...
                NumPositions,NumObservations);

            ExpectedD = IndependentDistance( ...
                Y,Metrics{m});

            [n,e] = CompareNumeric( ...
                R.DJoint,ExpectedD,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            ExpectedGram = IndependentCentering( ...
                ExpectedD);

            [n,e] = CompareNumeric( ...
                R.CenteredGram,ExpectedGram, ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            ExpectedDistances = ...
                IndependentEmbeddedDistances( ...
                R.XYJoint);

            [n,e] = CompareNumeric( ...
                R.EmbeddedDistances, ...
                ExpectedDistances,DistanceTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CheckDiagnostics( ...
                R,Tol,DistanceTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            assert(isequal(size(R.XYJoint),[110,2]));

            assert(isequal(size(R.XYSession),[55,2,2]));

            assert(abs(R.DJoint(1,55)) <= Tol);

            assert(abs(R.DJoint(56,110)) <= Tol);

            NumChecks = NumChecks+4;

            fprintf([ ...
                'Grid %3d | %8s | Direction %d | ', ...
                'Stress %.6f | Positive mass %.6f\n'], ...
                NumPositions,Metrics{m},d, ...
                R.Stress1,R.PositiveVariance2D);
        end

        fprintf('  Both directions: %.4f seconds\n', ...
            CurrentTime);
    end
end


%% 21.1. Describe spectral grid sensitivity

% Grid resolution changes the sampling of the
% underlying curves. Exact invariance is not
% expected for either dissimilarity measure.
%
% Compare original-space dissimilarities rather
% than potentially rotated embedding coordinates.

fprintf('\nSynthetic spectral grid sensitivity:\n');

for m = 1:2

    for d = 1:2

        Reference = ...
            GridOutputs{2,m}.Direction(d).DJoint;

        Mask = triu(true(NumObservations),1);

        for q = [1,3]

            Current = ...
                GridOutputs{q,m}.Direction(d).DJoint;

            Difference = abs( ...
                Current(Mask)-Reference(Mask));

            MeanDifference = mean(Difference);

            MaxDifference = max(Difference);

            assert(all(isfinite(Difference)));

            NumChecks = NumChecks+numel(Difference);

            fprintf([ ...
                '%8s | Direction %d | %3d vs 100 | ', ...
                'Mean %.6g | Max %.6g\n'], ...
                Metrics{m},d,GridSizes(q), ...
                MeanDifference,MaxDifference);
        end
    end
end

fprintf('\nPaper 3-sized embeddings independently verified.\n');

Report = RecordPass(Report,19,NumChecks,MaxError);



%% 22. Test 20: Optional empirical verification

if ~isempty(ValidationOpts.EmpiricalFile)

    NumChecks = 0;

    MaxError = 0;

    assert(isfile(ValidationOpts.EmpiricalFile), ...
        'Empirical consolidation file not found.');

    Loaded = load(ValidationOpts.EmpiricalFile);

    Consolidated = FindConsolidation(Loaded);

    EmpiricalCurves = Consolidated.Curves;

    EmpiricalMetadata = ...
        Consolidated.ConfigurationMetadata;

    assert(size(EmpiricalCurves,2) == 55);

    assert(height(EmpiricalMetadata) == 55);

    assert(nnz(EmpiricalMetadata.IsBaseline) == 1);

    NumChecks = NumChecks+3;

    for m = 1:2

        Actual = Paper3_EmbedPredictionCurves( ...
            EmpiricalCurves,EmpiricalMetadata, ...
            Metrics{m});

        assert(Actual.NumConfigurations == 55);

        assert(Actual.NumObservations == 110);

        assert(isempty(Actual.ExcludedIndices));

        NumChecks = NumChecks+3;

        for d = 1:2

            R = Actual.Direction(d);

            X = double(EmpiricalCurves(:,:,:,d));

            Y = reshape(X,size(X,1),110);

            ExpectedD = IndependentDistance( ...
                Y,Metrics{m});

            [n,e] = CompareNumeric( ...
                R.DJoint,ExpectedD,Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            ExpectedGram = IndependentCentering( ...
                ExpectedD);

            [n,e] = CompareNumeric( ...
                R.CenteredGram,ExpectedGram, ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            Historical = HistoricalEmbedding( ...
                X,Metrics{m});

            [n,e] = CompareNumeric( ...
                R.DJoint,Historical.DJoint,0);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CompareNumeric( ...
                R.XYJoint*R.XYJoint', ...
                Historical.XYJoint*Historical.XYJoint', ...
                GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            [n,e] = CheckDiagnostics( ...
                R,Tol,DistanceTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);

            NumEmpiricalEmbeddings = ...
                NumEmpiricalEmbeddings+1;

            fprintf([ ...
                'Empirical %8s | Direction %d | ', ...
                'Stress %.6f | Positive mass %.6f | ', ...
                'Negative mass %.6f\n'], ...
                Metrics{m},d,R.Stress1, ...
                R.PositiveVariance2D, ...
                R.NegativeEigenvalueFraction);
        end
    end

    Report = RecordPass( ...
        Report,20,NumChecks,MaxError);

else

    fprintf('Optional empirical verification skipped.\n\n');
end



%% 23. Final validation summary

TotalExecutionTime = toc(ValidationTimer);

fprintf('\n=============================================\n');

fprintf('Joint-session embedding validation summary\n');

fprintf('=============================================\n\n');

disp(Report);

fprintf('Mandatory tests passed: %d/%d\n', ...
    nnz(Report.Passed(1:NumMandatoryTests)), ...
    NumMandatoryTests);

fprintf('Executed tests passed: %d/%d\n', ...
    nnz(Report.Passed & Report.Executed), ...
    nnz(Report.Executed));

fprintf('Skipped tests: %d\n', ...
    nnz(~Report.Executed));

fprintf('Total recorded checks: %d\n', ...
    sum(Report.NumChecks));

fprintf('Maximum numerical error: %.12g\n', ...
    max(Report.MaxError));

fprintf('Invalid inputs correctly rejected: %d/%d\n', ...
    NumInvalidRejected,NumInvalidAttempted);

fprintf('Empirical embeddings verified: %d\n', ...
    NumEmpiricalEmbeddings);

fprintf('Initial analysis time: %.4f seconds\n', ...
    InitialAnalysisTime);

fprintf('Total execution time: %.4f seconds\n', ...
    TotalExecutionTime);

assert(all(Report.Passed(1:NumMandatoryTests)));

assert(all(Report.Passed(Report.Executed)));

fprintf(['\nAll executed joint-session embedding ', ...
    'validation tests passed.\n']);



%% Local functions

function [Curves,Metadata] = BuildSyntheticCurves( ...
    Stream,K,C)
% Generate smooth, nondegenerate synthetic curves
% with configuration, session and direction effects.

    X = linspace(2/68,1,K)';

    Curves = zeros(K,C,2,2);

    for c = 1:C

        for s = 1:2

            for d = 1:2

                Curves(:,c,s,d) = ...
                    0.008*c+ ...
                    0.012*s- ...
                    0.018*d+ ...
                    0.04*sin( ...
                    (1+mod(c,5))*pi*X)+ ...
                    0.003*c*X.^2+ ...
                    0.006*randn(Stream,K,1);
            end
        end
    end

    Metadata = BuildMetadata(C);
end



function Metadata = BuildMetadata(C)
% Construct configuration metadata compatible with
% the revised consolidation conventions.

    Layer = mod((0:C-1)',7)+1;

    Label = compose("Configuration_%02d",(1:C)');

    DirectionType = repmat( ...
        "direction-specific",C,1);

    IsBaseline = false(C,1);

    IsBaseline(min(9,C)) = true;

    ConfigurationID = compose( ...
        "C%03d",(1:C)');

    Metadata = table( ...
        Layer,Label,DirectionType, ...
        IsBaseline,ConfigurationID);
end



function [Configuration,Session] = ...
    ObservationIndex(Index,C)
% Independently identify the configuration and
% session associated with a joint observation.

    Session = floor((Index-1)/C)+1;

    Configuration = mod(Index-1,C)+1;
end



function D = IndependentDistance(Y,Metric)
% Independently reconstruct pairwise dissimilarities.
%
% MAD uses explicit scalar accumulation.
% Spearman uses independent average ranks and
% centered rank-vector products.

    Y = double(Y);

    [N,C] = size(Y);

    D = zeros(C,C);

    switch Metric

        case 'mad'

            for i = 1:C

                for j = i+1:C

                    Total = 0;

                    for k = 1:N

                        Total = Total+ ...
                            abs(Y(k,i)-Y(k,j));
                    end

                    D(i,j) = Total/N;

                    D(j,i) = D(i,j);
                end
            end

        case 'spearman'

            Ranks = zeros(N,C);

            for c = 1:C

                Ranks(:,c) = IndependentRanks( ...
                    Y(:,c));
            end

            Centered = Ranks-mean(Ranks,1);

            Norms = sqrt(sum(Centered.^2,1));

            assert(all(Norms > 0));

            for i = 1:C

                for j = i+1:C

                    Rho = sum( ...
                        Centered(:,i).*Centered(:,j))/ ...
                        (Norms(i)*Norms(j));

                    D(i,j) = 1-Rho;

                    D(j,i) = D(i,j);
                end
            end

        otherwise

            error('Unknown independent metric.');
    end
end



function D = IndependentPair(A,B,Metric)
% Independently compute one pairwise dissimilarity.

    A = double(A(:));

    B = double(B(:));

    assert(numel(A) == numel(B));

    switch Metric

        case 'mad'

            Total = 0;

            for k = 1:numel(A)

                Total = Total+abs(A(k)-B(k));
            end

            D = Total/numel(A);

        case 'spearman'

            RA = IndependentRanks(A);

            RB = IndependentRanks(B);

            RA = RA-mean(RA);

            RB = RB-mean(RB);

            Denominator = sqrt(sum(RA.^2))* ...
                sqrt(sum(RB.^2));

            assert(Denominator > 0);

            D = 1-sum(RA.*RB)/Denominator;

        otherwise

            error('Unknown independent metric.');
    end
end



function Ranks = IndependentRanks(Y)
% Independently assign average ranks without
% sorting, tiedrank or corr.

    Y = double(Y(:));

    N = numel(Y);

    Ranks = zeros(N,1);

    for k = 1:N

        NumSmaller = nnz(Y < Y(k));

        NumEqual = nnz(Y == Y(k));

        Ranks(k) = NumSmaller+(NumEqual+1)/2;
    end
end



function B = IndependentCentering(D)
% Independently double-center squared dissimilarities
% using explicit row, column and grand means.

    Squared = double(D).^2;

    RowMean = mean(Squared,2);

    ColumnMean = mean(Squared,1);

    GrandMean = mean(Squared(:));

    N = size(D,1);

    B = zeros(N,N);

    for i = 1:N

        for j = 1:N

            B(i,j) = -0.5*( ...
                Squared(i,j)-RowMean(i)- ...
                ColumnMean(j)+GrandMean);
        end
    end
end



function D = IndependentEmbeddedDistances(XY)
% Compute Euclidean distances using explicit
% coordinate differences.
%
% This avoids the Gram-based squared-distance
% reconstruction used by the production function.

    N = size(XY,1);

    D = zeros(N,N);

    for i = 1:N

        for j = i+1:N

            Difference = XY(i,:)-XY(j,:);

            D(i,j) = sqrt(sum(Difference.^2));

            D(j,i) = D(i,j);
        end
    end
end



function R = HistoricalEmbedding(X,Method)
% Reconstruct the numerical operations of the
% historical Paper3_EmbedPredictionCurves.
%
% Plotting and console reporting are omitted.

    X = double(X);

    n = size(X,2);

    Y = reshape(X,size(X,1),2*n);

    DJoint = HistoricalDistance(Y,string(Method));

    DSession = cat(3, ...
        DJoint(1:n,1:n), ...
        DJoint(n+1:end,n+1:end));

    DMean = mean(DSession,3);

    N = 2*n;

    J = eye(N)-ones(N)/N;

    B = -0.5*J*(DJoint.^2)*J;

    B = (B+B')/2;

    [V,E] = eig(B);

    [e,order] = sort(diag(E),'descend');

    V = V(:,order);

    tol = max(1,max(abs(e)))*1e-10;

    positive = e > tol;

    assert(nnz(positive) >= 2);

    XYJoint = V(:,1:2).*sqrt(e(1:2)).';

    for ax = 1:2

        [~,k] = max(abs(XYJoint(:,ax)));

        if XYJoint(k,ax) < 0

            XYJoint(:,ax) = -XYJoint(:,ax);
        end
    end

    XYSession = cat(3, ...
        XYJoint(1:n,:), ...
        XYJoint(n+1:end,:));

    XY = mean(XYSession,3);

    D2 = sqrt(max(0, ...
        sum(XYJoint.^2,2)+ ...
        sum(XYJoint.^2,2)'- ...
        2*(XYJoint*XYJoint')));

    upperMask = triu(true(N),1);

    stress = sqrt( ...
        sum((DJoint(upperMask)- ...
        D2(upperMask)).^2)/ ...
        max(eps,sum(DJoint(upperMask).^2)));

    positiveFraction = ...
        sum(e(1:2))/sum(e(positive));

    negCount = nnz(e < -tol);

    R = struct();

    R.DJoint = DJoint;

    R.DSession = DSession;

    R.DMean = DMean;

    R.XYJoint = XYJoint;

    R.XYSession = XYSession;

    R.XY = XY;

    R.SessionDisplacement = sqrt(sum( ...
        (XYSession(:,:,1)-XYSession(:,:,2)).^2,2));

    R.CrossSessionMAD = mean(abs( ...
        X(:,:,1)-X(:,:,2)),1)';

    R.Eigenvalues = e;

    R.NegativeEigenvalueCount = negCount;

    R.Stress1 = stress;

    R.PositiveVariance2D = positiveFraction;
end



function D = HistoricalDistance(Y,Method)
% Reconstruct the historical local dissimilarity
% implementation.

    n = size(Y,2);

    D = zeros(n,n);

    if Method == "mad"

        for i = 1:n-1

            D(i,i+1:n) = mean(abs( ...
                Y(:,i)-Y(:,i+1:n)),1);
        end

        D = D+D';

    else

        assert(all(std(Y,0,1) > 0));

        rho = corr(Y,'Type','Spearman');

        assert(all(isfinite(rho(:))));

        D = max(0,1-rho);

        D = (D+D')/2;
    end

    D(1:n+1:end) = 0;
end



function [NumChecks,MaxError] = CheckDiagnostics( ...
    R,Tol,DistanceTol)
% Independently verify stress and eigenvalue-mass
% diagnostics.

    NumChecks = 0;

    MaxError = 0;

    N = size(R.DJoint,1);

    Numerator = 0;

    Denominator = 0;

    for i = 1:N

        for j = i+1:N

            ActualDistance = sqrt(sum( ...
                (R.XYJoint(i,:)- ...
                R.XYJoint(j,:)).^2));

            OriginalDistance = R.DJoint(i,j);

            Numerator = Numerator+ ...
                (OriginalDistance-ActualDistance)^2;

            Denominator = Denominator+ ...
                OriginalDistance^2;
        end
    end

    ExpectedStress = sqrt( ...
        Numerator/max(eps,Denominator));

    [n,e] = CompareNumeric( ...
        R.Stress1,ExpectedStress,DistanceTol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    PositiveMass = 0;

    NegativeMass = 0;

    NumPositive = 0;

    NumNegative = 0;

    NumZero = 0;

    for k = 1:numel(R.Eigenvalues)

        Value = R.Eigenvalues(k);

        if Value > R.EigenvalueTolerance

            PositiveMass = PositiveMass+Value;

            NumPositive = NumPositive+1;

        elseif Value < -R.EigenvalueTolerance

            NegativeMass = NegativeMass-Value;

            NumNegative = NumNegative+1;

        else

            NumZero = NumZero+1;
        end
    end

    ExpectedPositive = ...
        (R.Eigenvalues(1)+R.Eigenvalues(2))/ ...
        PositiveMass;

    ExpectedNegative = ...
        NegativeMass/(PositiveMass+NegativeMass);

    [n,e] = CompareNumeric( ...
        R.PositiveVariance2D,ExpectedPositive,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    [n,e] = CompareNumeric( ...
        R.NegativeEigenvalueFraction, ...
        ExpectedNegative,Tol);

    NumChecks = NumChecks+n;

    MaxError = max(MaxError,e);

    assert(R.PositiveEigenvalueCount == NumPositive);

    assert(R.NegativeEigenvalueCount == NumNegative);

    assert(R.ZeroEigenvalueCount == NumZero);

    assert(R.Stress1 >= 0);

    assert(R.PositiveVariance2D > 0);

    assert(R.PositiveVariance2D <= 1+Tol);

    assert(R.NegativeEigenvalueFraction >= 0);

    assert(R.NegativeEigenvalueFraction <= 1);

    NumChecks = NumChecks+8;
end



function [NumChecks,MaxError] = CompareEmbedding( ...
    A,B,Tol,GeometryTol)
% Compare two embeddings expected to represent the
% same ordered observations.
%
% Configuration indices are not compared because
% this helper also supports exclusion tests.
%
% Coordinate orientations are compared through
% their Gram matrices.

    NumChecks = 0;

    MaxError = 0;

    assert(strcmp(A.Method,B.Method));

    assert(A.NumConfigurations == B.NumConfigurations);

    assert(A.NumObservations == B.NumObservations);

    assert(A.NumSpectralPositions == ...
        B.NumSpectralPositions);

    assert(isequal(A.Metadata,B.Metadata));

    NumChecks = NumChecks+5;

    DirectFields = { ...
        'DJoint','DSession','DMean', ...
        'DCrossSession','CenteredGram', ...
        'CrossSessionMAD', ...
        'CrossSessionDissimilarity'};

    GeometryFields = { ...
        'Eigenvalues','EigenvalueTolerance', ...
        'PositiveEigenvalueCount', ...
        'NegativeEigenvalueCount', ...
        'ZeroEigenvalueCount', ...
        'NegativeEigenvalueFraction', ...
        'PositiveVariance2D', ...
        'SessionDisplacement'};

    for d = 1:2

        RA = A.Direction(d);

        RB = B.Direction(d);

        for f = 1:numel(DirectFields)

            Name = DirectFields{f};

            [n,e] = CompareNumeric( ...
                RA.(Name),RB.(Name),Tol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end

        for f = 1:numel(GeometryFields)

            Name = GeometryFields{f};

            [n,e] = CompareNumeric( ...
                RA.(Name),RB.(Name),GeometryTol);

            NumChecks = NumChecks+n;

            MaxError = max(MaxError,e);
        end

        [n,e] = CompareNumeric( ...
            RA.XYJoint*RA.XYJoint', ...
            RB.XYJoint*RB.XYJoint',GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            RA.XY*RA.XY',RB.XY*RB.XY', ...
            GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            RA.EmbeddedDistances.^2, ...
            RB.EmbeddedDistances.^2,GeometryTol);

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);

        [n,e] = CompareNumeric( ...
            RA.Stress1,RB.Stress1, ...
            sqrt(GeometryTol));

        NumChecks = NumChecks+n;

        MaxError = max(MaxError,e);
    end
end



function Consolidated = FindConsolidation(Loaded)
% Locate a consolidation output in a loaded MAT
% file without assuming its saved variable name.

    Required = {'Curves','ConfigurationMetadata'};

    if all(isfield(Loaded,Required))

        Consolidated = Loaded;

        return;
    end

    Names = fieldnames(Loaded);

    Candidates = cell(0,1);

    for q = 1:numel(Names)

        Current = Loaded.(Names{q});

        if isstruct(Current) && ...
                isscalar(Current) && ...
                all(isfield(Current,Required))

            Candidates{end+1} = Current;
        end
    end

    assert(numel(Candidates) == 1, ...
        ['Expected exactly one consolidation ', ...
        'structure in the empirical MAT file.']);

    Consolidated = Candidates{1};
end



function [NumChecks,MaxError] = CompareNumeric(A,B,Tol)
% Compare numerical dimensions, finite values and
% absolute numerical agreement.

    assert(isequal(size(A),size(B)), ...
        'Numerical comparison dimension mismatch.');

    A = double(A);

    B = double(B);

    assert(all(isfinite(A(:))), ...
        'Nonfinite actual numerical values.');

    assert(all(isfinite(B(:))), ...
        'Nonfinite expected numerical values.');

    Difference = abs(A-B);

    if isempty(Difference)

        MaxError = 0;

    else

        MaxError = max(Difference(:));
    end

    assert(all(Difference(:) <= Tol), ...
        'Maximum numerical error %.16g exceeds %.16g.', ...
        MaxError,Tol);

    NumChecks = numel(A);
end



function ExpectFailure(varargin)
% Require rejection of an invalid embedding input.

    Rejected = false;

    try

        Paper3_EmbedPredictionCurves(varargin{:});

    catch

        Rejected = true;
    end

    assert(Rejected, ...
        'An invalid embedding input was accepted.');
end



function Report = RecordPass( ...
    Report,Test,NumChecks,MaxError)
% Record and display a successfully completed test.

    Report.Executed(Test) = true;

    Report.Passed(Test) = true;

    Report.NumChecks(Test) = NumChecks;

    Report.MaxError(Test) = MaxError;

    fprintf('Test %02d passed: %s\n', ...
        Test,char(Report.Description(Test)));

    fprintf('  Checks: %d | Maximum error: %.12g\n\n', ...
        NumChecks,MaxError);
end