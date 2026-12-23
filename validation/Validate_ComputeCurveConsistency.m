% Validate_ComputeCurveConsistency
%
% Validate Paper3_ComputeCurveConsistency using
% analytical examples, independent computations,
% and synthetic Paper 3 prediction curves.
%
% DESCRIPTION
%
%   Verifies descriptive cross-session agreement
%   measures, including Spearman correlation,
%   Pearson correlation, mean absolute difference,
%   and signed REST2 minus REST1 bias.
%
%   Tests analytical properties, tied ranks,
%   constant curves, numerical precision, vector
%   orientation, nonuniform spectral coordinates,
%   and invalid input rejection.
%
%   Also verifies agreement with historical
%   statistical expressions using synthetic
%   prediction arrays representative of all
%   seven Paper 3 methodological layers.
%
% REQUIREMENTS
%
%   Paper3_ComputeCurveConsistency
%
%   Statistics and Machine Learning Toolbox
%
% NOTES
%
%   - No empirical imaging data are required.
%
%   - No archived prediction partitions are
%     required.
%
%   - Historical averaging and numerical precision
%     conventions are reproduced using synthetic
%     prediction arrays.
%
%   - Layer 7 joint features are evaluated over
%     restricted spectral support.
%
%   - No existing archives are modified.
%
% SEE ALSO
%
%   Validate_ComputeContrastStatistics,
%   Validate_ComputeCrossSessionFindings,
%   Validate_CompareCurves.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


Stream = RandStream('mt19937ar','Seed',271828);


NumTests = 12;

Passed = false(NumTests,1);


Tolerance = 1e-12;

SingleTolerance = 1e-5;


NumMetadataChecks = 0;

NumIdentityChecks = 0;

NumOffsetChecks = 0;

NumAffineChecks = 0;

NumIndependentChecks = 0;

NumConstantChecks = 0;

NumReversalChecks = 0;

NumOrientationChecks = 0;

NumPrecisionChecks = 0;

NumSpectralChecks = 0;

NumHistoricalChecks = 0;

NumPaper3Curves = 0;

NumPaper3Checks = 0;

NumRestrictedCurves = 0;


NumRejected = 0;

NumExpectedRejected = 0;


MaxAnalyticalError = 0;

MaxIndependentError = 0;

MaxReversalError = 0;

MaxOrientationError = 0;

MaxPrecisionDifference = 0;

MaxSpectralError = 0;

MaxHistoricalError = 0;

MaxPaper3Error = 0;


X = unique([5:2:216,216])'/216;

NK = numel(X);


fprintf('\nCurve consistency validation\n');

fprintf('============================\n\n');


fprintf('Reference spectral cutoffs: %d\n',NK);

fprintf('Double tolerance: %.12g\n',Tolerance);

fprintf('Single tolerance: %.12g\n\n', ...
    SingleTolerance);



%% 2. Test 1: Output structure and metadata

A = [0.02;0.04;0.08;0.12;0.09];

B = [0.03;0.05;0.07;0.10;0.08];


CurrentX = [0.05;0.10;0.25;0.50;1];


C = Paper3_ComputeCurveConsistency( ...
    CurrentX,A,B);


ExpectedFields = { ...
    'X', ...
    'NumCutoffs', ...
    'SpearmanRho', ...
    'PearsonR', ...
    'MeanAbsoluteDifference', ...
    'BiasREST2MinusREST1'};


assert(isscalar(C));


assert(isequal( ...
    sort(fieldnames(C)), ...
    sort(ExpectedFields(:))), ...
    'Unexpected curve consistency fields.');


assert(isequal(C.X,CurrentX));


assert(isa(C.X,'double'));


assert(iscolumn(C.X));


assert(C.NumCutoffs == numel(CurrentX));


Metrics = GetMetrics(C);


assert(isequal(size(Metrics),[1,4]));


assert(all(isfinite(Metrics)));


assert(abs(C.MeanAbsoluteDifference-0.012) ...
    <= Tolerance);


assert(abs(C.BiasREST2MinusREST1+0.004) ...
    <= Tolerance);


NumMetadataChecks = 10;


for f = 3:numel(ExpectedFields)

    Value = C.(ExpectedFields{f});


    assert(isa(Value,'double'));

    assert(isscalar(Value));


    NumMetadataChecks = NumMetadataChecks+2;
end


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Metadata checks: %d\n', ...
    NumMetadataChecks);



%% 3. Test 2: Identical performance curves

Lengths = [2,5,40,106,107];


for n = 1:numel(Lengths)

    N = Lengths(n);


    CurrentX = linspace(0.025,1,N)';


    for r = 1:20

        A = randn(Stream,N,1);


        C = Paper3_ComputeCurveConsistency( ...
            CurrentX,A,A);


        Expected = [1,1,0,0];


        Error = max(abs( ...
            GetMetrics(C)-Expected));


        assert(Error <= Tolerance);


        assert(C.MeanAbsoluteDifference == 0);

        assert(C.BiasREST2MinusREST1 == 0);


        MaxAnalyticalError = max( ...
            MaxAnalyticalError,Error);


        NumIdentityChecks = NumIdentityChecks+4;
    end
end


Passed(2) = true;


fprintf('Test 2 passed: identical curves.\n');

fprintf('  Analytical metric checks: %d\n', ...
    NumIdentityChecks);



%% 4. Test 3: Additive offsets and signed bias

Offsets = [-0.20,-0.05,-0.01,0,0.01,0.05,0.20];


for r = 1:20

    A = 0.1*randn(Stream,NK,1);


    for o = 1:numel(Offsets)

        Offset = Offsets(o);


        B = A+Offset;


        C = Paper3_ComputeCurveConsistency(X,A,B);


        Expected = [1,1,abs(Offset),Offset];


        Error = max(abs( ...
            GetMetrics(C)-Expected));


        assert(Error <= Tolerance);


        MaxAnalyticalError = max( ...
            MaxAnalyticalError,Error);


        NumOffsetChecks = NumOffsetChecks+4;
    end
end


Passed(3) = true;


fprintf('Test 3 passed: additive offsets.\n');

fprintf('  Analytical metric checks: %d\n', ...
    NumOffsetChecks);



%% 5. Test 4: Affine transformations

Scales = [-3,-1,-0.5,0.5,1,3];

Offsets = [-0.10,0,0.10];


% Use exactly representable dyadic values to
% avoid introducing artificial rank differences
% through floating-point rounding.

A = (-53:53)'/128;


for s = 1:numel(Scales)

    Scale = Scales(s);


    for o = 1:numel(Offsets)

        Offset = Offsets(o);


        B = Scale*A+Offset;


        C = Paper3_ComputeCurveConsistency(X,A,B);


        Difference = (Scale-1)*A+Offset;


        Expected = [ ...
            sign(Scale), ...
            sign(Scale), ...
            mean(abs(Difference)), ...
            mean(Difference)];


        Error = max(abs( ...
            GetMetrics(C)-Expected));


        assert(Error <= Tolerance);


        MaxAnalyticalError = max( ...
            MaxAnalyticalError,Error);


        NumAffineChecks = NumAffineChecks+4;
    end
end


Passed(4) = true;


fprintf('Test 4 passed: affine transformations.\n');

fprintf('  Analytical metric checks: %d\n', ...
    NumAffineChecks);



%% 6. Test 5: Independent correlation reference

Lengths = [5,10,40,106,107];


for n = 1:numel(Lengths)

    N = Lengths(n);


    CurrentX = linspace(0.025,1,N)';


    for r = 1:100


        %% 6.1. Continuous performance curves

        A = randn(Stream,N,1);

        B = 0.4*A+randn(Stream,N,1);


        C = Paper3_ComputeCurveConsistency( ...
            CurrentX,A,B);


        Expected = IndependentMetrics(A,B);


        Error = max(abs( ...
            GetMetrics(C)-Expected));


        assert(Error <= Tolerance);


        MaxIndependentError = max( ...
            MaxIndependentError,Error);


        NumIndependentChecks = ...
            NumIndependentChecks+4;



        %% 6.2. Performance curves with tied ranks

        A = round(2*randn(Stream,N,1));

        B = round(2*randn(Stream,N,1));


        % Guarantee nonconstant curves while
        % retaining the remaining tied values.

        A(1:2) = [-1;1];

        B(1:2) = [1;-1];


        C = Paper3_ComputeCurveConsistency( ...
            CurrentX,A,B);


        Expected = IndependentMetrics(A,B);


        Error = max(abs( ...
            GetMetrics(C)-Expected));


        assert(Error <= Tolerance);


        MaxIndependentError = max( ...
            MaxIndependentError,Error);


        NumIndependentChecks = ...
            NumIndependentChecks+4;
    end
end


Passed(5) = true;


fprintf('Test 5 passed: independent correlation reference.\n');

fprintf('  Independent metric checks: %d\n', ...
    NumIndependentChecks);

fprintf('  Maximum independent error: %.12g\n', ...
    MaxIndependentError);



%% 7. Test 6: Constant curves

Variable = linspace(-0.05,0.15,NK)';

Constant1 = 0.05*ones(NK,1);

Constant2 = -0.02*ones(NK,1);

Zero = zeros(NK,1);


Cases = { ...
    Constant1,Constant1; ...
    Constant1,Constant2; ...
    Constant1,Variable; ...
    Variable,Constant1; ...
    Zero,Variable; ...
    Variable,Zero; ...
    Zero,Zero};


Classes = {'double','single'};


for p = 1:numel(Classes)

    for c = 1:size(Cases,1)

        A = cast(Cases{c,1},Classes{p});

        B = cast(Cases{c,2},Classes{p});


        C = Paper3_ComputeCurveConsistency(X,A,B);


        assert(isnan(C.SpearmanRho));

        assert(isnan(C.PearsonR));


        ExpectedMAD = double(mean(abs(B-A)));

        ExpectedBias = double(mean(B-A));


        assert(C.MeanAbsoluteDifference == ...
            ExpectedMAD);


        assert(C.BiasREST2MinusREST1 == ...
            ExpectedBias);


        NumConstantChecks = NumConstantChecks+4;
    end
end


Passed(6) = true;


fprintf('Test 6 passed: constant curves.\n');

fprintf('  Constant-curve configurations: %d\n', ...
    size(Cases,1)*numel(Classes));

fprintf('  Metric checks: %d\n',NumConstantChecks);



%% 8. Test 7: Session reversal invariance

Classes = {'double','single'};


for p = 1:numel(Classes)

    for r = 1:100

        A = cast( ...
            randn(Stream,NK,1),Classes{p});


        B = cast( ...
            randn(Stream,NK,1),Classes{p});


        C1 = Paper3_ComputeCurveConsistency(X,A,B);

        C2 = Paper3_ComputeCurveConsistency(X,B,A);


        Expected = GetMetrics(C1);


        Expected(4) = -Expected(4);


        Error = max(abs( ...
            GetMetrics(C2)-Expected));


        if strcmp(Classes{p},'single')

            CurrentTolerance = SingleTolerance;

        else

            CurrentTolerance = Tolerance;
        end


        assert(Error <= CurrentTolerance);


        assert(C1.MeanAbsoluteDifference == ...
            C2.MeanAbsoluteDifference);


        assert(C1.BiasREST2MinusREST1 == ...
            -C2.BiasREST2MinusREST1);


        MaxReversalError = max( ...
            MaxReversalError,Error);


        NumReversalChecks = NumReversalChecks+4;
    end
end


Passed(7) = true;


fprintf('Test 7 passed: session reversal invariance.\n');

fprintf('  Reversal metric checks: %d\n', ...
    NumReversalChecks);

fprintf('  Maximum reversal error: %.12g\n', ...
    MaxReversalError);



%% 9. Test 8: Orientation and numerical precision

Orientations = logical(dec2bin(0:7,3)-'0');


Classes = {'double','single'};



%% 9.1. Vector orientation

for p = 1:numel(Classes)

    for r = 1:20

        A = cast( ...
            randn(Stream,NK,1),Classes{p});


        B = cast( ...
            randn(Stream,NK,1),Classes{p});


        Reference = ...
            Paper3_ComputeCurveConsistency(X,A,B);


        for o = 1:size(Orientations,1)

            CurrentX = X;

            CurrentA = A;

            CurrentB = B;


            if Orientations(o,1)

                CurrentX = CurrentX';
            end


            if Orientations(o,2)

                CurrentA = CurrentA';
            end


            if Orientations(o,3)

                CurrentB = CurrentB';
            end


            C = Paper3_ComputeCurveConsistency( ...
                CurrentX,CurrentA,CurrentB);


            assert(isequaln(C,Reference));


            Error = max(abs( ...
                GetMetrics(C)-GetMetrics(Reference)));


            MaxOrientationError = max( ...
                MaxOrientationError,Error);


            NumOrientationChecks = ...
                NumOrientationChecks+4;
        end
    end
end



%% 9.2. Single versus double precision

for r = 1:100

    A = 0.1*randn(Stream,NK,1);

    B = 0.5*A+0.1*randn(Stream,NK,1);


    ASingle = single(A);

    BSingle = single(B);


    % Compare calculations on the same quantized
    % values, isolating arithmetic precision from
    % changes in the input data.

    CDouble = Paper3_ComputeCurveConsistency( ...
        X,double(ASingle),double(BSingle));


    CSingle = Paper3_ComputeCurveConsistency( ...
        X,ASingle,BSingle);


    Error = max(abs( ...
        GetMetrics(CDouble)-GetMetrics(CSingle)));


    assert(Error <= SingleTolerance);


    assert(isa(CSingle.SpearmanRho,'double'));

    assert(isa(CSingle.PearsonR,'double'));

    assert(isa(CSingle.MeanAbsoluteDifference, ...
        'double'));

    assert(isa(CSingle.BiasREST2MinusREST1, ...
        'double'));


    MaxPrecisionDifference = max( ...
        MaxPrecisionDifference,Error);


    NumPrecisionChecks = NumPrecisionChecks+4;
end


Passed(8) = true;


fprintf('Test 8 passed: orientation and precision.\n');

fprintf('  Orientation metric checks: %d\n', ...
    NumOrientationChecks);

fprintf('  Precision metric checks: %d\n', ...
    NumPrecisionChecks);

fprintf('  Maximum orientation error: %.12g\n', ...
    MaxOrientationError);

fprintf('  Maximum single/double difference: %.12g\n', ...
    MaxPrecisionDifference);



%% 10. Test 9: Nonuniform spectral support

N = 5;


A = [0.02;0.04;0.08;0.10;0.12];

B = A+[0;0;0;0;0.10];


Grids = { ...
    linspace(0.025,1,N)'; ...
    [0.025;0.10;0.30;0.60;1]; ...
    [0.025;0.80;0.90;0.95;1]; ...
    [0.025;0.03;0.04;0.05;1]; ...
    [0.20;0.30;0.40;0.50;0.60]};


Reference = Paper3_ComputeCurveConsistency( ...
    Grids{1},A,B);


for g = 1:numel(Grids)

    CurrentX = Grids{g};


    C = Paper3_ComputeCurveConsistency( ...
        CurrentX,A,B);


    assert(isequal(C.X,CurrentX));


    Error = max(abs( ...
        GetMetrics(C)-GetMetrics(Reference)));


    assert(Error == 0);


    assert(abs(C.MeanAbsoluteDifference-0.02) ...
        <= Tolerance);


    assert(abs(C.BiasREST2MinusREST1-0.02) ...
        <= Tolerance);


    MaxSpectralError = max( ...
        MaxSpectralError,Error);


    NumSpectralChecks = NumSpectralChecks+4;
end



%% 10.1. Distinguish unweighted and integrated bias

CurrentX = Grids{4};


Difference = B-A;


UnweightedBias = mean(Difference);


IntegratedBias = trapz(CurrentX,Difference)/ ...
    (CurrentX(end)-CurrentX(1));


C = Paper3_ComputeCurveConsistency( ...
    CurrentX,A,B);


assert(C.BiasREST2MinusREST1 == UnweightedBias);


assert(abs(IntegratedBias-UnweightedBias) ...
    > 0.01);


NumSpectralChecks = NumSpectralChecks+2;


Passed(9) = true;


fprintf('Test 9 passed: unweighted spectral agreement.\n');

fprintf('  Spectral support checks: %d\n', ...
    NumSpectralChecks);

fprintf('  Unweighted bias: %.12g\n', ...
    UnweightedBias);

fprintf('  Integrated bias: %.12g\n', ...
    IntegratedBias);

fprintf('  Maximum grid-dependent error: %.12g\n', ...
    MaxSpectralError);



%% 11. Test 10: Historical-expression equivalence

Lengths = [5,40,106,107];


Classes = {'double','single'};


for p = 1:numel(Classes)

    for n = 1:numel(Lengths)

        N = Lengths(n);


        CurrentX = linspace(0.025,1,N)';


        for r = 1:100

            A = cast( ...
                randn(Stream,N,1),Classes{p});


            B = cast( ...
                0.3*double(A)+randn(Stream,N,1), ...
                Classes{p});


            C = Paper3_ComputeCurveConsistency( ...
                CurrentX,A,B);


            Expected = HistoricalMetrics(A,B);


            Observed = GetMetrics(C);


            assert(isequaln(Observed,Expected), ...
                'Historical expression mismatch.');


            Error = max(abs(Observed-Expected));


            MaxHistoricalError = max( ...
                MaxHistoricalError,Error);


            NumHistoricalChecks = ...
                NumHistoricalChecks+4;
        end
    end
end


Passed(10) = true;


fprintf('Test 10 passed: historical expressions.\n');

fprintf('  Exact historical metric comparisons: %d\n', ...
    NumHistoricalChecks);

fprintf('  Maximum historical error: %.12g\n', ...
    MaxHistoricalError);



%% 12. Test 11: Paper 3 configurations

M = 100;

NumFactors = 4;

CognitionIndex = 2;


% Layer-specific configuration counts:
%
%   Layer 1: 8 atlas configurations
%   Layer 2: 5 structural edge properties
%   Layer 3: 4 historical harmonic configurations
%   Layer 4: 25 configurations including baseline
%   Layer 5: 7 graph operators
%   Layer 6: 5 configurations including baseline
%   Layer 7: 13 output features
%
% The baseline is included wherever appropriate
% for descriptive curve comparisons.

NumConfigurations = [8,5,4,25,7,5,13];


AtlasRegions = [68,114,216,446,126,172,274,504];


LayerCurves = zeros(7,1);

LayerChecks = zeros(7,1);



%% 12.1. Synthetic prediction arrays

for Layer = 1:7

    for c = 1:NumConfigurations(Layer)


        %% 12.1.1. Spectral coordinates

        if Layer == 1

            R = AtlasRegions(c);


            CurrentX = (0.025:0.025:1)';


            K = max(round(CurrentX*R),1);


            assert(numel(K) == 40);

            assert(K(end) == R);

        else

            CurrentX = X;
        end


        CurrentNK = numel(CurrentX);


        IsJoint = Layer == 7 && c >= 8;


        if IsJoint

            UseK = 1:CurrentNK-1;

            UseDirections = 1;

        else

            UseK = 1:CurrentNK;

            UseDirections = 1:2;
        end



        %% 12.1.2. Prediction array construction

        % Dimensions:
        %
        %   Cutoff x Split x Factor x Session
        %   x Direction

        Performance = single( ...
            0.05+0.03*randn(Stream, ...
            CurrentNK,M,NumFactors,2,2));


        % Add a shared spectral performance profile.

        Profile = single( ...
            0.04*sin(pi*CurrentX));


        Performance = Performance+ ...
            reshape(Profile,[],1,1,1,1);


        if IsJoint

            % Joint features are stored in the
            % first direction only. Their terminal
            % configuration is undefined.

            Performance(:,:,:,:,2) = NaN;

            Performance(end,:,:,:,1) = NaN;
        end



        %% 12.1.3. Historical averaging conventions

        if ismember(Layer,[1,2])

            MeanCurves = double(mean(Performance,2));

        elseif ismember(Layer,3:6)

            MeanCurves = mean(double(Performance),2);

        else

            MeanCurves = mean(Performance,2);
        end


        if Layer <= 5

            UseFactors = 1:NumFactors;

        else

            UseFactors = CognitionIndex;
        end



        %% 12.1.4. Cross-session curve agreement

        for b = UseFactors

            for d = UseDirections

                A = reshape( ...
                    MeanCurves(UseK,1,b,1,d),[],1);


                B = reshape( ...
                    MeanCurves(UseK,1,b,2,d),[],1);


                C = Paper3_ComputeCurveConsistency( ...
                    CurrentX(UseK),A,B);


                Expected = HistoricalMetrics(A,B);


                Observed = GetMetrics(C);


                assert(isequaln(Observed,Expected));


                assert(C.NumCutoffs == numel(UseK));


                assert(isequal( ...
                    C.X,CurrentX(UseK)));


                Error = max(abs( ...
                    Observed-Expected));


                MaxPaper3Error = max( ...
                    MaxPaper3Error,Error);


                NumPaper3Curves = NumPaper3Curves+1;

                NumPaper3Checks = NumPaper3Checks+4;


                LayerCurves(Layer) = ...
                    LayerCurves(Layer)+1;


                LayerChecks(Layer) = ...
                    LayerChecks(Layer)+4;


                if IsJoint

                    assert(C.NumCutoffs == 106);


                    assert(C.X(end) == 215/216);


                    NumRestrictedCurves = ...
                        NumRestrictedCurves+1;

                elseif Layer > 1

                    assert(C.NumCutoffs == 107);


                    assert(C.X(end) == 1);

                else

                    assert(C.NumCutoffs == 40);


                    assert(C.X(end) == 1);
                end
            end
        end
    end


    fprintf(['  Layer %d: %d configurations, ' ...
        '%d curve pairs, %d metric checks.\n'], ...
        Layer,NumConfigurations(Layer), ...
        LayerCurves(Layer),LayerChecks(Layer));
end



%% 12.2. Verify configuration counts

ExpectedLayerCurves = [ ...
    64; ...
    40; ...
    32; ...
    200; ...
    56; ...
    10; ...
    20];


assert(isequal(LayerCurves,ExpectedLayerCurves));


assert(NumPaper3Curves == 422);


assert(NumPaper3Checks == 1688);


assert(NumRestrictedCurves == 6);


Passed(11) = true;


fprintf('Test 11 passed: Paper 3 configurations.\n');

fprintf('  Methodological layers: 7\n');

fprintf('  Total configurations: %d\n', ...
    sum(NumConfigurations));

fprintf('  Cross-session curve pairs: %d\n', ...
    NumPaper3Curves);

fprintf('  Exact metric comparisons: %d\n', ...
    NumPaper3Checks);

fprintf('  Restricted joint-feature curves: %d\n', ...
    NumRestrictedCurves);

fprintf('  Maximum historical error: %.12g\n', ...
    MaxPaper3Error);



%% 13. Test 12: Invalid input rejection

A = linspace(0.02,0.12,NK)';

B = linspace(0.03,0.10,NK)';


Cases = cell(0,3);



%% 13.1. Invalid spectral coordinates

InvalidX = { ...
    []; ...
    NaN; ...
    Inf; ...
    X+1i; ...
    [X,X]; ...
    'invalid'};


for c = 1:numel(InvalidX)

    BadX = InvalidX{c};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCurveConsistency( ...
            BadX,A,B), ...
        sprintf('Invalid spectral input %d',c), ...
        ''};
end


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency( ...
        0.5,0.1,0.2), ...
    'Single spectral cutoff', ...
    'At least two spectral cutoffs'};


BadX = X;

BadX(2) = BadX(1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(BadX,A,B), ...
    'Repeated spectral coordinate', ...
    'Spectral coordinates must be strictly increasing'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(flip(X),A,B), ...
    'Decreasing spectral coordinates', ...
    'Spectral coordinates must be strictly increasing'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency( ...
        X(1:end-1),A,B), ...
    'Incorrect spectral support length', ...
    'Performance curves must match spectral support'};



%% 13.2. Invalid performance curves

InvalidCurves = { ...
    []; ...
    NaN(size(A)); ...
    Inf(size(A)); ...
    -Inf(size(A)); ...
    A+1i; ...
    [A,A]; ...
    int32(A); ...
    logical(A); ...
    'invalid'; ...
    {A}};


for c = 1:numel(InvalidCurves)

    Bad = InvalidCurves{c};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCurveConsistency(X,Bad,B), ...
        sprintf('Invalid REST1 curve %d',c), ...
        ''};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeCurveConsistency(X,A,Bad), ...
        sprintf('Invalid REST2 curve %d',c), ...
        ''};
end


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency( ...
        X,A(1:end-1),B), ...
    'Incorrect REST1 curve length', ...
    'Performance curves must match spectral support'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency( ...
        X,A,B(1:end-1)), ...
    'Incorrect REST2 curve length', ...
    'Performance curves must match spectral support'};



%% 13.3. Mixed numerical precision

Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,single(A),B), ...
    'Single REST1 and double REST2', ...
    'Performance curves must have the same class'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,A,single(B)), ...
    'Double REST1 and single REST2', ...
    'Performance curves must have the same class'};



%% 13.4. Undefined terminal configuration

Bad = A;

Bad(end) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,Bad,B), ...
    'Undefined terminal REST1 configuration', ...
    'finite'};


Bad = B;

Bad(end) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,A,Bad), ...
    'Undefined terminal REST2 configuration', ...
    'finite'};



%% 13.5. Overflow in cross-session differences

% Constant curves isolate difference overflow
% from correlation calculations.

Large = realmax('double')*ones(NK,1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,-Large,Large), ...
    'Double-precision difference overflow', ...
    'Nonfinite cross-session differences'};


Large = realmax('single')*ones(NK,1,'single');


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,-Large,Large), ...
    'Single-precision difference overflow', ...
    'Nonfinite cross-session differences'};



%% 13.6. Incorrect number of inputs

Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,A), ...
    'Missing REST2 curve', ...
    ''};


Cases(end+1,:) = { ...
    @() Paper3_ComputeCurveConsistency(X,A,B,1), ...
    'Unexpected additional argument', ...
    ''};



%% 13.7. Execute invalid input tests

for c = 1:size(Cases,1)

    ExpectFailure( ...
        Cases{c,1},Cases{c,2},Cases{c,3});


    NumRejected = NumRejected+1;
end


NumExpectedRejected = size(Cases,1);


assert(NumRejected == NumExpectedRejected);


Passed(12) = true;


fprintf('Test 12 passed: invalid input rejection.\n');

fprintf('  Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);



%% 14. Global validation summary

assert(all(Passed), ...
    'One or more curve consistency tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);

fprintf('Metadata checks: %d\n', ...
    NumMetadataChecks);

fprintf('Identical-curve metric checks: %d\n', ...
    NumIdentityChecks);

fprintf('Additive-offset metric checks: %d\n', ...
    NumOffsetChecks);

fprintf('Affine-transformation metric checks: %d\n', ...
    NumAffineChecks);

fprintf('Independent metric checks: %d\n', ...
    NumIndependentChecks);

fprintf('Constant-curve metric checks: %d\n', ...
    NumConstantChecks);

fprintf('Session reversal metric checks: %d\n', ...
    NumReversalChecks);

fprintf('Orientation metric checks: %d\n', ...
    NumOrientationChecks);

fprintf('Precision metric checks: %d\n', ...
    NumPrecisionChecks);

fprintf('Spectral support checks: %d\n', ...
    NumSpectralChecks);

fprintf('Exact historical metric comparisons: %d\n', ...
    NumHistoricalChecks);

fprintf('Paper 3 curve pairs: %d\n', ...
    NumPaper3Curves);

fprintf('Paper 3 metric comparisons: %d\n', ...
    NumPaper3Checks);

fprintf('Restricted joint-feature curves: %d\n', ...
    NumRestrictedCurves);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);


fprintf('\nMaximum numerical errors\n');

fprintf('  Analytical reference: %.12g\n', ...
    MaxAnalyticalError);

fprintf('  Independent reference: %.12g\n', ...
    MaxIndependentError);

fprintf('  Session reversal: %.12g\n', ...
    MaxReversalError);

fprintf('  Vector orientation: %.12g\n', ...
    MaxOrientationError);

fprintf('  Single/double difference: %.12g\n', ...
    MaxPrecisionDifference);

fprintf('  Spectral support: %.12g\n', ...
    MaxSpectralError);

fprintf('  Historical expressions: %.12g\n', ...
    MaxHistoricalError);

fprintf('  Paper 3 configurations: %.12g\n', ...
    MaxPaper3Error);


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll curve consistency tests passed.\n');



%% Local functions

function Metrics = GetMetrics(C)
% Extract descriptive agreement metrics in a
% standardized order.



    Metrics = [ ...
        C.SpearmanRho, ...
        C.PearsonR, ...
        C.MeanAbsoluteDifference, ...
        C.BiasREST2MinusREST1];

end



function Metrics = HistoricalMetrics(A,B)
% Reproduce historical descriptive statistical
% expressions while preserving input precision.



    A = A(:);

    B = B(:);


    Spearman = corr(A,B,'Type','Spearman');

    Pearson = corr(A,B,'Type','Pearson');


    MAD = mean(abs(B-A));

    Bias = mean(B-A);


    Metrics = [ ...
        double(Spearman), ...
        double(Pearson), ...
        double(MAD), ...
        double(Bias)];

end



function Metrics = IndependentMetrics(A,B)
% Independently compute descriptive agreement
% measures using explicit rank assignment and
% centered inner products.



    A = double(A(:));

    B = double(B(:));


    RankA = IndependentRanks(A);

    RankB = IndependentRanks(B);


    Spearman = IndependentPearson(RankA,RankB);

    Pearson = IndependentPearson(A,B);


    Difference = B-A;


    MAD = sum(abs(Difference))/numel(Difference);

    Bias = sum(Difference)/numel(Difference);


    Metrics = [Spearman,Pearson,MAD,Bias];

end



function Ranks = IndependentRanks(X)
% Assign average ranks to tied observations
% without using MATLAB's tiedrank function.



    X = X(:);


    N = numel(X);


    [Sorted,Order] = sort(X,'ascend');


    Ranks = zeros(N,1);


    First = 1;


    while First <= N

        Last = First;


        while Last < N && ...
                Sorted(Last+1) == Sorted(First)

            Last = Last+1;
        end


        AverageRank = (First+Last)/2;


        Ranks(Order(First:Last)) = AverageRank;


        First = Last+1;
    end

end



function R = IndependentPearson(A,B)
% Compute Pearson correlation using explicitly
% centered vectors and their inner product.



    A = double(A(:));

    B = double(B(:));


    A = A-sum(A)/numel(A);

    B = B-sum(B)/numel(B);


    Denominator = sqrt(sum(A.^2)*sum(B.^2));


    if Denominator == 0

        R = NaN;

    else

        R = sum(A.*B)/Denominator;
    end

end



function ExpectFailure(Action,Description,ExpectedMessage)
% Verify rejection of an invalid input and,
% where specified, its intended diagnostic.



    Rejected = false;


    try

        Action();

    catch ME

        Rejected = true;


        if ~isempty(ExpectedMessage)

            assert(contains( ...
                ME.message,ExpectedMessage, ...
                'IgnoreCase',true), ...
                ['Unexpected rejection reason for %s.\n' ...
                 'Expected: %s\nActual: %s'], ...
                Description,ExpectedMessage,ME.message);
        end


        fprintf('  Rejected: %s\n',Description);

        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was accepted: %s.',Description);

end