% Validate_ComputeAUCContrastStatistics
%
% Validate paired statistical inference from
% previously integrated normalized AUC values.
%
% DESCRIPTION
%
%   Independently validates corrected resampled
%   t-tests, Holm multiple-comparison correction,
%   metadata preservation and cross-session
%   reporting compatibility.
%
%   Particular attention is given to the
%   historical Layer 4 computational convention:
%
%       1. Integrate prediction curves.
%       2. Aggregate normalized AUC values.
%       3. Construct paired contrasts.
%       4. Perform statistical inference.
%
%   Synthetic factorial configurations are used
%   to validate kernel, sparsification and
%   density effects.
%
% REQUIREMENTS
%
%   Paper3_ComputeAUCContrastStatistics
%   Paper3_ComputeContrastStatistics
%   Paper3_ComputeCrossSessionFindings
%   GSPTB_ComputeNormalizedAUC
%   GSPTB_ComputeResamplingCorrection
%   GSPTB_CorrectedResampledTTest
%   GSPTB_HolmCorrection
%   Statistics and Machine Learning Toolbox
%
% NOTES
%
%   - No empirical imaging data are required.
%
%   - Synthetic effects have no scientific
%     interpretation.
%
%   - Historical Layer 4 expressions are
%     independently reconstructed.
%
%   - Archived resampling sizes are represented
%     using the previously verified distribution
%     of outer partition sizes.
%
%   - This script does not independently reload
%     the archived prediction partitions.
%
% SEE ALSO
%
%   Validate_ComputeContrastStatistics,
%   Validate_ComputeCrossSessionFindings,
%   Validate_CorrectedResampledTTest,
%   Validate_ComputeNormalizedAUC.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


Stream = RandStream('mt19937ar','Seed',271828);


Alpha = 0.05;

Tolerance = 1e-12;

ProbabilityTolerance = 1e-10;


NumTests = 16;


Passed = false(NumTests,1);

Counts = zeros(NumTests,1);

Errors = zeros(NumTests,1);


M = 100;

R = 216;


K = [5:2:215,216]';

X = K/R;

NK = numel(X);


NumTrain = 48+mod((1:M)',2);

NumTest = 60-NumTrain;


Info = MakeInfo(NumTrain,NumTest);


fprintf('\nAUC contrast statistical validation\n');

fprintf('===================================\n\n');

fprintf('Outer partitions: %d\n',M);

fprintf('Spectral cutoffs: %d\n',NK);

fprintf('Realized correction: %.12g\n', ...
    Info.Correction);

fprintf('Significance level: %.4f\n\n',Alpha);



%% 2. Construct synthetic paired contrasts

% Five scientific comparisons, two sessions
% and two filtering directions.

ComparisonNames = { ...
    'Cosine_minus_Raw', ...
    'Gaussian_minus_Raw', ...
    'Spearman_minus_Raw', ...
    'KNN_minus_MST', ...
    'DensityTrend'};


SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};


NumComparisons = numel(ComparisonNames);

H = NumComparisons*2*2;


Template = struct( ...
    'Name','', ...
    'Comparison','', ...
    'Session','', ...
    'Direction','', ...
    'X',[], ...
    'A',[], ...
    'B',[]);


Contrasts = repmat(Template,H,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:NumComparisons

            h = h+1;


            A = 0.08+0.03*randn(Stream,M,1);


            Effect = 0.005*(c-3) ...
                +0.002*(s-1) ...
                -0.003*(d-1);


            B = A+Effect ...
                +0.01*randn(Stream,M,1);


            Contrasts(h) = MakeContrast( ...
                ComparisonNames{c}, ...
                SessionNames{s}, ...
                DirectionNames{d}, ...
                X,A,B);
        end
    end
end


Stats = Paper3_ComputeAUCContrastStatistics( ...
    Contrasts,Info,Alpha);



%% 3. Test 1: Output structure and metadata

RequiredFields = { ...
    'NumContrasts', ...
    'NumSplits', ...
    'NumTrain', ...
    'NumTest', ...
    'Correction', ...
    'Alpha', ...
    'CorrectionMethod', ...
    'P', ...
    'PHolm', ...
    'Significant', ...
    'Results'};


RequiredResultFields = { ...
    'Name', ...
    'Comparison', ...
    'Session', ...
    'Direction', ...
    'NumCutoffs', ...
    'X', ...
    'IntegrationBounds', ...
    'IntegrationRange', ...
    'PrecisionA', ...
    'PrecisionB', ...
    'AUCA', ...
    'AUCB', ...
    'Difference', ...
    'Statistics', ...
    'P', ...
    'PHolm', ...
    'Significant'};


assert(isscalar(Stats));

assert(all(isfield(Stats,RequiredFields)));

assert(all(isfield(Stats.Results, ...
    RequiredResultFields)));


Checks = [ ...
    Stats.NumContrasts == H; ...
    Stats.NumSplits == M; ...
    isequal(Stats.NumTrain,NumTrain); ...
    isequal(Stats.NumTest,NumTest); ...
    Stats.Correction == Info.Correction; ...
    Stats.Alpha == Alpha; ...
    strcmp(Stats.CorrectionMethod,'Holm'); ...
    isequal(size(Stats.P),[H,1]); ...
    isequal(size(Stats.PHolm),[H,1]); ...
    isequal(size(Stats.Significant),[H,1]); ...
    islogical(Stats.Significant); ...
    isequal(size(Stats.Results),[H,1])];


assert(all(Checks));


Counts(1) = numel(RequiredFields) ...
    +numel(RequiredResultFields) ...
    +numel(Checks)+1;


for h = 1:H

    C = Contrasts(h);

    Q = Stats.Results(h);


    Checks = [ ...
        strcmp(Q.Name,C.Name); ...
        strcmp(Q.Comparison,C.Comparison); ...
        strcmp(Q.Session,C.Session); ...
        strcmp(Q.Direction,C.Direction); ...
        Q.NumCutoffs == NK; ...
        isequal(Q.X,X); ...
        isequal(Q.IntegrationBounds,[X(1),X(end)]); ...
        Q.IntegrationRange == X(end)-X(1); ...
        strcmp(Q.PrecisionA,'double'); ...
        strcmp(Q.PrecisionB,'double'); ...
        isequal(Q.AUCA,C.A(:)); ...
        isequal(Q.AUCB,C.B(:)); ...
        isequal(Q.Difference,C.B(:)-C.A(:)); ...
        Q.P == Stats.P(h); ...
        Q.PHolm == Stats.PHolm(h); ...
        Q.Significant == Stats.Significant(h)];


    assert(all(Checks));


    Counts(1) = Counts(1)+numel(Checks);
end


DefaultStats = Paper3_ComputeAUCContrastStatistics( ...
    Contrasts,Info);


EmptyAlphaStats = ...
    Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,Info,[]);


assert(isequaln(DefaultStats,Stats));

assert(isequaln(EmptyAlphaStats,Stats));


Counts(1) = Counts(1)+2;


Passed(1) = true;


fprintf('Test 1 passed: output structure and metadata.\n');

fprintf('  Checks: %d\n',Counts(1));



%% 4. Test 2: Exact delegation to corrected t-test

for h = 1:H

    C = Contrasts(h);


    Expected = GSPTB_CorrectedResampledTTest( ...
        C.A,C.B,NumTrain,NumTest,Alpha);


    Observed = Stats.Results(h).Statistics;


    assert(isequaln(Observed,Expected));


    assert(Stats.P(h) == Expected.P);


    Counts(2) = Counts(2)+2;
end


Passed(2) = true;


fprintf('Test 2 passed: exact statistical delegation.\n');

fprintf('  Exact comparisons: %d\n',Counts(2));



%% 5. Test 3: Independent inferential statistics

[Counts(3),Errors(3),ReferenceP] = ...
    CheckIndependentInference( ...
        Stats,Contrasts,Info,Alpha, ...
        Tolerance,ProbabilityTolerance);


Passed(3) = true;


fprintf('Test 3 passed: independent inference.\n');

fprintf('  Inferential checks: %d\n',Counts(3));

fprintf('  Maximum scaled error: %.12g\n',Errors(3));



%% 6. Test 4: Independent Holm correction

ExpectedHolm = IndependentHolm(ReferenceP);


Errors(4) = CompareNumeric( ...
    Stats.PHolm,ExpectedHolm,ProbabilityTolerance);


assert(isequal( ...
    Stats.Significant,ExpectedHolm < Alpha));


assert(all(Stats.PHolm >= Stats.P));


assert(all(Stats.PHolm <= 1));


Counts(4) = 4*H;



%% 6.1. Additional synthetic hypothesis families

FamilySizes = [1,2,8,16,20,24,28,32,48];


for n = FamilySizes

    Current = repmat(Template,n,1);


    for h = 1:n

        A = randn(Stream,M,1)*0.03;


        B = A+0.02*randn(Stream,M,1) ...
            +0.03*randn(Stream,1,1);


        Current(h) = MakeContrast( ...
            sprintf('Comparison_%03d',h), ...
            'REST1','low',X,A,B);
    end


    Q = Paper3_ComputeAUCContrastStatistics( ...
        Current,Info,Alpha);


    Expected = IndependentHolm(Q.P);


    Error = CompareNumeric( ...
        Q.PHolm,Expected,ProbabilityTolerance);


    Errors(4) = max(Errors(4),Error);


    assert(isequal(Q.Significant,Expected < Alpha));


    Counts(4) = Counts(4)+2*n;
end


Passed(4) = true;


fprintf('Test 4 passed: independent Holm correction.\n');

fprintf('  Holm and decision checks: %d\n',Counts(4));

fprintf('  Maximum Holm error: %.12g\n',Errors(4));



%% 7. Test 5: Hypothesis ordering invariance

NumPermutations = 100;


for n = 1:NumPermutations

    Order = randperm(Stream,H);


    Q = Paper3_ComputeAUCContrastStatistics( ...
        Contrasts(Order),Info,Alpha);


    assert(isequal(Q.P,Stats.P(Order(:))));


    assert(isequal(Q.PHolm,Stats.PHolm(Order(:))));


    assert(isequal( ...
        Q.Significant,Stats.Significant(Order(:))));


    assert(isequaln( ...
        Q.Results,Stats.Results(Order(:))));


    Counts(5) = Counts(5)+4*H;
end


Passed(5) = true;


fprintf('Test 5 passed: hypothesis ordering invariance.\n');

fprintf('  Permutations: %d\n',NumPermutations);

fprintf('  Exact ordering checks: %d\n',Counts(5));



%% 8. Test 6: Multiple-comparison family isolation

% Use a controlled family with tied raw
% p-values near the significance threshold.
%
% A hypothesis can be significant alone but
% nonsignificant when included in a larger
% correction family.

Noise = randn(Stream,M,1);


Noise = Noise-mean(Noise);


Noise = Noise/std(Noise,0);


TargetP = 0.02;


TargetT = -tinv(TargetP/2,M-1);


TargetEffect = TargetT*sqrt(Info.Correction);


Family = repmat(Template,4,1);


for h = 1:4

    Family(h) = MakeContrast( ...
        sprintf('Family_%d',h), ...
        'REST1','low',X, ...
        zeros(M,1),Noise+TargetEffect);
end


Full = Paper3_ComputeAUCContrastStatistics( ...
    Family,Info,Alpha);


for h = 1:4

    Single = Paper3_ComputeAUCContrastStatistics( ...
        Family(h),Info,Alpha);


    assert(isequaln( ...
        Single.Results.Statistics, ...
        Full.Results(h).Statistics));


    assert(Single.P == Full.P(h));


    assert(Single.PHolm == Single.P);


    assert(Single.Significant);


    assert(~Full.Significant(h));


    Error = CompareNumeric( ...
        Full.PHolm(h),4*Single.P, ...
        ProbabilityTolerance);


    Errors(6) = max(Errors(6),Error);


    Counts(6) = Counts(6)+6;
end



%% 8.1. Custom significance levels

for CurrentAlpha = [0.01,0.05,0.10,0.20]

    Q = Paper3_ComputeAUCContrastStatistics( ...
        Family,Info,CurrentAlpha);


    assert(isequal(Q.P,Full.P));


    assert(isequal(Q.PHolm,Full.PHolm));


    assert(isequal( ...
        Q.Significant,Q.PHolm < CurrentAlpha));


    assert(Q.Alpha == CurrentAlpha);


    Counts(6) = Counts(6)+3*numel(Family)+1;
end


Passed(6) = true;


fprintf('Test 6 passed: correction family isolation.\n');

fprintf('  Family and threshold checks: %d\n',Counts(6));

fprintf('  Single-hypothesis adjusted p: %.8f\n', ...
    Single.PHolm);

fprintf('  Four-hypothesis adjusted p: %.8f\n', ...
    Full.PHolm(1));



%% 9. Test 7: Sign reversal and paired direction

Reversed = Contrasts;


for h = 1:H

    Reversed(h).A = Contrasts(h).B;


    Reversed(h).B = Contrasts(h).A;
end


Q = Paper3_ComputeAUCContrastStatistics( ...
    Reversed,Info,Alpha);


for h = 1:H

    A = Stats.Results(h);

    B = Q.Results(h);


    assert(isequal(B.Difference,-A.Difference));


    S1 = A.Statistics;

    S2 = B.Statistics;


    Expected = [ ...
        -S1.MeanDifference, ...
         S1.StdDifference, ...
         S1.VarianceDifference, ...
         S1.SE, ...
        -S1.T, ...
         S1.P, ...
        -S1.CI(2), ...
        -S1.CI(1)];


    Observed = [ ...
        S2.MeanDifference, ...
        S2.StdDifference, ...
        S2.VarianceDifference, ...
        S2.SE, ...
        S2.T, ...
        S2.P, ...
        S2.CI(1), ...
        S2.CI(2)];


    Error = CompareNumeric( ...
        Observed,Expected,Tolerance);


    Errors(7) = max(Errors(7),Error);


    Counts(7) = Counts(7)+M+8;
end


Error = CompareNumeric( ...
    Q.PHolm,Stats.PHolm,ProbabilityTolerance);


Errors(7) = max(Errors(7),Error);


assert(isequal(Q.Significant,Stats.Significant));


Counts(7) = Counts(7)+2*H;


Passed(7) = true;


fprintf('Test 7 passed: paired effect direction.\n');

fprintf('  Sign-reversal checks: %d\n',Counts(7));

fprintf('  Maximum reversal error: %.12g\n',Errors(7));



%% 10. Test 8: Vector orientation invariance

for Mode = 1:8

    Current = Contrasts;


    for h = 1:H

        if bitget(Mode-1,1)

            Current(h).A = Current(h).A(:)';
        end


        if bitget(Mode-1,2)

            Current(h).B = Current(h).B(:)';
        end


        if bitget(Mode-1,3)

            Current(h).X = Current(h).X(:)';
        end
    end


    CurrentInfo = Info;


    CurrentInfo.NumTrain = NumTrain(:)';

    CurrentInfo.NumTest = NumTest(:)';

    CurrentInfo.SessionNames = ...
        Info.SessionNames(:);

    CurrentInfo.DirectionNames = ...
        Info.DirectionNames(:);


    Q = Paper3_ComputeAUCContrastStatistics( ...
        Current(:)',CurrentInfo,Alpha);


    assert(isequaln(Q,Stats));


    Counts(8) = Counts(8)+H;
end


Passed(8) = true;


fprintf('Test 8 passed: vector orientation invariance.\n');

fprintf('  Orientation configurations: 8\n');

fprintf('  Exact contrast comparisons: %d\n',Counts(8));



%% 11. Test 9: Prediction precision

PrecisionPairs = { ...
    'double','double'; ...
    'single','single'; ...
    'single','double'; ...
    'double','single'};


MaxQuantizationEffect = 0;


for p = 1:size(PrecisionPairs,1)

    Current = Contrasts;


    for h = 1:H

        Current(h).A = cast( ...
            Current(h).A,PrecisionPairs{p,1});


        Current(h).B = cast( ...
            Current(h).B,PrecisionPairs{p,2});
    end


    Q = Paper3_ComputeAUCContrastStatistics( ...
        Current,Info,Alpha);


    for h = 1:H

        A = double(Current(h).A(:));

        B = double(Current(h).B(:));


        Expected = GSPTB_CorrectedResampledTTest( ...
            A,B,NumTrain,NumTest,Alpha);


        Observed = Q.Results(h);


        assert(isequaln( ...
            Observed.Statistics,Expected));


        assert(isequal(Observed.AUCA,A));


        assert(isequal(Observed.AUCB,B));


        assert(isequal(Observed.Difference,B-A));


        assert(isa(Observed.Difference,'double'));


        assert(strcmp( ...
            Observed.PrecisionA,PrecisionPairs{p,1}));


        assert(strcmp( ...
            Observed.PrecisionB,PrecisionPairs{p,2}));


        QuantizationEffect = abs( ...
            Observed.Difference ...
            -Stats.Results(h).Difference);


        MaxQuantizationEffect = max( ...
            MaxQuantizationEffect, ...
            max(QuantizationEffect));


        Counts(9) = Counts(9)+3*M+4;
    end


    [NumChecks,Error] = CheckIndependentInference( ...
        Q,Current,Info,Alpha, ...
        Tolerance,ProbabilityTolerance);


    Counts(9) = Counts(9)+NumChecks;


    Errors(9) = max(Errors(9),Error);
end


Passed(9) = true;


fprintf('Test 9 passed: prediction precision.\n');

fprintf('  Precision configurations: %d\n', ...
    size(PrecisionPairs,1));

fprintf('  Precision checks: %d\n',Counts(9));

fprintf('  Maximum scaled validation error: %.12g\n', ...
    Errors(9));

fprintf('  Maximum paired quantization effect: %.12g\n', ...
    MaxQuantizationEffect);



%% 12. Test 10: Degenerate and zero-reference tests

% Exact constant differences are constructed
% using zero references to avoid introducing
% subtraction-related floating-point variation.

Degenerate = repmat(Template,4,1);


Degenerate(1) = MakeContrast( ...
    'Identical','REST1','low',X, ...
    ones(M,1),ones(M,1));


Degenerate(2) = MakeContrast( ...
    'ConstantPositive','REST1','low',X, ...
    zeros(M,1),0.125*ones(M,1));


Degenerate(3) = MakeContrast( ...
    'ConstantNegative','REST1','low',X, ...
    zeros(M,1),-0.125*ones(M,1));


Degenerate(4) = MakeContrast( ...
    'VariableSlope','REST1','low',X, ...
    zeros(M,1), ...
    0.02+0.01*randn(Stream,M,1));


Q = Paper3_ComputeAUCContrastStatistics( ...
    Degenerate,Info,Alpha);


ExpectedT = [0,Inf,-Inf];

ExpectedP = [1,0,0];

ExpectedMean = [0,0.125,-0.125];


for h = 1:3

    C = Q.Results(h).Statistics;


    assert(C.MeanDifference == ExpectedMean(h));

    assert(C.StdDifference == 0);

    assert(C.VarianceDifference == 0);

    assert(C.SE == 0);

    assert(C.T == ExpectedT(h));

    assert(C.P == ExpectedP(h));

    assert(all(C.CI == ExpectedMean(h)));


    Counts(10) = Counts(10)+8;
end


assert(Q.PHolm(1) == 1);

assert(Q.PHolm(2) == 0);

assert(Q.PHolm(3) == 0);


Counts(10) = Counts(10)+3;


[NumChecks,Error] = CheckIndependentInference( ...
    Q,Degenerate,Info,Alpha, ...
    Tolerance,ProbabilityTolerance);


Counts(10) = Counts(10)+NumChecks;

Errors(10) = max(Errors(10),Error);


Passed(10) = true;


fprintf('Test 10 passed: degenerate and zero-reference tests.\n');

fprintf('  Degenerate contrast checks: %d\n',Counts(10));

fprintf('  Maximum scaled error: %.12g\n',Errors(10));



%% 13. Test 11: Spectral support preservation

% The supplied support is metadata only.
% Changing it must not trigger reintegration
% or alter the supplied paired AUC values.

Supports = { ...
    X, ...
    X(1:end-1), ...
    K, ...
    [0;1], ...
    [0.01;0.02;0.15;0.9], ...
    single(X)};


for n = 1:numel(Supports)

    Current = Contrasts;


    for h = 1:H

        Current(h).X = Supports{n};
    end


    Q = Paper3_ComputeAUCContrastStatistics( ...
        Current,Info,Alpha);


    ExpectedX = double(Supports{n}(:));


    assert(isequal(Q.P,Stats.P));

    assert(isequal(Q.PHolm,Stats.PHolm));

    assert(isequal(Q.Significant,Stats.Significant));


    Counts(11) = Counts(11)+3*H;


    for h = 1:H

        C = Q.Results(h);


        assert(isequal(C.X,ExpectedX));


        assert(C.NumCutoffs == numel(ExpectedX));


        assert(isequal( ...
            C.IntegrationBounds, ...
            [ExpectedX(1),ExpectedX(end)]));


        assert(C.IntegrationRange == ...
            ExpectedX(end)-ExpectedX(1));


        assert(isequaln( ...
            C.Statistics,Stats.Results(h).Statistics));


        assert(isequal( ...
            C.AUCA,Stats.Results(h).AUCA));


        assert(isequal( ...
            C.AUCB,Stats.Results(h).AUCB));


        assert(isequal( ...
            C.Difference,Stats.Results(h).Difference));


        Counts(11) = Counts(11)+8;
    end
end


Passed(11) = true;


fprintf('Test 11 passed: spectral support preservation.\n');

fprintf('  Support configurations: %d\n',numel(Supports));

fprintf('  Exact support checks: %d\n',Counts(11));



%% 14. Test 12: Curve-based wrapper compatibility

% Construct identical statistical problems
% using either raw prediction curves or their
% previously integrated normalized AUC values.

CurveSupports = { ...
    X, ...
    X(1:end-1), ...
    linspace(0.025,1,40)', ...
    [0.01;0.03;0.11;0.25;0.6;1]};


for n = 1:numel(CurveSupports)

    CurrentX = CurveSupports{n};


    CurrentNK = numel(CurrentX);


    CurveContrasts = Contrasts;

    AUCContrasts = Contrasts;


    for h = 1:H

        A = 0.04+0.02*randn( ...
            Stream,CurrentNK,M);


        A = A+0.05*sin(pi*CurrentX);


        B = A+0.01*randn( ...
            Stream,CurrentNK,M) ...
            +0.005*randn(Stream,1,M);


        CurveContrasts(h).X = CurrentX;

        CurveContrasts(h).A = A;

        CurveContrasts(h).B = B;


        AUCContrasts(h).X = CurrentX;


        AUCContrasts(h).A = ...
            GSPTB_ComputeNormalizedAUC( ...
                CurrentX,A,1);


        AUCContrasts(h).B = ...
            GSPTB_ComputeNormalizedAUC( ...
                CurrentX,B,1);
    end


    CurveStats = Paper3_ComputeContrastStatistics( ...
        CurveContrasts,Info,Alpha);


    AUCStats = Paper3_ComputeAUCContrastStatistics( ...
        AUCContrasts,Info,Alpha);


    Error = CompareNumeric( ...
        AUCStats.P,CurveStats.P, ...
        ProbabilityTolerance);


    Errors(12) = max(Errors(12),Error);


    Error = CompareNumeric( ...
        AUCStats.PHolm,CurveStats.PHolm, ...
        ProbabilityTolerance);


    Errors(12) = max(Errors(12),Error);


    assert(isequal( ...
        AUCStats.Significant,CurveStats.Significant));


    Counts(12) = Counts(12)+3*H;


    for h = 1:H

        A = AUCStats.Results(h).Statistics;

        B = CurveStats.Results(h).Statistics;


        [NumChecks,Error] = ...
            CompareStatisticalFields(A,B,Tolerance);


        Counts(12) = Counts(12)+NumChecks;


        Errors(12) = max(Errors(12),Error);
    end


    A = Paper3_ComputeCrossSessionFindings(AUCStats);

    B = Paper3_ComputeCrossSessionFindings(CurveStats);


    [NumChecks,Error] = CompareFindings( ...
        A,B,Tolerance,ProbabilityTolerance);


    Counts(12) = Counts(12)+NumChecks;


    Errors(12) = max(Errors(12),Error);
end


Passed(12) = true;


fprintf('Test 12 passed: curve-based compatibility.\n');

fprintf('  Spectral configurations: %d\n', ...
    numel(CurveSupports));

fprintf('  Compatibility checks: %d\n',Counts(12));

fprintf('  Maximum scaled compatibility error: %.12g\n', ...
    Errors(12));



%% 15. Test 13: Historical Layer 4 factorial arithmetic



%% 15.1. Construct synthetic prediction curves

% Dimensions:
%
%   Cutoff x Split x Factor x Session x Direction
%
% The affinity array adds:
%
%   Kernel x Method x Density
%
% Kernel ordering:
%   Cosine, Gaussian, Spearman
%
% Method ordering:
%   KNN, MST
%
% Density ordering:
%   10%, 20%, 30%, 40%

RawCurves = 0.04+0.025*randn( ...
    Stream,NK,M,4,2,2);


RawCurves = RawCurves ...
    +reshape(0.05*sin(pi*X),NK,1,1,1,1);


AffinityCurves = nan(NK,M,4,2,2,3,2,4);


KernelEffects = [0.030,-0.025,0.010];

MethodEffects = [0.008,-0.008];

DensityEffects = 0.015*((1:4)-2.5);


for k = 1:3

    for m = 1:2

        for q = 1:4

            Effect = KernelEffects(k) ...
                +MethodEffects(m) ...
                +DensityEffects(q);


            AffinityCurves(:,:,:,:,:,k,m,q) = ...
                RawCurves+Effect ...
                +0.005*randn(Stream,NK,M,4,2,2);
        end
    end
end



%% 15.2. Historical AUC-first computation

RawAUC = reshape( ...
    trapz(X,double(RawCurves),1) ...
    /(X(end)-X(1)), ...
    M,4,2,2);


F = reshape( ...
    trapz(X,double(AffinityCurves),1) ...
    /(X(end)-X(1)), ...
    M,4,2,2,3,2,4);


KernelMean = reshape( ...
    mean(mean(F,7),6),M,4,2,2,3);


MethodMean = reshape( ...
    mean(mean(F,7),5),M,4,2,2,2);


DensityMean = reshape( ...
    mean(mean(F,6),5),M,4,2,2,4);


DensityCoordinates = (1:4)';


CenteredCoordinates = DensityCoordinates ...
    -mean(DensityCoordinates);


DensityWeights = CenteredCoordinates ...
    /sum(CenteredCoordinates.^2);


ExpectedWeights = [-0.3;-0.1;0.1;0.3];


Error = CompareNumeric( ...
    DensityWeights,ExpectedWeights,Tolerance);


Errors(13) = max(Errors(13),Error);


Counts(13) = Counts(13)+4;


DensitySlope = sum( ...
    DensityMean.*reshape(DensityWeights,1,1,1,1,4),5);


HistoricalDifferences = nan(M,4,2,2,5);


for k = 1:3

    HistoricalDifferences(:,:,:,:,k) = ...
        KernelMean(:,:,:,:,k)-RawAUC;
end


HistoricalDifferences(:,:,:,:,4) = ...
    MethodMean(:,:,:,:,1)-MethodMean(:,:,:,:,2);


HistoricalDifferences(:,:,:,:,5) = DensitySlope;



%% 15.3. Independent explicit factorial arithmetic

% Use scalar indexing and explicit sums rather
% than multidimensional marginal means.
%
% Independently estimate density slopes using
% an intercept-inclusive least-squares model.

IndependentDifferences = nan(M,4,2,2,5);


Design = [ones(4,1),DensityCoordinates];


for i = 1:M

    for b = 1:4

        for s = 1:2

            for d = 1:2

                Current = reshape( ...
                    F(i,b,s,d,:,:,:),3,2,4);


                Reference = RawAUC(i,b,s,d);


                for k = 1:3

                    Total = 0;


                    for m = 1:2

                        for q = 1:4

                            Total = Total+Current(k,m,q);
                        end
                    end


                    IndependentDifferences(i,b,s,d,k) = ...
                        Total/8-Reference;
                end


                KNN = 0;

                MST = 0;


                for k = 1:3

                    for q = 1:4

                        KNN = KNN+Current(k,1,q);

                        MST = MST+Current(k,2,q);
                    end
                end


                IndependentDifferences(i,b,s,d,4) = ...
                    KNN/12-MST/12;


                MarginalDensity = zeros(4,1);


                for q = 1:4

                    Total = 0;


                    for k = 1:3

                        for m = 1:2

                            Total = Total+Current(k,m,q);
                        end
                    end


                    MarginalDensity(q) = Total/6;
                end


                Beta = Design\MarginalDensity;


                IndependentDifferences(i,b,s,d,5) = ...
                    Beta(2);
            end
        end
    end
end


Error = CompareNumeric( ...
    HistoricalDifferences, ...
    IndependentDifferences,Tolerance);


Errors(13) = max(Errors(13),Error);


Counts(13) = Counts(13) ...
    +numel(HistoricalDifferences);



%% 15.4. Construct the twenty primary hypotheses

CognitionIndex = 2;


FactorialContrasts = repmat(Template,20,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

            h = h+1;


            switch c

                case {1,2,3}

                    A = RawAUC(:,CognitionIndex,s,d);


                    B = KernelMean( ...
                        :,CognitionIndex,s,d,c);


                case 4

                    A = MethodMean( ...
                        :,CognitionIndex,s,d,2);


                    B = MethodMean( ...
                        :,CognitionIndex,s,d,1);


                case 5

                    A = zeros(M,1);


                    B = DensitySlope( ...
                        :,CognitionIndex,s,d);
            end


            FactorialContrasts(h) = MakeContrast( ...
                ComparisonNames{c}, ...
                SessionNames{s}, ...
                DirectionNames{d},X,A,B);
        end
    end
end


FactorialStats = ...
    Paper3_ComputeAUCContrastStatistics( ...
        FactorialContrasts,Info,Alpha);


assert(FactorialStats.NumContrasts == 20);


Counts(13) = Counts(13)+1;



%% 15.5. Verify supplied paired factorial effects

h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

            h = h+1;


            Expected = HistoricalDifferences( ...
                :,CognitionIndex,s,d,c);


            Observed = FactorialStats.Results(h);


            assert(isequal(Observed.Difference,Expected));


            Error = CompareNumeric( ...
                Observed.Difference, ...
                IndependentDifferences( ...
                    :,CognitionIndex,s,d,c), ...
                Tolerance);


            Errors(13) = max(Errors(13),Error);


            Counts(13) = Counts(13)+2*M;
        end
    end
end


[NumChecks,Error] = CheckIndependentInference( ...
    FactorialStats,FactorialContrasts, ...
    Info,Alpha,Tolerance,ProbabilityTolerance);


Counts(13) = Counts(13)+NumChecks;


Errors(13) = max(Errors(13),Error);



%% 15.6. Compare AUC-first and curve-first arithmetic

% These expressions are mathematically
% equivalent because normalized integration
% and factorial aggregation are linear.
%
% Floating-point arithmetic need not produce
% bitwise identical values.

KernelCurves = reshape( ...
    mean(mean(AffinityCurves,8),7), ...
    NK,M,4,2,2,3);


MethodCurves = reshape( ...
    mean(mean(AffinityCurves,8),6), ...
    NK,M,4,2,2,2);


DensityCurves = reshape( ...
    mean(mean(AffinityCurves,7),6), ...
    NK,M,4,2,2,4);


SlopeCurves = sum( ...
    DensityCurves.*reshape( ...
        DensityWeights,1,1,1,1,1,4),6);


CurveFirst = nan(M,4,2,2,5);


for k = 1:3

    DifferenceCurves = ...
        KernelCurves(:,:,:,:,:,k)-RawCurves;


    CurveFirst(:,:,:,:,k) = reshape( ...
        trapz(X,DifferenceCurves,1) ...
        /(X(end)-X(1)),M,4,2,2);
end


DifferenceCurves = ...
    MethodCurves(:,:,:,:,:,1) ...
    -MethodCurves(:,:,:,:,:,2);


CurveFirst(:,:,:,:,4) = reshape( ...
    trapz(X,DifferenceCurves,1) ...
    /(X(end)-X(1)),M,4,2,2);


CurveFirst(:,:,:,:,5) = reshape( ...
    trapz(X,SlopeCurves,1) ...
    /(X(end)-X(1)),M,4,2,2);


ArithmeticOrderError = CompareNumeric( ...
    HistoricalDifferences,CurveFirst,Tolerance);


Counts(13) = Counts(13)+numel(CurveFirst);


Errors(13) = max(Errors(13),ArithmeticOrderError);



%% 15.7. Verify analytical density slope units

DensityIntercepts = [-0.10,0,0.15];


PrescribedSlopes = [-0.04,-0.01,0,0.01,0.04];


for Intercept = DensityIntercepts

    for Slope = PrescribedSlopes

        Y = Intercept+Slope*DensityCoordinates;


        Observed = sum(DensityWeights.*Y);


        Error = CompareNumeric( ...
            Observed,Slope,Tolerance);


        Errors(13) = max(Errors(13),Error);


        Counts(13) = Counts(13)+1;
    end
end


Passed(13) = true;


fprintf('Test 13 passed: historical factorial arithmetic.\n');

fprintf('  Affinity configurations: 24\n');

fprintf('  Reference configurations: 1\n');

fprintf('  Scientific contrasts: 5\n');

fprintf('  Primary hypotheses: 20\n');

fprintf('  Factorial checks: %d\n',Counts(13));

fprintf('  Maximum arithmetic-order difference: %.12g\n', ...
    ArithmeticOrderError);

fprintf('  Maximum scaled factorial error: %.12g\n', ...
    Errors(13));



%% 16. Test 14: Cross-session reporting compatibility

% Prescribe effects covering significance,
% effect direction and minimum magnitude.
%
% Dimensions:
%   Comparison x Session x Direction

Effects = zeros(5,2,2);


Effects(:,:,1) = [ ...
     0.035, 0.030; ...
    -0.030,-0.025; ...
     0.004, 0.005; ...
     0.030,-0.030; ...
     0.000, 0.000];


Effects(:,:,2) = [ ...
     0.040, 0.035; ...
    -0.004,-0.005; ...
     0.030,-0.030; ...
    -0.025,-0.020; ...
     0.020, 0.025];


Noise = randn(Stream,M,1);


Noise = Noise-mean(Noise);


Noise = 0.001*Noise/std(Noise,0);


ReportingContrasts = repmat(Template,20,1);


h = 0;


for d = 1:2

    for s = 1:2

        for c = 1:5

            h = h+1;


            A = zeros(M,1);


            if Effects(c,s,d) == 0

                B = zeros(M,1);

            else

                B = Effects(c,s,d)+Noise;
            end


            ReportingContrasts(h) = MakeContrast( ...
                ComparisonNames{c}, ...
                SessionNames{s}, ...
                DirectionNames{d},X,A,B);
        end
    end
end


ReportingStats = ...
    Paper3_ComputeAUCContrastStatistics( ...
        ReportingContrasts,Info,Alpha);


MinAbsDeltaAUC = 0.01;


Findings = Paper3_ComputeCrossSessionFindings( ...
    ReportingStats,MinAbsDeltaAUC);


assert(numel(Findings) == 10);


Counts(14) = Counts(14)+1;


ExpectedReplicated = logical([ ...
    1,1; ...
    1,1; ...
    1,0; ...
    0,1; ...
    0,1]);


ExpectedRetained = logical([ ...
    1,1; ...
    1,0; ...
    0,0; ...
    0,1; ...
    0,1]);


for c = 1:5

    for d = 1:2

        Row = find( ...
            strcmp({Findings.Comparison}, ...
                ComparisonNames{c}) & ...
            strcmp({Findings.Direction}, ...
                DirectionNames{d}));


        assert(isscalar(Row));


        Q = Findings(Row);


        Expected = [Effects(c,1,d),Effects(c,2,d)];


        Observed = [Q.DeltaAUC_REST1,Q.DeltaAUC_REST2];


        Error = CompareNumeric( ...
            Observed,Expected,Tolerance);


        Errors(14) = max(Errors(14),Error);


        assert(Q.Replicated == ...
            ExpectedReplicated(c,d));


        assert(Q.RetainInMainText == ...
            ExpectedRetained(c,d));


        assert(Q.BothLargeEnough == ...
            all(abs(Expected) >= MinAbsDeltaAUC));


        Counts(14) = Counts(14)+6;
    end
end



%% 16.1. Threshold changes must not alter inference

StrictFindings = Paper3_ComputeCrossSessionFindings( ...
    ReportingStats,0.10);


assert(~any([StrictFindings.RetainInMainText]));


assert(isequal( ...
    [StrictFindings.Replicated], ...
    [Findings.Replicated]));


assert(isequal( ...
    [StrictFindings.PHolm_REST1], ...
    [Findings.PHolm_REST1]));


assert(isequal( ...
    [StrictFindings.PHolm_REST2], ...
    [Findings.PHolm_REST2]));


Counts(14) = Counts(14)+4*numel(Findings);



%% 16.2. Reject incompatible spectral supports

Incompatible = ReportingContrasts;


Incompatible(1).X = X(1:end-1);


Q = Paper3_ComputeAUCContrastStatistics( ...
    Incompatible,Info,Alpha);


ExpectFailure( ...
    @() Paper3_ComputeCrossSessionFindings(Q), ...
    'Incompatible cross-session spectral supports');


Counts(14) = Counts(14)+1;



%% 16.3. Verify joint-direction compatibility

Joint = ReportingContrasts(1:10);


for h = 1:numel(Joint)

    Joint(h).Direction = 'joint';


    Joint(h).Name = sprintf('%s_%s_joint', ...
        Joint(h).Comparison,Joint(h).Session);
end


JointStats = Paper3_ComputeAUCContrastStatistics( ...
    Joint,Info,Alpha);


JointFindings = Paper3_ComputeCrossSessionFindings( ...
    JointStats,MinAbsDeltaAUC);


assert(numel(JointFindings) == 5);


assert(all(strcmp( ...
    {JointFindings.Direction},'joint')));


Counts(14) = Counts(14)+6;


Passed(14) = true;


fprintf('Test 14 passed: cross-session compatibility.\n');

fprintf('  Reporting checks: %d\n',Counts(14));

fprintf('  Matched comparisons: %d\n',numel(Findings));

fprintf('  Replicated comparisons: %d\n', ...
    nnz([Findings.Replicated]));

fprintf('  Retained comparisons: %d\n', ...
    nnz([Findings.RetainInMainText]));

fprintf('  Maximum effect error: %.12g\n',Errors(14));



%% 17. Test 15: Archived resampling size distribution

% Previously verified full-cohort distribution:
%
%   700 train / 175 test: 52 partitions
%   701 train / 174 test: 35 partitions
%   702 train / 173 test:  9 partitions
%   703 train / 172 test:  4 partitions
%
% The original ordering is not needed for the
% correction factor, which uses the mean ratio.

ArchivedNumTrain = repelem( ...
    [700;701;702;703],[52;35;9;4]);


ArchivedNumTest = 875-ArchivedNumTrain;


ArchivedInfo = MakeInfo( ...
    ArchivedNumTrain,ArchivedNumTest);


ExpectedCorrection = 1/100+( ...
    52*(175/700) ...
    +35*(174/701) ...
    +9*(173/702) ...
    +4*(172/703))/100;


Error = CompareNumeric( ...
    ArchivedInfo.Correction, ...
    ExpectedCorrection,Tolerance);


Errors(15) = max(Errors(15),Error);


Counts(15) = Counts(15)+1;


assert(numel(ArchivedNumTrain) == 100);


assert(all( ...
    ArchivedNumTrain+ArchivedNumTest == 875));


Counts(15) = Counts(15)+101;


ArchivedStats = Paper3_ComputeAUCContrastStatistics( ...
    FactorialContrasts,ArchivedInfo,Alpha);


[NumChecks,Error] = CheckIndependentInference( ...
    ArchivedStats,FactorialContrasts, ...
    ArchivedInfo,Alpha, ...
    Tolerance,ProbabilityTolerance);


Counts(15) = Counts(15)+NumChecks;


Errors(15) = max(Errors(15),Error);



%% 17.1. Compare with the historical nominal correction

NominalInfo = MakeInfo( ...
    700*ones(M,1),175*ones(M,1));


NominalStats = Paper3_ComputeAUCContrastStatistics( ...
    FactorialContrasts,NominalInfo,Alpha);


ExpectedSERatio = sqrt( ...
    ArchivedInfo.Correction/NominalInfo.Correction);


for h = 1:20

    A = ArchivedStats.Results(h).Statistics;

    B = NominalStats.Results(h).Statistics;


    assert(A.MeanDifference == B.MeanDifference);


    assert(A.StdDifference == B.StdDifference);


    assert(A.VarianceDifference == B.VarianceDifference);


    if B.SE > 0

        Error = CompareNumeric( ...
            A.SE/B.SE,ExpectedSERatio,Tolerance);


        Errors(15) = max(Errors(15),Error);


        assert(A.SE < B.SE);


        assert(A.P <= B.P+ProbabilityTolerance);


        Counts(15) = Counts(15)+3;
    end


    Counts(15) = Counts(15)+3;
end


MaxRawPChange = max(abs( ...
    ArchivedStats.P-NominalStats.P));


MaxHolmPChange = max(abs( ...
    ArchivedStats.PHolm-NominalStats.PHolm));


NumChangedDecisions = nnz( ...
    ArchivedStats.Significant ...
    ~=NominalStats.Significant);


Passed(15) = true;


fprintf('Test 15 passed: archived resampling sizes.\n');

fprintf('  Resampling checks: %d\n',Counts(15));

fprintf('  Realized correction: %.12g\n', ...
    ArchivedInfo.Correction);

fprintf('  Nominal correction: %.12g\n', ...
    NominalInfo.Correction);

fprintf('  Relative SE change: %.8f%%\n', ...
    100*(ExpectedSERatio-1));

fprintf('  Maximum raw p change: %.12g\n',MaxRawPChange);

fprintf('  Maximum Holm p change: %.12g\n',MaxHolmPChange);

fprintf('  Changed significance decisions: %d\n', ...
    NumChangedDecisions);



%% 18. Test 16: Invalid input rejection

Cases = cell(0,2);



%% 18.1. Invalid top-level inputs

Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics([],Info), ...
    'Empty contrasts'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        {Contrasts},Info), ...
    'Nonstructure contrasts'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        reshape(Contrasts,4,5),Info), ...
    'Nonvector contrast structure'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,[]), ...
    'Missing partition information'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,[Info,Info]), ...
    'Nonscalar partition information'};


InvalidAlpha = {0,1,-0.1,1.1,NaN,Inf, ...
    [0.05,0.10],0.05+1i,'0.05'};


for n = 1:numel(InvalidAlpha)

    Current = InvalidAlpha{n};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics( ...
            Contrasts,Info,Current), ...
        sprintf('Invalid Alpha %d',n)};
end



%% 18.2. Missing required fields

Names = fieldnames(Template);


for n = 1:numel(Names)

    Bad = rmfield(Contrasts,Names{n});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
        ['Missing contrast field: ',Names{n}]};
end


Names = { ...
    'NumSplits','NumTrain','NumTest', ...
    'Correction','SessionNames','DirectionNames'};


for n = 1:numel(Names)

    BadInfo = rmfield(Info,Names{n});


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics( ...
            Contrasts,BadInfo), ...
        ['Missing Info field: ',Names{n}]};
end



%% 18.3. Invalid contrast identifiers

Bad = Contrasts;

Bad(1).Name = '';


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Empty hypothesis name'};


Bad = Contrasts;

Bad(1).Name = '   ';


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Whitespace-only hypothesis name'};


Bad = Contrasts;

Bad(1).Name = Bad(2).Name;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Duplicated hypothesis name'};


Bad = Contrasts;

Bad(1).Comparison = '';


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Empty scientific comparison'};


Bad = Contrasts;

Bad(1).Comparison = 123;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Numeric scientific comparison'};


Bad = Contrasts;

Bad(1).Session = 'REST3';


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Invalid session'};


Bad = Contrasts;

Bad(1).Direction = 'bandpass';


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Invalid filtering direction'};



%% 18.4. Invalid spectral support

InvalidSupport = { ...
    [], ...
    0.5, ...
    [0.1;0.1;0.5], ...
    [0.5;0.3;0.1], ...
    [0.1;NaN;0.5], ...
    [0.1;Inf], ...
    [0.1;0.2+1i], ...
    ones(2,2), ...
    'abc', ...
    [-realmax;realmax]};


for n = 1:numel(InvalidSupport)

    Bad = Contrasts;


    Bad(1).X = InvalidSupport{n};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
        sprintf('Invalid spectral support %d',n)};
end



%% 18.5. Invalid paired AUC values

InvalidAUC = { ...
    [], ...
    zeros(M-1,1), ...
    zeros(M+1,1), ...
    zeros(10,10), ...
    [NaN;zeros(M-1,1)], ...
    [Inf;zeros(M-1,1)], ...
    [1i;zeros(M-1,1)], ...
    int32(zeros(M,1)), ...
    false(M,1), ...
    repmat('a',M,1)};


for n = 1:numel(InvalidAUC)

    Bad = Contrasts;


    Bad(1).A = InvalidAUC{n};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
        sprintf('Invalid reference AUC %d',n)};


    Bad = Contrasts;


    Bad(1).B = InvalidAUC{n};


    Cases(end+1,:) = { ...
        @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
        sprintf('Invalid comparison AUC %d',n)};
end


Bad = Contrasts;

Bad(1).A = -realmax*ones(M,1);

Bad(1).B = realmax*ones(M,1);


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics(Bad,Info), ...
    'Overflowing paired AUC difference'};



%% 18.6. Invalid partition information

BadInfo = Info;

BadInfo.NumSplits = M-1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Incorrect number of partitions'};


BadInfo = Info;

BadInfo.NumSplits = 1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Insufficient number of partitions'};


BadInfo = Info;

BadInfo.NumTrain(1) = 0;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Zero training size'};


BadInfo = Info;

BadInfo.NumTest(1) = -1;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Negative testing size'};


BadInfo = Info;

BadInfo.NumTrain(1) = 48.5;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Noninteger training size'};


BadInfo = Info;

BadInfo.NumTest(1) = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Nonfinite testing size'};


BadInfo = Info;

BadInfo.NumTrain(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Missing training size'};


BadInfo = Info;

BadInfo.NumTest(end) = [];


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Missing testing size'};


BadInfo = Info;

BadInfo.Correction = Info.Correction+0.01;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Inconsistent resampling correction'};


BadInfo = Info;

BadInfo.Correction = NaN;


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Nonfinite resampling correction'};


BadInfo = Info;

BadInfo.SessionNames = {'REST2','REST1'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Incorrect session ordering'};


BadInfo = Info;

BadInfo.DirectionNames = {'high','low'};


Cases(end+1,:) = { ...
    @() Paper3_ComputeAUCContrastStatistics( ...
        Contrasts,BadInfo), ...
    'Incorrect filtering direction ordering'};



%% 18.7. Execute invalid input tests

for n = 1:size(Cases,1)

    ExpectFailure(Cases{n,1},Cases{n,2});


    Counts(16) = Counts(16)+1;
end


assert(Counts(16) == size(Cases,1));


Passed(16) = true;


fprintf('Test 16 passed: invalid input rejection.\n');

fprintf('  Invalid inputs rejected: %d/%d\n', ...
    Counts(16),size(Cases,1));



%% 19. Global validation summary

assert(all(Passed), ...
    'One or more AUC contrast tests failed.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);


Labels = { ...
    'Metadata checks', ...
    'Exact statistical delegation checks', ...
    'Independent inferential checks', ...
    'Holm correction checks', ...
    'Hypothesis ordering checks', ...
    'Correction family checks', ...
    'Sign-reversal checks', ...
    'Orientation checks', ...
    'Precision checks', ...
    'Degenerate contrast checks', ...
    'Spectral support checks', ...
    'Curve compatibility checks', ...
    'Factorial arithmetic checks', ...
    'Cross-session reporting checks', ...
    'Archived resampling checks', ...
    'Invalid inputs rejected'};


for n = 1:NumTests

    fprintf('%s: %d\n',Labels{n},Counts(n));
end


fprintf('\nMaximum numerical errors\n');


for n = 1:NumTests-1

    fprintf('  %s: %.12g\n',Labels{n},Errors(n));
end


fprintf('\nMaximum paired input quantization effect: %.12g\n', ...
    MaxQuantizationEffect);


fprintf('Maximum factorial arithmetic-order difference: %.12g\n', ...
    ArithmeticOrderError);


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll AUC contrast statistical tests passed.\n');



%% Local functions

function Info = MakeInfo(NumTrain,NumTest)
% Construct partition information independently
% of the production correction utility.



    NumTrain = double(NumTrain(:));

    NumTest = double(NumTest(:));


    Info = struct();


    Info.NumSplits = numel(NumTrain);


    Info.NumTrain = NumTrain;


    Info.NumTest = NumTest;


    Info.Correction = 1/numel(NumTrain) ...
        +mean(NumTest./NumTrain);


    Info.SessionNames = {'REST1','REST2'};


    Info.DirectionNames = {'low','high'};


end



function C = MakeContrast(Comparison,Session,Direction,X,A,B)
% Construct a single paired statistical hypothesis.



    C = struct();


    C.Name = sprintf('%s_%s_%s', ...
        Comparison,Session,Direction);


    C.Comparison = Comparison;


    C.Session = Session;


    C.Direction = Direction;


    C.X = X;


    C.A = A;


    C.B = B;


end



function [NumChecks,MaxError,P] = ...
    CheckIndependentInference( ...
        Stats,Contrasts,Info,Alpha, ...
        Tolerance,ProbabilityTolerance)
% Independently compute paired inferential
% statistics using explicit sample variance
% and incomplete beta probabilities.
%
% Relative scaling is used for potentially
% large statistics, while p-values are compared
% using absolute probability tolerances.



    NumChecks = 0;

    MaxError = 0;


    H = numel(Contrasts);

    M = Info.NumSplits;

    DF = M-1;


    Correction = 1/M+mean( ...
        double(Info.NumTest(:)) ...
        ./double(Info.NumTrain(:)));


    CriticalT = tinv(1-Alpha/2,DF);


    P = nan(H,1);


    for h = 1:H

        A = double(Contrasts(h).A(:));

        B = double(Contrasts(h).B(:));


        D = B-A;


        MeanA = sum(A)/M;

        MeanB = sum(B)/M;


        Mu = sum(D)/M;


        if all(D == D(1))

            Mu = D(1);

            Variance = 0;

        else

            Variance = sum((D-Mu).^2)/(M-1);
        end


        SD = sqrt(Variance);


        SE = sqrt(Correction)*SD;


        if Variance == 0

            if Mu == 0

                T = 0;

                P(h) = 1;

            else

                T = sign(Mu)*Inf;

                P(h) = 0;
            end


            CI = [Mu,Mu];

        else

            T = Mu/SE;


            P(h) = betainc( ...
                DF/(DF+T^2),DF/2,0.5);


            CI = Mu+[-1,1]*CriticalT*SE;
        end


        Expected = [ ...
            M,MeanA,MeanB,Mu,SD,Variance, ...
            Correction,SE,T,DF,CI,Alpha];


        C = Stats.Results(h).Statistics;


        Observed = [ ...
            C.NumSplits, ...
            C.MeanA, ...
            C.MeanB, ...
            C.MeanDifference, ...
            C.StdDifference, ...
            C.VarianceDifference, ...
            C.Correction, ...
            C.SE,C.T,C.DF,C.CI(:)',C.Alpha];


        Scale = max(1,abs(Expected));


        Scale(~isfinite(Scale)) = 1;


        Error = CompareNumeric( ...
            Observed./Scale,Expected./Scale, ...
            Tolerance);


        MaxError = max(MaxError,Error);


        Error = CompareNumeric( ...
            C.P,P(h),ProbabilityTolerance);


        MaxError = max(MaxError,Error);


        NumChecks = NumChecks+numel(Expected)+1;
    end


    ExpectedHolm = IndependentHolm(P);


    Error = CompareNumeric( ...
        Stats.P,P,ProbabilityTolerance);


    MaxError = max(MaxError,Error);


    Error = CompareNumeric( ...
        Stats.PHolm,ExpectedHolm, ...
        ProbabilityTolerance);


    MaxError = max(MaxError,Error);


    assert(isequal( ...
        Stats.Significant,ExpectedHolm < Alpha));


    NumChecks = NumChecks+3*H;


end



function Adjusted = IndependentHolm(P)
% Independently compute Holm-adjusted
% probabilities using explicit preceding maxima.



    P = P(:);


    N = numel(P);


    [Sorted,Order] = sort(P,'ascend');


    Adjusted = zeros(N,1);


    for h = 1:N

        Candidates = zeros(h,1);


        for j = 1:h

            Candidates(j) = (N-j+1)*Sorted(j);
        end


        Adjusted(Order(h)) = ...
            min(1,max(Candidates));
    end


end



function [NumChecks,MaxError] = ...
    CompareStatisticalFields(A,B,Tolerance)
% Compare statistical fields shared by the
% curve-based and AUC-based wrappers.



    Fields = { ...
        'NumSplits', ...
        'MeanA', ...
        'MeanB', ...
        'MeanDifference', ...
        'StdDifference', ...
        'VarianceDifference', ...
        'Correction', ...
        'SE', ...
        'T', ...
        'DF', ...
        'P', ...
        'CI', ...
        'Alpha'};


    NumChecks = 0;

    MaxError = 0;


    for n = 1:numel(Fields)

        Name = Fields{n};


        V1 = double(A.(Name));

        V2 = double(B.(Name));


        Scale = max(1,abs(V2));


        Scale(~isfinite(Scale)) = 1;


        Error = CompareNumeric( ...
            V1./Scale,V2./Scale,Tolerance);


        MaxError = max(MaxError,Error);


        NumChecks = NumChecks+numel(V1);
    end


end



function [NumChecks,MaxError] = ...
    CompareFindings(A,B,Tolerance,ProbabilityTolerance)
% Compare matched findings while distinguishing
% continuous quantities from discrete decisions.



    assert(isequal(size(A),size(B)));


    assert(isequal(fieldnames(A),fieldnames(B)));


    Fields = fieldnames(A);


    Continuous = { ...
        'DeltaAUC_REST1','DeltaAUC_REST2'};


    Probabilities = { ...
        'P_REST1','P_REST2', ...
        'PHolm_REST1','PHolm_REST2'};


    NumChecks = 2;

    MaxError = 0;


    for h = 1:numel(A)

        for n = 1:numel(Fields)

            Name = Fields{n};


            if ismember(Name,Continuous)

                Error = CompareNumeric( ...
                    A(h).(Name),B(h).(Name), ...
                    Tolerance);


                MaxError = max(MaxError,Error);

            elseif ismember(Name,Probabilities)

                Error = CompareNumeric( ...
                    A(h).(Name),B(h).(Name), ...
                    ProbabilityTolerance);


                MaxError = max(MaxError,Error);

            else

                assert(isequaln( ...
                    A(h).(Name),B(h).(Name)));
            end


            NumChecks = NumChecks+1;
        end
    end


end



function Error = CompareNumeric(A,B,Tolerance)
% Compare numerical arrays while preserving
% undefined and infinite value locations.



    assert(isequal(size(A),size(B)), ...
        'Numerical comparison dimension mismatch.');


    assert(isequal(isnan(A),isnan(B)), ...
        'Inconsistent NaN locations.');


    assert(isequal(isinf(A),isinf(B)), ...
        'Inconsistent Inf locations.');


    Use = isfinite(A) & isfinite(B);


    if any(~Use(:))

        assert(isequaln(A(~Use),B(~Use)));
    end


    if any(Use(:))

        Difference = abs( ...
            double(A(Use))-double(B(Use)));


        Error = max(Difference(:));


        assert(Error <= Tolerance, ...
            ['Numerical error %.16g exceeds ' ...
             'tolerance %.16g.'], ...
            Error,Tolerance);

    else

        Error = 0;
    end


end



function ExpectFailure(Action,Description)
% Verify rejection of deliberately invalid inputs.



    Rejected = false;


    try

        Action();

    catch ME

        Rejected = true;


        fprintf('  Rejected: %s\n',Description);


        fprintf('    %s\n',ME.message);
    end


    assert(Rejected, ...
        'Invalid input was accepted: %s.',Description);


end