% Validate_StatisticalInputs
%
% Validate Paper3_ValidateStatisticalInputs using
% synthetic prediction archives and the original
% Paper 3 behavioral prediction partitions.
%
% DESCRIPTION
%
%   Tests archive integrity, prediction metadata,
%   pairing compatibility, spectral metadata,
%   completion status, and nested cross-validation
%   partition integrity.
%
%   Synthetic archives reproduce the principal
%   dimensional conventions of Layers 1-7.
%
%   The original full-cohort partition archive is
%   additionally used to verify the realized
%   resampling correction.
%
% REQUIREMENTS
%
%   Paper3_ValidateStatisticalInputs
%   GSPTB_ComputeResamplingCorrection
%
%   Inputs/Paper3_PredictionSplits.mat
%
% NOTES
%
%   - No imaging data are loaded.
%
%   - No prediction models are fitted.
%
%   - No existing archives are modified.
%
%   - Optional empirical result archives can be
%     supplied through ValidationOpts.
%
%   - Synthetic prediction values are used solely
%     to validate archive structure and pairing.
%
% SEE ALSO
%
%   Validate_ComputeResamplingCorrection,
%   Validate_CorrectedResampledTTest,
%   Validate_CompareCurves.



%% 1. Initialization

TotalTimer = tic;


ScriptDir = fileparts(mfilename('fullpath'));

RepoRoot = fileparts(ScriptDir);


addpath(genpath(fullfile(RepoRoot,'src')));

addpath(genpath(fullfile(RepoRoot,'config')));


if ~exist('ValidationOpts','var') || ...
        isempty(ValidationOpts)

    ValidationOpts = struct();
end


if ~isfield(ValidationOpts,'Root')

    ValidationOpts.Root = ...
        fullfile(RepoRoot,'Inputs');
end


if ~isfield(ValidationOpts,'ArchivePairs')

    ValidationOpts.ArchivePairs = cell(0,2);
end


assert(iscell(ValidationOpts.ArchivePairs) && ...
    size(ValidationOpts.ArchivePairs,2) == 2, ...
    'ArchivePairs must be a two-column cell array.');


NumTests = 12;

Passed = false(NumTests,1);


NumMetadataChecks = 0;

NumIdenticalPairChecks = 0;

NumAtlasComparisons = 0;

NumCompletionChecks = 0;

NumMultidimensionalChecks = 0;

NumNaNChecks = 0;

NumArchivedPartitionChecks = 0;

NumEmpiricalArchives = 0;

NumEmpiricalPairs = 0;


NumRejected = 0;

NumExpectedRejected = 0;


MaxCorrectionError = 0;

MaxSpectralFractionError = 0;


Tolerance = 1e-12;


fprintf('\nStatistical input validation\n');

fprintf('============================\n\n');



%% 2. Construct reference synthetic archive

A = CreateArchive(60,216,5,5,3,1);


NumSubjects = 60;

NumRegions = 216;

NumCutoffs = 5;

NumSplits = 5;

NumInnerFolds = 3;


ExpectedNumTrain = 48*ones(NumSplits,1);

ExpectedNumTest = 12*ones(NumSplits,1);


ExpectedCorrection = ...
    1/NumSplits + 12/48;



%% 3. Test 1: Single-archive validation

Info = Paper3_ValidateStatisticalInputs(A);


ExpectedFields = { ...
    'NumSubjects', ...
    'SubjectIndices', ...
    'NumSplits', ...
    'NumInnerFolds', ...
    'NumTrain', ...
    'NumTest', ...
    'FactorNames', ...
    'SessionNames', ...
    'DirectionNames', ...
    'CognitionIndex', ...
    'Correction', ...
    'CorrectionInfo', ...
    'ArchiveA', ...
    'ArchiveB', ...
    'PairingVerified'};


assert(isequal( ...
    sort(fieldnames(Info)), ...
    sort(ExpectedFields(:))), ...
    'Unexpected statistical metadata fields.');


Checks = [ ...
    Info.NumSubjects == NumSubjects; ...
    Info.NumSplits == NumSplits; ...
    Info.NumInnerFolds == NumInnerFolds; ...
    isequal(Info.SubjectIndices, ...
        A.Results.SubjectIndices(:)); ...
    isequal(Info.NumTrain,ExpectedNumTrain); ...
    isequal(Info.NumTest,ExpectedNumTest); ...
    isequal(Info.FactorNames, ...
        A.Results.FactorNames); ...
    isequal(Info.SessionNames, ...
        {'REST1','REST2'}); ...
    isequal(Info.DirectionNames, ...
        {'low','high'}); ...
    Info.CognitionIndex == 2; ...
    isempty(Info.ArchiveB); ...
    ~Info.PairingVerified; ...
    Info.ArchiveA.NumRegions == NumRegions; ...
    Info.ArchiveA.NumCutoffs == NumCutoffs; ...
    Info.ArchiveA.NumConfigurations == 1; ...
    isequal(Info.ArchiveA.ResultDimensions, ...
        [5,5,4,2,2,1]); ...
    strcmp(Info.ArchiveA.PredictionPrecision, ...
        'single'); ...
    Info.ArchiveA.NumNonfiniteR2 == 0; ...
    Info.ArchiveA.NumNonfiniteR2_Cova == 0; ...
    Info.ArchiveA.NumNonfiniteLambdaOpt == 0];


assert(all(Checks), ...
    'Incorrect single-archive metadata.');


NumMetadataChecks = numel(Checks)+1;


Error = abs(Info.Correction-ExpectedCorrection);


assert(Error <= Tolerance, ...
    'Incorrect synthetic resampling correction.');


MaxCorrectionError = ...
    max(MaxCorrectionError,Error);


ExpectedFractions = ...
    double(A.Results.KValues(:))/NumRegions;


Error = max(abs( ...
    Info.ArchiveA.ActualSpectralFractions- ...
    ExpectedFractions));


assert(Error <= Tolerance);


MaxSpectralFractionError = ...
    max(MaxSpectralFractionError,Error);


Passed(1) = true;


fprintf('Test 1 passed: single-archive validation.\n');

fprintf('  Metadata checks: %d\n',NumMetadataChecks);

fprintf('  Participants: %d\n',Info.NumSubjects);

fprintf('  Outer partitions: %d\n',Info.NumSplits);

fprintf('  Realized correction: %.12g\n', ...
    Info.Correction);



%% 4. Test 2: Identical archive pairing

B = A;


Info = Paper3_ValidateStatisticalInputs(A,B);


assert(Info.PairingVerified);

assert(isequaln(Info.ArchiveA,Info.ArchiveB));

assert(isequal(Info.NumTrain,ExpectedNumTrain));

assert(isequal(Info.NumTest,ExpectedNumTest));


NumIdenticalPairChecks = 4;


% Different prediction values are expected between
% configurations and must not prevent pairing.

B.Results.R2 = B.Results.R2+single(0.01);

B.Results.R2_Cova = ...
    B.Results.R2_Cova-single(0.02);


Info = Paper3_ValidateStatisticalInputs(A,B);


assert(Info.PairingVerified);


NumIdenticalPairChecks = ...
    NumIdenticalPairChecks+1;


% Participant identifier and factor-name orientation
% may differ without changing their ordering.

B.Results.SubjectIndices = ...
    B.Results.SubjectIndices(:)';

B.Results.FactorNames = ...
    B.Results.FactorNames(:);


Info = Paper3_ValidateStatisticalInputs(A,B);


assert(Info.PairingVerified);


NumIdenticalPairChecks = ...
    NumIdenticalPairChecks+1;


Passed(2) = true;


fprintf('Test 2 passed: identical archive pairing.\n');

fprintf('  Pairing checks: %d\n', ...
    NumIdenticalPairChecks);



%% 5. Test 3: Atlas resolution and coverage

CorticalRegions = [68,114,216,446];

FullRegions = [126,172,274,504];


CorticalIndices = { ...
    [1:34,62:95], ...
    [1:57,85:141], ...
    [1:108,136:243], ...
    [1:223,251:473]};


NominalFractions = (0.025:0.025:1)';


AtlasArchives = cell(4,2);


for s = 1:4


    %% 5.1. Construct cortical and full archives

    for c = 1:2

        if c == 1

            R = CorticalRegions(s);

            RegionIndices = CorticalIndices{s};

            IsCortexOnly = true;

        else

            R = FullRegions(s);

            RegionIndices = 1:R;

            IsCortexOnly = false;
        end


        B = CreateArchive( ...
            NumSubjects,R,40, ...
            NumSplits,NumInnerFolds,1);


        B.Cfg.Atlas.Scale = s;

        B.Cfg.Atlas.IsCortexOnly = IsCortexOnly;

        B.Cfg.Atlas.RegionIndices = RegionIndices;


        B.Results.Scale = s;

        B.Results.NumRegions = R;


        B.Results.KValues = max( ...
            round(NominalFractions*R),1);


        B.Results.TargetSpectralFractions = ...
            NominalFractions;


        B.Results.ActualSpectralFractions = ...
            B.Results.KValues/R;


        Info = Paper3_ValidateStatisticalInputs(B);


        assert(Info.ArchiveA.Scale == s);

        assert(Info.ArchiveA.NumRegions == R);

        assert(Info.ArchiveA.IsCortexOnly == ...
            IsCortexOnly);


        assert(isequal( ...
            Info.ArchiveA.RegionIndices, ...
            RegionIndices(:)));


        assert(isequal( ...
            Info.ArchiveA.TargetSpectralFractions, ...
            NominalFractions));


        Error = max(abs( ...
            Info.ArchiveA.ActualSpectralFractions- ...
            B.Results.KValues/R));


        assert(Error <= Tolerance);


        MaxSpectralFractionError = ...
            max(MaxSpectralFractionError,Error);


        AtlasArchives{s,c} = B;
    end
end



%% 5.2. Adjacent cortical scale comparisons

for s = 1:3

    Info = Paper3_ValidateStatisticalInputs( ...
        AtlasArchives{s,1}, ...
        AtlasArchives{s+1,1});


    assert(Info.PairingVerified);


    assert(Info.ArchiveA.NumRegions == ...
        CorticalRegions(s));


    assert(Info.ArchiveB.NumRegions == ...
        CorticalRegions(s+1));


    NumAtlasComparisons = NumAtlasComparisons+1;
end



%% 5.3. Subcortical inclusion comparisons

for s = 1:4

    Info = Paper3_ValidateStatisticalInputs( ...
        AtlasArchives{s,1}, ...
        AtlasArchives{s,2});


    assert(Info.PairingVerified);

    assert(Info.ArchiveA.IsCortexOnly);

    assert(~Info.ArchiveB.IsCortexOnly);


    assert(Info.ArchiveB.NumRegions == ...
        FullRegions(s));


    NumAtlasComparisons = NumAtlasComparisons+1;
end



%% 5.4. All pairwise atlas comparisons

FlatArchives = AtlasArchives(:);


for a = 1:numel(FlatArchives)

    for b = a+1:numel(FlatArchives)

        Info = Paper3_ValidateStatisticalInputs( ...
            FlatArchives{a},FlatArchives{b});


        assert(Info.PairingVerified);


        NumAtlasComparisons = ...
            NumAtlasComparisons+1;
    end
end


Passed(3) = true;


fprintf('Test 3 passed: atlas resolution and coverage.\n');

fprintf('  Atlas configurations: %d\n', ...
    numel(FlatArchives));

fprintf('  Paired atlas comparisons: %d\n', ...
    NumAtlasComparisons);

fprintf('  Maximum spectral fraction error: %.12g\n', ...
    MaxSpectralFractionError);



%% 6. Test 4: Layer 3 completion layout

B = A;


B.Results.BasisType = 'Population';

B.Results.Completed = true(NumCutoffs,NumSplits);


Info = Paper3_ValidateStatisticalInputs(B);


assert(Info.ArchiveA.NumCutoffs == NumCutoffs);


Info = Paper3_ValidateStatisticalInputs(A,B);


assert(Info.PairingVerified);


NumCompletionChecks = 2;


% An incomplete cutoff/split must be rejected.

Bad = B;

Bad.Results.Completed(3,2) = false;


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs(Bad), ...
    'Incomplete population prediction', ...
    'Prediction archive is incomplete');


NumRejected = NumRejected+1;

NumExpectedRejected = NumExpectedRejected+1;


% Incorrect completion dimensions must be rejected.

Bad = B;

Bad.Results.Completed = true(NumCutoffs,1);


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs(Bad), ...
    'Incorrect population completion dimensions', ...
    'Incorrect completion status dimensions');


NumRejected = NumRejected+1;

NumExpectedRejected = NumExpectedRejected+1;


Passed(4) = true;


fprintf('Test 4 passed: Layer 3 completion layout.\n');

fprintf('  Successful completion checks: %d\n', ...
    NumCompletionChecks);



%% 7. Test 5: Multidimensional results

ConfigurationCounts = [1,4,13];

ResultPrecisions = {'single','double'};


for c = 1:numel(ConfigurationCounts)

    C = ConfigurationCounts(c);


    for p = 1:numel(ResultPrecisions)

        B = CreateArchive( ...
            NumSubjects,NumRegions,NumCutoffs, ...
            NumSplits,NumInnerFolds,C);


        Precision = ResultPrecisions{p};


        B.Results.R2 = ...
            cast(B.Results.R2,Precision);

        B.Results.R2_Cova = ...
            cast(B.Results.R2_Cova,Precision);

        B.Results.LambdaOpt = ...
            cast(B.Results.LambdaOpt,Precision);


        Info = Paper3_ValidateStatisticalInputs(A,B);


        assert(Info.PairingVerified);


        assert(Info.ArchiveB.NumConfigurations == C);


        assert(isequal( ...
            Info.ArchiveB.ResultDimensions, ...
            [NumCutoffs,NumSplits,4,2,2,C]));


        assert(strcmp( ...
            Info.ArchiveB.PredictionPrecision, ...
            Precision));


        NumMultidimensionalChecks = ...
            NumMultidimensionalChecks+4;
    end
end


Passed(5) = true;


fprintf('Test 5 passed: multidimensional results.\n');

fprintf('  Configuration counts: 1, 4, 13\n');

fprintf('  Metadata checks: %d\n', ...
    NumMultidimensionalChecks);



%% 8. Test 6: NaNs and infinities

B = CreateArchive( ...
    NumSubjects,NumRegions,NumCutoffs, ...
    NumSplits,NumInnerFolds,13);


ResultFields = {'R2','R2_Cova','LambdaOpt'};


ExpectedNaNs = ...
    NumCutoffs*NumSplits*4*2*6 + ...
    NumSplits*4*2*6;


for f = 1:numel(ResultFields)

    Field = ResultFields{f};


    % Joint features occupy direction 1 only.

    B.Results.(Field)(:,:,:,:,2,8:13) = NaN;


    % Joint features are undefined at K = R.

    B.Results.(Field)(end,:,:,:,1,8:13) = NaN;
end


Info = Paper3_ValidateStatisticalInputs(A,B);


assert(Info.PairingVerified);


assert(Info.ArchiveB.NumNonfiniteR2 == ...
    ExpectedNaNs);


assert(Info.ArchiveB.NumNonfiniteR2_Cova == ...
    ExpectedNaNs);


assert(Info.ArchiveB.NumNonfiniteLambdaOpt == ...
    ExpectedNaNs);


NumNaNChecks = 4;


% Archive validation does not decide whether a
% particular statistical comparison is eligible.

Bad = A;

Bad.Results.R2_Cova(:) = NaN;


Info = Paper3_ValidateStatisticalInputs(Bad);


assert(Info.ArchiveA.NumNonfiniteR2_Cova == ...
    numel(Bad.Results.R2_Cova));


NumNaNChecks = NumNaNChecks+1;


% Infinities are never permitted.

for f = 1:numel(ResultFields)

    for Value = [Inf,-Inf]

        Bad = B;


        Bad.Results.(ResultFields{f})(1) = Value;


        ExpectFailure(@() ...
            Paper3_ValidateStatisticalInputs(Bad), ...
            ['Infinite ',ResultFields{f}], ...
            'Infinite prediction values');


        NumRejected = NumRejected+1;

        NumExpectedRejected = ...
            NumExpectedRejected+1;
    end
end


Passed(6) = true;


fprintf('Test 6 passed: NaNs and infinities.\n');

fprintf('  Permitted NaNs per result array: %d\n', ...
    ExpectedNaNs);

fprintf('  NaN metadata checks: %d\n',NumNaNChecks);



%% 9. Test 7: Original archived partitions

PartitionFile = fullfile( ...
    ValidationOpts.Root, ...
    'Paper3_PredictionSplits.mat');


assert(isfile(PartitionFile), ...
    'Archived partition file not found: %s', ...
    PartitionFile);


Loaded = load(PartitionFile, ...
    'PredSplits','SplitInfo');


PredSplits = Loaded.PredSplits;

SplitInfo = Loaded.SplitInfo;


assert(isstruct(PredSplits) && ...
    isscalar(PredSplits));


S = numel(SplitInfo.SubjectIndices);

M = numel(PredSplits.tt);

J = SplitInfo.NumInnerFolds;


assert(S == 875, ...
    'Expected 875 archived participants.');


assert(M == 100, ...
    'Expected 100 archived outer partitions.');


assert(J == 3, ...
    'Expected three archived inner folds.');


% Create synthetic prediction arrays using actual
% participant and partition metadata.

Full = CreateArchive(S,216,5,M,J,1);


Full.Results.SubjectIndices = ...
    SplitInfo.SubjectIndices;


Full.PredOpts.Splits = PredSplits;

Full.PredOpts.FamilyKernel = SplitInfo.FamilyKernel;

Full.PredOpts.LeftOutFraction = ...
    SplitInfo.LeftOutFraction;


Full.Cfg.Prediction.LeftOutFraction = ...
    SplitInfo.LeftOutFraction;


Info = Paper3_ValidateStatisticalInputs(Full);



%% 9.1. Independently recover partition sizes

TrainSizes = zeros(M,1);

TestSizes = zeros(M,1);


for m = 1:M

    TrainSizes(m) = numel(PredSplits.tt{m});

    TestSizes(m) = numel(PredSplits.leftout{m});


    assert(TrainSizes(m)+TestSizes(m) == S);


    assert(Info.NumTrain(m) == TrainSizes(m));

    assert(Info.NumTest(m) == TestSizes(m));


    NumArchivedPartitionChecks = ...
        NumArchivedPartitionChecks+3;
end


assert(min(TrainSizes) == 700);

assert(max(TrainSizes) == 703);

assert(min(TestSizes) == 172);

assert(max(TestSizes) == 175);


NumArchivedPartitionChecks = ...
    NumArchivedPartitionChecks+4;



%% 9.2. Independently recover correction

IndependentCorrection = ...
    1/M+sum(TestSizes./TrainSizes)/M;


ExpectedFullCorrection = ...
    0.258842007497;


Error = abs( ...
    Info.Correction-IndependentCorrection);


assert(Error <= Tolerance);


assert(abs(Info.Correction- ...
    ExpectedFullCorrection) <= Tolerance);


MaxCorrectionError = ...
    max(MaxCorrectionError,Error);


NumArchivedPartitionChecks = ...
    NumArchivedPartitionChecks+2;



%% 9.3. Verify pairing with archived partitions

FullAlternative = Full;


FullAlternative.Results.R2_Cova = ...
    FullAlternative.Results.R2_Cova+single(0.01);


InfoPair = Paper3_ValidateStatisticalInputs( ...
    Full,FullAlternative);


assert(InfoPair.PairingVerified);


assert(isequal(InfoPair.NumTrain,TrainSizes));

assert(isequal(InfoPair.NumTest,TestSizes));


NumArchivedPartitionChecks = ...
    NumArchivedPartitionChecks+3;


Passed(7) = true;


fprintf('Test 7 passed: original archived partitions.\n');

fprintf('  Archived participants: %d\n',S);

fprintf('  Archived outer partitions: %d\n',M);

fprintf('  Inner folds per partition: %d\n',J);

fprintf('  Training sizes: %d-%d\n', ...
    min(TrainSizes),max(TrainSizes));

fprintf('  Test sizes: %d-%d\n', ...
    min(TestSizes),max(TestSizes));

fprintf('  Mean test/train ratio: %.12g\n', ...
    mean(TestSizes./TrainSizes));

fprintf('  Realized correction: %.12g\n', ...
    Info.Correction);

fprintf('  Archived partition checks: %d\n', ...
    NumArchivedPartitionChecks);

fprintf('  Maximum correction error: %.12g\n', ...
    MaxCorrectionError);



%% 10. Test 8: Participant and session compatibility

Cases = cell(0,3);


B = A;

B.Results.SubjectIndices([1,2]) = ...
    B.Results.SubjectIndices([2,1]);


Cases(end+1,:) = { ...
    B,'Reordered participants', ...
    'Incompatible ordered participant identifiers'};


B = A;

B.Results.SubjectIndices = ...
    B.Results.SubjectIndices+1000;


Cases(end+1,:) = { ...
    B,'Different participant identifiers', ...
    'Incompatible ordered participant identifiers'};


B = A;

B.Results.FactorNames([1,3]) = ...
    B.Results.FactorNames([3,1]);


Cases(end+1,:) = { ...
    B,'Reordered behavioral factors', ...
    'Incompatible behavioral factor ordering'};


B = A;

B.Results.FactorNames{1} = 'OtherFactor';


Cases(end+1,:) = { ...
    B,'Different behavioral factor names', ...
    'Incompatible behavioral factor ordering'};


B = A;

B.Cfg.Tasks.Names = {'REST2','REST1'};


Cases(end+1,:) = { ...
    B,'Reordered acquisition sessions', ...
    'Unexpected acquisition session definitions'};


B = A;

B.Cfg.Tasks.NumTimePoints(1) = ...
    B.Cfg.Tasks.NumTimePoints(1)-1;


Cases(end+1,:) = { ...
    B,'Different acquisition length', ...
    'Incompatible acquisition session definitions'};


B = A;

B.Cfg.Tasks.NumRuns(1) = ...
    B.Cfg.Tasks.NumRuns(1)+1;


Cases(end+1,:) = { ...
    B,'Different acquisition run count', ...
    'Incompatible acquisition session definitions'};


B = A;

B.Results.DirectionLabels = {'high','low'};


Cases(end+1,:) = { ...
    B,'Reordered filtering directions', ...
    'Unexpected filtering direction ordering'};


Count = RunRejectionCases(A,Cases,true);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(8) = true;


fprintf('Test 8 passed: participant and session compatibility.\n');

fprintf('  Rejected incompatibilities: %d\n',Count);



%% 11. Test 9: Prediction convention compatibility

Cases = cell(0,3);


B = A;

B.PredOpts.IncludeIntercept = true;


Cases(end+1,:) = { ...
    B,'Different intercept convention', ...
    'Incompatible prediction option: IncludeIntercept'};


B = A;

B.PredOpts.Covariate_REST1(1) = ...
    B.PredOpts.Covariate_REST1(1)+0.01;


Cases(end+1,:) = { ...
    B,'Different REST1 motion covariate', ...
    'Incompatible prediction option: Covariate_REST1'};


B = A;

B.PredOpts.Covariate_REST2(1) = ...
    B.PredOpts.Covariate_REST2(1)+0.01;


Cases(end+1,:) = { ...
    B,'Different REST2 motion covariate', ...
    'Incompatible prediction option: Covariate_REST2'};


B = A;

B.PredOpts.Lambda = 2*B.PredOpts.Lambda;

B.Cfg.Prediction.Lambda = B.PredOpts.Lambda;


Cases(end+1,:) = { ...
    B,'Different regularization grid', ...
    'Incompatible prediction option: Lambda'};


B = A;

B.PredOpts.LeftOutFraction = 0.25;

B.Cfg.Prediction.LeftOutFraction = 0.25;


Cases(end+1,:) = { ...
    B,'Different nominal test fraction', ...
    'Incompatible prediction option: LeftOutFraction'};


B = A;

B.Cfg.Data.ScrubbingThreshold = 0.3;


Cases(end+1,:) = { ...
    B,'Different scrubbing threshold', ...
    'Incompatible scrubbing thresholds'};


B = A;

B.Cfg.Data.TR = 0.8;


Cases(end+1,:) = { ...
    B,'Different temporal sampling interval', ...
    'Incompatible temporal sampling intervals'};


B = A;

B.PredOpts.AdditionalOption = true;


Cases(end+1,:) = { ...
    B,'Different prediction option fields', ...
    'Incompatible prediction option fields'};


% A different but internally valid family kernel.
% The related participants are always assigned
% together in the synthetic partitions.

B = A;

B.PredOpts.FamilyKernel(1,2) = 1;

B.PredOpts.FamilyKernel(2,1) = 1;


Cases(end+1,:) = { ...
    B,'Different family kernel', ...
    'Incompatible prediction option: FamilyKernel'};


Count = RunRejectionCases(A,Cases,true);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(9) = true;


fprintf('Test 9 passed: prediction convention compatibility.\n');

fprintf('  Rejected incompatibilities: %d\n',Count);



%% 12. Test 10: Outer partition integrity

Cases = cell(0,3);


B = A;

B.PredOpts.Splits.tt{1}(1) = ...
    B.PredOpts.Splits.leftout{1}(1);


Cases(end+1,:) = { ...
    B,'Outer training/test overlap', ...
    'Participant overlap in outer split'};


B = A;

B.PredOpts.Splits.tt{1}(1) = [];


Cases(end+1,:) = { ...
    B,'Incomplete outer participant coverage', ...
    'Incomplete participant coverage'};


B = A;

B.PredOpts.Splits.tt{1}(2) = ...
    B.PredOpts.Splits.tt{1}(1);


Cases(end+1,:) = { ...
    B,'Duplicate outer participant', ...
    'Partition contains duplicate participant indices'};


B = A;

B.PredOpts.Splits.tt{1}(1) = NumSubjects+1;


Cases(end+1,:) = { ...
    B,'Out-of-range outer participant', ...
    'Partition index exceeds the participant count'};


B = A;

B.PredOpts.Splits.tt{1}(1) = 0;


Cases(end+1,:) = { ...
    B,'Zero outer participant index','positive'};


B = A;

B.PredOpts.Splits.tt{1}(1) = 1.5;


Cases(end+1,:) = { ...
    B,'Noninteger outer participant index','integer'};


B = A;

B.PredOpts.Splits.tt{1}(1) = NaN;


Cases(end+1,:) = { ...
    B,'Nonfinite outer participant index','finite'};


B = A;

i = B.PredOpts.Splits.tt{1}(1);

j = B.PredOpts.Splits.leftout{1}(1);


B.PredOpts.FamilyKernel(i,j) = 1;

B.PredOpts.FamilyKernel(j,i) = 1;


Cases(end+1,:) = { ...
    B,'Outer family leakage', ...
    'Family leakage in outer split'};


Count = RunRejectionCases(A,Cases,false);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);



%% 12.1. Valid partitions with different ordering

Cases = cell(0,3);


B = A;

B.PredOpts.Splits.tt{1} = ...
    flip(B.PredOpts.Splits.tt{1});


% Single-archive integrity remains valid.

Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered outer training participants', ...
    'Incompatible prediction option: Splits'};


B = A;

B.PredOpts.Splits.leftout{1} = ...
    flip(B.PredOpts.Splits.leftout{1});


Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered outer test participants', ...
    'Incompatible prediction option: Splits'};


B = A;


Fields = {'tt','leftout','train','test'};


for f = 1:numel(Fields)

    Field = Fields{f};


    B.PredOpts.Splits.(Field)([1,2]) = ...
        B.PredOpts.Splits.(Field)([2,1]);
end


Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered outer iterations', ...
    'Incompatible prediction option: Splits'};


Count = RunRejectionCases(A,Cases,true);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(10) = true;


fprintf('Test 10 passed: outer partition integrity.\n');

fprintf('  Rejected outer partition cases: 11\n');



%% 13. Test 11: Inner partition integrity

Cases = cell(0,3);


B = A;

B.PredOpts.Splits.train{1}{1}(1) = ...
    B.PredOpts.Splits.test{1}{1}(1);


Cases(end+1,:) = { ...
    B,'Inner training/validation overlap', ...
    'Participant overlap in outer split'};


B = A;

B.PredOpts.Splits.train{1}{1}(1) = [];


Cases(end+1,:) = { ...
    B,'Incomplete inner participant coverage', ...
    'Incorrect participant coverage'};


B = A;

B.PredOpts.Splits.train{1}{1}(2) = ...
    B.PredOpts.Splits.train{1}{1}(1);


Cases(end+1,:) = { ...
    B,'Duplicate inner participant', ...
    'Partition contains duplicate participant indices'};


B = A;

B.PredOpts.Splits.train{1}{1}(1) = ...
    B.PredOpts.Splits.leftout{1}(1);


Cases(end+1,:) = { ...
    B,'Outer test participant in inner training', ...
    'Incorrect participant coverage'};


B = A;

B.PredOpts.Splits.test{1}{1}(1) = ...
    B.PredOpts.Splits.leftout{1}(1);


Cases(end+1,:) = { ...
    B,'Outer test participant in inner validation', ...
    'Incorrect participant coverage'};


B = A;

B.PredOpts.Splits.train{1}(end) = [];


Cases(end+1,:) = { ...
    B,'Missing inner training fold', ...
    'Invalid inner training folds'};


B = A;

B.PredOpts.Splits.test{1}(end) = [];


Cases(end+1,:) = { ...
    B,'Missing inner validation fold', ...
    'Invalid inner validation folds'};


B = A;

B.PredOpts.Splits.train{1}{2} = ...
    B.PredOpts.Splits.train{1}{1};

B.PredOpts.Splits.test{1}{2} = ...
    B.PredOpts.Splits.test{1}{1};


Cases(end+1,:) = { ...
    B,'Repeated inner validation membership', ...
    'Incorrect inner validation coverage'};


% Construct family leakage within an inner fold
% while preserving the first outer partition.

B = A;

i = B.PredOpts.Splits.train{1}{1}(1);

j = B.PredOpts.Splits.test{1}{1}(1);


B.PredOpts.FamilyKernel(i,j) = 1;

B.PredOpts.FamilyKernel(j,i) = 1;


Cases(end+1,:) = { ...
    B,'Inner family leakage', ...
    'inner fold 1'};


Count = RunRejectionCases(A,Cases,false);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);



%% 13.1. Valid inner partitions with different ordering

Cases = cell(0,3);


B = A;

B.PredOpts.Splits.train{1}{1} = ...
    flip(B.PredOpts.Splits.train{1}{1});


Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered inner training participants', ...
    'Incompatible prediction option: Splits'};


B = A;

B.PredOpts.Splits.test{1}{1} = ...
    flip(B.PredOpts.Splits.test{1}{1});


Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered inner validation participants', ...
    'Incompatible prediction option: Splits'};


B = A;

B.PredOpts.Splits.train{1}([1,2]) = ...
    B.PredOpts.Splits.train{1}([2,1]);


B.PredOpts.Splits.test{1}([1,2]) = ...
    B.PredOpts.Splits.test{1}([2,1]);


Paper3_ValidateStatisticalInputs(B);


Cases(end+1,:) = { ...
    B,'Reordered inner folds', ...
    'Incompatible prediction option: Splits'};


Count = RunRejectionCases(A,Cases,true);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


Passed(11) = true;


fprintf('Test 11 passed: inner partition integrity.\n');

fprintf('  Rejected inner partition cases: 12\n');



%% 14. Test 12: Malformed and incomplete archives

Cases = cell(0,3);


%% 14.1. Missing required fields

Fields = {'Results','PredOpts','Cfg'};


for f = 1:numel(Fields)

    B = rmfield(A,Fields{f});


    Cases(end+1,:) = { ...
        B,['Missing ',Fields{f}], ...
        ['Missing field: Archive.',Fields{f}]};
end


Fields = { ...
    'R2','R2_Cova','LambdaOpt','KValues', ...
    'FactorNames','SubjectIndices','Completed'};


for f = 1:numel(Fields)

    B = A;

    B.Results = rmfield(B.Results,Fields{f});


    Cases(end+1,:) = { ...
        B,['Missing Results.',Fields{f}], ...
        ['Missing field: Results.',Fields{f}]};
end


Fields = { ...
    'NumOuterSplits','NumInnerFolds', ...
    'LeftOutFraction','Lambda','FamilyKernel', ...
    'IncludeIntercept','Covariate_REST1', ...
    'Covariate_REST2','Splits'};


for f = 1:numel(Fields)

    B = A;

    B.PredOpts = rmfield(B.PredOpts,Fields{f});


    Cases(end+1,:) = { ...
        B,['Missing PredOpts.',Fields{f}], ...
        ['Missing field: PredOpts.',Fields{f}]};
end


Fields = {'Atlas','Tasks','Data','Prediction'};


for f = 1:numel(Fields)

    B = A;

    B.Cfg = rmfield(B.Cfg,Fields{f});


    Cases(end+1,:) = { ...
        B,['Missing Cfg.',Fields{f}], ...
        ['Missing field: Cfg.',Fields{f}]};
end


Fields = {'tt','leftout','train','test'};


for f = 1:numel(Fields)

    B = A;

    B.PredOpts.Splits = ...
        rmfield(B.PredOpts.Splits,Fields{f});


    Cases(end+1,:) = { ...
        B,['Missing partition field ',Fields{f}], ...
        ['Missing field: PredOpts.Splits.',Fields{f}]};
end



%% 14.2. Participant and factor metadata

B = A;

B.Results.SubjectIndices(2) = ...
    B.Results.SubjectIndices(1);


Cases(end+1,:) = { ...
    B,'Duplicate participant identifier', ...
    'Participant identifiers must be unique'};


B = A;

B.Results.SubjectIndices(1) = NaN;


Cases(end+1,:) = { ...
    B,'Nonfinite participant identifier','finite'};


B = A;

B.Results.FactorNames{1} = 'Cognition';


Cases(end+1,:) = { ...
    B,'Duplicate behavioral factor', ...
    'Behavioral factor names must be unique'};


B = A;

B.Results.FactorNames{2} = 'OtherFactor';


Cases(end+1,:) = { ...
    B,'Missing Cognition factor', ...
    'Expected exactly one Cognition factor'};


B = A;

B.Results.FactorNames(end) = [];


Cases(end+1,:) = { ...
    B,'Incorrect number of behavioral factors', ...
    'Expected four behavioral factors'};



%% 14.3. Prediction settings

B = A;

B.PredOpts.NumOuterSplits = 1;


Cases(end+1,:) = { ...
    B,'Insufficient outer partitions','>= 2'};


B = A;

B.PredOpts.NumInnerFolds = 1;


Cases(end+1,:) = { ...
    B,'Insufficient inner folds','>= 2'};


B = A;

B.PredOpts.NumOuterSplits = NumSplits+1;


Cases(end+1,:) = { ...
    B,'Inconsistent outer partition count', ...
    'Inconsistent prediction configuration'};


B = A;

B.PredOpts.Lambda(1) = 0;


Cases(end+1,:) = { ...
    B,'Nonpositive regularization parameter', ...
    'positive'};


B = A;

B.PredOpts.IncludeIntercept = 0;


Cases(end+1,:) = { ...
    B,'Nonlogical intercept convention', ...
    'Invalid covariate intercept convention'};


B = A;

B.PredOpts.FamilyKernel(end,:) = [];


Cases(end+1,:) = { ...
    B,'Incorrect family kernel dimensions', ...
    'Incorrect family kernel dimensions'};


B = A;

B.PredOpts.FamilyKernel(1,2) = 1;


Cases(end+1,:) = { ...
    B,'Asymmetric family kernel', ...
    'Family kernel must be symmetric'};


B = A;

B.PredOpts.FamilyKernel(1,1) = 0;


Cases(end+1,:) = { ...
    B,'Nonunit family kernel diagonal', ...
    'Family kernel must have a unit diagonal'};


B = A;

B.PredOpts.Covariate_REST1(end) = [];


Cases(end+1,:) = { ...
    B,'Incorrect motion covariate length', ...
    'Incorrect covariate dimensions'};


B = A;

B.PredOpts.Covariate_REST2(1) = NaN;


Cases(end+1,:) = { ...
    B,'Nonfinite motion covariate','finite'};



%% 14.4. Spectral metadata

B = A;

B.Cfg.Atlas.RegionIndices(end) = [];


Cases(end+1,:) = { ...
    B,'Incorrect region selection length', ...
    'Region selection does not match atlas size'};


B = A;

B.Cfg.Atlas.RegionIndices(2) = ...
    B.Cfg.Atlas.RegionIndices(1);


Cases(end+1,:) = { ...
    B,'Duplicate region selection', ...
    'Region selection contains duplicate indices'};


B = A;

B.Results.KValues = 5;


Cases(end+1,:) = { ...
    B,'Single spectral cutoff', ...
    'At least two spectral cutoffs are required'};


B = A;

B.Results.KValues(2) = B.Results.KValues(1);


Cases(end+1,:) = { ...
    B,'Repeated spectral cutoff', ...
    'Spectral cutoffs must be strictly increasing'};


B = A;

B.Results.KValues = flip(B.Results.KValues);


Cases(end+1,:) = { ...
    B,'Decreasing spectral cutoffs', ...
    'Spectral cutoffs must be strictly increasing'};


B = A;

B.Results.KValues(end) = NumRegions+1;


Cases(end+1,:) = { ...
    B,'Spectral cutoff above atlas size', ...
    'Spectral cutoff exceeds the atlas size'};


B = A;

B.Results.NumRegions = NumRegions+1;


Cases(end+1,:) = { ...
    B,'Inconsistent archived atlas size', ...
    'Inconsistent archived atlas size'};


B = A;

B.Results.Scale = B.Cfg.Atlas.Scale+1;


Cases(end+1,:) = { ...
    B,'Inconsistent archived atlas scale', ...
    'Inconsistent archived atlas scale'};


B = A;

B.Results.ActualSpectralFractions = ...
    B.Results.KValues(:)/NumRegions+0.01;


Cases(end+1,:) = { ...
    B,'Incorrect actual spectral fractions', ...
    'Inconsistent actual spectral fractions'};


B = A;

B.Results.ActualSpectralFractions = 0.5;


Cases(end+1,:) = { ...
    B,'Incorrect actual fraction dimensions', ...
    'Incorrect actual spectral fraction dimensions'};


B = A;

B.Results.TargetSpectralFractions = ...
    linspace(0.1,1,NumCutoffs-1);


Cases(end+1,:) = { ...
    B,'Incorrect nominal fraction dimensions', ...
    'Incorrect target spectral fraction dimensions'};


B = A;

B.Results.TargetSpectralFractions = ...
    linspace(1,0.1,NumCutoffs);


Cases(end+1,:) = { ...
    B,'Decreasing nominal spectral fractions', ...
    'Target spectral fractions must increase'};



%% 14.5. Prediction arrays

for f = 1:numel(ResultFields)

    Field = ResultFields{f};


    B = A;

    B.Results.(Field) = ...
        B.Results.(Field)(1:end-1,:,:,:,:,:);


    Cases(end+1,:) = { ...
        B,['Incorrect cutoff dimensions: ',Field], ...
        'Incorrect prediction dimensions'};


    B = A;

    B.Results.(Field) = ...
        B.Results.(Field)(:,1:end-1,:,:,:,:);


    Cases(end+1,:) = { ...
        B,['Incorrect split dimensions: ',Field], ...
        'Incorrect prediction dimensions'};


    B = A;

    B.Results.(Field) = ...
        complex(B.Results.(Field),1);


    Cases(end+1,:) = { ...
        B,['Complex prediction array: ',Field], ...
        'real'};


    B = A;

    B.Results.(Field) = [];


    Cases(end+1,:) = { ...
        B,['Empty prediction array: ',Field], ...
        'nonempty'};
end


B = A;

B.Results.R2 = repmat( ...
    B.Results.R2,[1,1,1,1,1,1,2]);


Cases(end+1,:) = { ...
    B,'Seven-dimensional prediction array', ...
    'Unexpected prediction dimensions'};


B = A;

B.Results.R2 = int32(B.Results.R2);


Cases(end+1,:) = { ...
    B,'Integer prediction array','single'};



%% 14.6. Completion status

B = A;

B.Results.Completed(1) = false;


Cases(end+1,:) = { ...
    B,'Incomplete prediction archive', ...
    'Prediction archive is incomplete'};


B = A;

B.Results.Completed = double(B.Results.Completed);


Cases(end+1,:) = { ...
    B,'Nonlogical completion status', ...
    'Completion status must be logical'};


B = A;

B.Results.Completed = B.Results.Completed';


Cases(end+1,:) = { ...
    B,'Incorrect completion dimensions', ...
    'Incorrect completion status dimensions'};



%% 14.7. Partition structure

B = A;

B.PredOpts.Splits.tt(end) = [];


Cases(end+1,:) = { ...
    B,'Missing outer training partition', ...
    'Invalid outer partition structure'};


B = A;

B.PredOpts.Splits.leftout = ...
    ones(NumSplits,1);


Cases(end+1,:) = { ...
    B,'Noncell outer test partitions', ...
    'Invalid outer partition structure'};



%% 14.8. Execute malformed archive cases

Count = RunRejectionCases(A,Cases,false);


NumRejected = NumRejected+Count;

NumExpectedRejected = ...
    NumExpectedRejected+size(Cases,1);


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs(), ...
    'Missing input archive','');


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs(A,A,A), ...
    'Too many input archives','');


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs(42), ...
    'Nonstructure input archive', ...
    'Prediction archive must be a scalar structure');


ExpectFailure(@() ...
    Paper3_ValidateStatisticalInputs([A,A]), ...
    'Nonscalar input archive', ...
    'Prediction archive must be a scalar structure');


NumRejected = NumRejected+4;

NumExpectedRejected = NumExpectedRejected+4;


Passed(12) = true;


fprintf('Test 12 passed: malformed and incomplete archives.\n');

fprintf('  Rejected malformed cases: %d\n',Count+4);



%% 15. Optional empirical archive validation

ArchivePairs = ValidationOpts.ArchivePairs;


if ~isempty(ArchivePairs)

    fprintf('\nEmpirical prediction archive validation\n');

    fprintf('=======================================\n\n');


    for p = 1:size(ArchivePairs,1)

        FileA = ArchivePairs{p,1};

        FileB = ArchivePairs{p,2};


        assert(isfile(FileA), ...
            'Prediction archive not found: %s',FileA);


        EmpiricalA = load(FileA, ...
            'Results','PredOpts','Cfg');


        Info = Paper3_ValidateStatisticalInputs( ...
            EmpiricalA);


        NumEmpiricalArchives = ...
            NumEmpiricalArchives+1;


        fprintf('Archive A: %s\n',FileA);

        fprintf('  Participants: %d\n',Info.NumSubjects);

        fprintf('  Regions: %d\n', ...
            Info.ArchiveA.NumRegions);

        fprintf('  Configurations: %d\n', ...
            Info.ArchiveA.NumConfigurations);

        fprintf('  Correction: %.12g\n',Info.Correction);


        if ~isempty(FileB)

            assert(isfile(FileB), ...
                'Prediction archive not found: %s',FileB);


            EmpiricalB = load(FileB, ...
                'Results','PredOpts','Cfg');


            Info = Paper3_ValidateStatisticalInputs( ...
                EmpiricalA,EmpiricalB);


            assert(Info.PairingVerified);


            NumEmpiricalArchives = ...
                NumEmpiricalArchives+1;


            NumEmpiricalPairs = NumEmpiricalPairs+1;


            fprintf('Archive B: %s\n',FileB);

            fprintf('  Pairing verified.\n');
        end


        clear EmpiricalA EmpiricalB;
    end

else

    fprintf('\nOptional empirical archive checks not requested.\n');
end



%% 16. Global validation summary

assert(all(Passed), ...
    'One or more validation tests failed.');


assert(NumRejected == NumExpectedRejected, ...
    'Incorrect number of rejected invalid inputs.');


fprintf('\nGlobal validation summary\n');

fprintf('=========================\n\n');


fprintf('Tests passed: %d/%d\n', ...
    nnz(Passed),NumTests);

fprintf('Metadata checks: %d\n',NumMetadataChecks);

fprintf('Identical pairing checks: %d\n', ...
    NumIdenticalPairChecks);

fprintf('Atlas configurations: %d\n', ...
    numel(FlatArchives));

fprintf('Atlas comparisons: %d\n', ...
    NumAtlasComparisons);

fprintf('Completion checks: %d\n', ...
    NumCompletionChecks);

fprintf('Multidimensional checks: %d\n', ...
    NumMultidimensionalChecks);

fprintf('NaN metadata checks: %d\n',NumNaNChecks);

fprintf('Archived partition checks: %d\n', ...
    NumArchivedPartitionChecks);

fprintf('Archived outer partitions checked: %d\n',M);

fprintf('Invalid inputs rejected: %d/%d\n', ...
    NumRejected,NumExpectedRejected);


fprintf('\nMaximum correction error: %.12g\n', ...
    MaxCorrectionError);

fprintf('Maximum spectral fraction error: %.12g\n', ...
    MaxSpectralFractionError);

fprintf('Full-cohort realized correction: %.12g\n', ...
    IndependentCorrection);


fprintf('\nEmpirical archives checked: %d\n', ...
    NumEmpiricalArchives);

fprintf('Empirical archive pairs checked: %d\n', ...
    NumEmpiricalPairs);


fprintf('\nTotal validation time: %.4f seconds\n', ...
    toc(TotalTimer));


fprintf('\nAll statistical input tests passed.\n');



%% Local functions

function A = CreateArchive(S,R,NK,M,J,C)
% Construct a deterministic synthetic prediction
% archive with internally consistent metadata.



    %% 1. Configuration

    Cfg = struct();


    Cfg.Atlas.Scale = 3;

    Cfg.Atlas.IsCortexOnly = true;

    Cfg.Atlas.NumRegions = R;

    Cfg.Atlas.RegionIndices = 1:R;


    Cfg.Tasks.Names = {'REST1','REST2'};

    Cfg.Tasks.NumRuns = [2,2];

    Cfg.Tasks.NumTimePoints = [1194,1194];


    Cfg.Data.TR = 0.72;

    Cfg.Data.ScrubbingThreshold = 0.5;


    Cfg.Prediction.NumOuterSplits = M;

    Cfg.Prediction.NumInnerFolds = J;

    Cfg.Prediction.LeftOutFraction = 0.2;

    Cfg.Prediction.Lambda = logspace(-4,4,25);



    %% 2. Prediction options

    PredOpts = struct();


    PredOpts.NumOuterSplits = M;

    PredOpts.NumInnerFolds = J;

    PredOpts.LeftOutFraction = ...
        Cfg.Prediction.LeftOutFraction;


    PredOpts.Lambda = Cfg.Prediction.Lambda;


    PredOpts.FamilyKernel = eye(S);


    PredOpts.IncludeIntercept = false;


    PredOpts.Covariate_REST1 = ...
        linspace(0.05,0.2,S)';


    PredOpts.Covariate_REST2 = ...
        linspace(0.06,0.21,S)';



    %% 3. Synthetic nested partitions

    PredOpts.Splits = CreatePartitions(S,M,J);



    %% 4. Spectral metadata

    KValues = round(linspace( ...
        max(round(0.025*R),1),R,NK));


    assert(numel(unique(KValues)) == NK, ...
        'Synthetic spectral cutoffs must be unique.');



    %% 5. Prediction arrays

    Dimensions = [NK,M,4,2,2,C];


    Values = reshape( ...
        single(linspace(-0.1,0.2,prod(Dimensions))), ...
        Dimensions);


    Results = struct();


    Results.R2 = Values;

    Results.R2_Cova = Values-single(0.005);

    Results.LambdaOpt = ones(Dimensions,'single');


    Results.KValues = KValues;


    Results.FactorNames = { ...
        'MentalHealth', ...
        'Cognition', ...
        'ProcessingSpeed', ...
        'SubstanceUse'};


    Results.SubjectIndices = ...
        (100001:100000+S)';


    Results.Completed = true(NK,1);



    %% 6. Assemble archive

    A = struct();


    A.Results = Results;

    A.PredOpts = PredOpts;

    A.Cfg = Cfg;

end



function Splits = CreatePartitions(S,M,J)
% Construct deterministic nested partitions.
%
% For the reduced synthetic cohort, participants
% are rotated in blocks of two so that participants
% 1 and 2 always remain together in outer and inner
% partitions.
%
% The full-cohort synthetic partitions are replaced
% with the original archived partitions before use.



    %% 1. Initialize partition structure

    Splits = struct();


    Splits.tt = cell(1,M);

    Splits.leftout = cell(1,M);

    Splits.train = cell(1,M);

    Splits.test = cell(1,M);


    NumTest = round(0.2*S);

    NumTrain = S-NumTest;



    %% 2. Outer and inner partitions

    for m = 1:M


        %% 2.1. Outer partition

        Order = circshift(1:S, ...
            [0,2*(m-1)]);


        OuterTrain = Order(1:NumTrain);

        OuterTest = Order(NumTrain+1:end);


        Splits.tt{m} = OuterTrain;

        Splits.leftout{m} = OuterTest;



        %% 2.2. Inner partitions

        Boundaries = round( ...
            linspace(0,NumTrain,J+1));


        InnerTrain = cell(1,J);

        InnerTest = cell(1,J);


        for j = 1:J

            ValidationPositions = ...
                Boundaries(j)+1:Boundaries(j+1);


            TrainingMask = true(1,NumTrain);

            TrainingMask(ValidationPositions) = false;


            InnerTrain{j} = OuterTrain(TrainingMask);

            InnerTest{j} = ...
                OuterTrain(ValidationPositions);
        end


        Splits.train{m} = InnerTrain;

        Splits.test{m} = InnerTest;
    end
end



function Count = RunRejectionCases(A,Cases,Pairwise)
% Execute invalid input cases and verify that each
% fails for its intended reason.



    Count = 0;


    for c = 1:size(Cases,1)

        B = Cases{c,1};

        Description = Cases{c,2};

        ExpectedMessage = Cases{c,3};


        if Pairwise

            Action = @() ...
                Paper3_ValidateStatisticalInputs(A,B);

        else

            Action = @() ...
                Paper3_ValidateStatisticalInputs(B);
        end


        ExpectFailure(Action, ...
            Description,ExpectedMessage);


        Count = Count+1;
    end
end



function ExpectFailure(Action,Description,ExpectedMessage)
% Verify rejection and, where specified, check the
% expected diagnostic message.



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
