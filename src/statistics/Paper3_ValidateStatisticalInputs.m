function Info = Paper3_ValidateStatisticalInputs(A,B)
% Paper3_ValidateStatisticalInputs
%
% Validate prediction archives and verify pairing
% compatibility for Paper 3 statistical analyses.
%
% SYNTAX
%
%   Info = Paper3_ValidateStatisticalInputs(A)
%
%   Info = Paper3_ValidateStatisticalInputs(A,B)
%
% DESCRIPTION
%
%   Validates the common structure of migrated
%   Paper 3 prediction result archives.
%
%   When two archives are supplied, verifies that
%   their prediction results correspond to the same
%   ordered participants, behavioral factors,
%   acquisition sessions, prediction partitions,
%   and prediction conventions.
%
%   Extracts the realized outer training and test
%   sample sizes for corrected resampling inference.
%
% INPUTS
%
%   A
%       Scalar structure containing the variables
%       Results, PredOpts, and Cfg loaded from a
%       Paper 3 prediction result archive.
%
%   B
%       Optional second prediction archive with
%       the same top-level structure.
%
%       Default: [].
%
% OUTPUTS
%
%   Info
%       Scalar structure containing:
%
%       NumSubjects
%           Number of participants.
%
%       SubjectIndices
%           Ordered participant identifiers.
%
%       NumSplits
%           Number of outer prediction partitions.
%
%       NumInnerFolds
%           Number of inner cross-validation folds.
%
%       NumTrain
%           Realized outer training sample sizes.
%
%       NumTest
%           Realized outer test sample sizes.
%
%       FactorNames
%           Ordered behavioral factor names.
%
%       SessionNames
%           Ordered acquisition session names.
%
%       DirectionNames
%           Ordered filtering direction names.
%
%       CognitionIndex
%           Index of the primary inferential target.
%
%       Correction
%           Realized resampling correction.
%
%       CorrectionInfo
%           Resampling correction diagnostics.
%
%       ArchiveA
%           Dimensions and spectral metadata of A.
%
%       ArchiveB
%           Dimensions and spectral metadata of B.
%
%           Empty when B is not supplied.
%
%       PairingVerified
%           Logical flag indicating whether
%           compatibility between two archives
%           has been verified.
%
% NOTES
%
%   - Both outer and inner prediction partitions
%     are compared exactly, including their order.
%
%   - Different atlas resolutions, region
%     selections, spectral cutoffs, and numbers
%     of configurations are permitted.
%
%   - All prediction computations must have
%     completed before statistical analysis.
%
%   - NaN prediction values are permitted at the
%     archive level because some feature types
%     are undefined over parts of the spectral
%     interval.
%
%   - Infinite prediction values are rejected.
%
%   - Finite statistical support must be verified
%     by the calling statistical routine.
%
%   - Configuration identity and scientific
%     contrast definitions must be verified by
%     the layer-specific statistical routines.
%
%   - The function verifies compatibility of
%     archived metadata. It cannot independently
%     establish that archived prediction values
%     were generated using those metadata.
%
% DEPENDENCIES
%
%   GSPTB_ComputeResamplingCorrection
%
% SEE ALSO
%
%   GSPTB_LoadPredictionSplits,
%   GSPTB_CompareCurves,
%   GSPTB_CorrectedResampledTTest.



    %% 1. Input initialization
    
    narginchk(1,2);
    
    if nargin < 2
        B = [];
    end
    
    
    
    %% 2. Validate reference archive
    
    [ArchiveA,NumTrain,NumTest] = ValidateArchive(A);
    
    
    
    %% 3. Validate alternative archive
    
    ArchiveB = [];
    
    PairingVerified = false;
    
    if ~isempty(B)
    
        [ArchiveB,NumTrainB,NumTestB] = ...
            ValidateArchive(B);
    
    
        %% 3.1. Participant and behavioral metadata
    
        assert(isequal( ...
            A.Results.SubjectIndices(:), ...
            B.Results.SubjectIndices(:)), ...
            'Incompatible ordered participant identifiers.');
    
        assert(isequal( ...
            A.Results.FactorNames(:), ...
            B.Results.FactorNames(:)), ...
            'Incompatible behavioral factor ordering.');
    
        assert(isequal( ...
            A.Cfg.Tasks,B.Cfg.Tasks), ...
            'Incompatible acquisition session definitions.');
    
    
        %% 3.2. Prediction conventions
    
        % PredOpts contains the prediction settings,
        % family kernel, covariates, and actual splits.
        %
        % Compare each field separately to provide
        % informative incompatibility messages.
    
        FieldsA = sort(fieldnames(A.PredOpts));
    
        FieldsB = sort(fieldnames(B.PredOpts));
    
        assert(isequal(FieldsA,FieldsB), ...
            'Incompatible prediction option fields.');
    
        for f = 1:numel(FieldsA)
    
            Field = FieldsA{f};
    
            assert(isequaln( ...
                A.PredOpts.(Field), ...
                B.PredOpts.(Field)), ...
                'Incompatible prediction option: %s.',Field);
        end
    
    
        %% 3.3. Data processing conventions
    
        assert(isequal( ...
            A.Cfg.Data.ScrubbingThreshold, ...
            B.Cfg.Data.ScrubbingThreshold), ...
            'Incompatible scrubbing thresholds.');
    
        assert(isequal( ...
            A.Cfg.Data.TR,B.Cfg.Data.TR), ...
            'Incompatible temporal sampling intervals.');
    
    
        %% 3.4. Realized partition sizes
    
        assert(isequal(NumTrain,NumTrainB), ...
            'Incompatible realized training sample sizes.');
    
        assert(isequal(NumTest,NumTestB), ...
            'Incompatible realized test sample sizes.');
    
        PairingVerified = true;
    end
    
    
    
    %% 4. Realized resampling correction
    
    [Correction,CorrectionInfo] = ...
        GSPTB_ComputeResamplingCorrection( ...
            NumTrain,NumTest);
    
    
    
    %% 5. Assemble common statistical metadata
    
    Info = struct();
    
    Info.NumSubjects = ...
        numel(A.Results.SubjectIndices);
    
    Info.SubjectIndices = ...
        A.Results.SubjectIndices(:);
    
    Info.NumSplits = ...
        A.PredOpts.NumOuterSplits;
    
    Info.NumInnerFolds = ...
        A.PredOpts.NumInnerFolds;
    
    Info.NumTrain = NumTrain;
    
    Info.NumTest = NumTest;
     
    Info.FactorNames = ...
        A.Results.FactorNames(:)';
    
    Info.SessionNames = ...
        A.Cfg.Tasks.Names(:)';
    
    Info.DirectionNames = {'low','high'};
    
    Info.CognitionIndex = find(strcmp( ...
        Info.FactorNames,'Cognition'));
    
    Info.Correction = Correction;
    
    Info.CorrectionInfo = CorrectionInfo;
    
    Info.ArchiveA = ArchiveA;
    
    Info.ArchiveB = ArchiveB;
    
    Info.PairingVerified = PairingVerified; 
end
    
    
    
%% Local functions

function [Archive,NumTrain,NumTest] = ValidateArchive(A)
% Validate the common structure and prediction
% metadata of one result archive.



    %% 1. Required archive fields

    assert(isstruct(A) && isscalar(A), ...
        'Prediction archive must be a scalar structure.');

    RequireFields(A, ...
        {'Results','PredOpts','Cfg'},'Archive');

    Results = A.Results;

    PredOpts = A.PredOpts;

    Cfg = A.Cfg;

    RequireFields(Results,{ ...
        'R2','R2_Cova','LambdaOpt', ...
        'KValues','FactorNames', ...
        'SubjectIndices','Completed'}, ...
        'Results');

    RequireFields(PredOpts,{ ...
        'NumOuterSplits','NumInnerFolds', ...
        'LeftOutFraction','Lambda','FamilyKernel', ...
        'IncludeIntercept','Covariate_REST1', ...
        'Covariate_REST2','Splits'}, ...
        'PredOpts');

    RequireFields(Cfg, ...
        {'Atlas','Tasks','Data','Prediction'},'Cfg');

    RequireFields(Cfg.Atlas,{ ...
        'Scale','IsCortexOnly', ...
        'NumRegions','RegionIndices'}, ...
        'Cfg.Atlas');

    RequireFields(Cfg.Tasks, ...
        {'Names','NumRuns','NumTimePoints'}, ...
        'Cfg.Tasks');

    RequireFields(Cfg.Data, ...
        {'TR','ScrubbingThreshold'},'Cfg.Data');

    RequireFields(Cfg.Prediction,{ ...
        'NumOuterSplits','NumInnerFolds', ...
        'LeftOutFraction','Lambda'}, ...
        'Cfg.Prediction');



    %% 2. Participant metadata

    validateattributes(Results.SubjectIndices, ...
        {'numeric'}, ...
        {'real','finite','integer', ...
         'positive','vector','nonempty'});

    SubjectIndices = Results.SubjectIndices(:);

    NumSubjects = numel(SubjectIndices);

    assert(numel(unique(SubjectIndices)) == NumSubjects, ...
        'Participant identifiers must be unique.');



    %% 3. Behavioral and session metadata

    assert(iscellstr(Results.FactorNames) && ...
        isvector(Results.FactorNames), ...
        'Invalid behavioral factor names.');

    FactorNames = Results.FactorNames(:)';

    NumFactors = numel(FactorNames);

    assert(NumFactors == 4, ...
        'Expected four behavioral factors.');

    assert(numel(unique(FactorNames)) == NumFactors, ...
        'Behavioral factor names must be unique.');

    assert(nnz(strcmp(FactorNames,'Cognition')) == 1, ...
        'Expected exactly one Cognition factor.');

    assert(iscellstr(Cfg.Tasks.Names) && ...
        isequal(Cfg.Tasks.Names(:)',{'REST1','REST2'}), ...
        'Unexpected acquisition session definitions.');

    NumSessions = 2;

    NumDirections = 2;

    if isfield(Results,'DirectionLabels')

        assert(isequal( ...
            Results.DirectionLabels(:)', ...
            {'low','high'}), ...
            'Unexpected filtering direction ordering.');
    end



    %% 4. Prediction configuration

    validateattributes(PredOpts.NumOuterSplits, ...
        {'numeric'}, ...
        {'real','finite','integer','scalar','>=',2});

    validateattributes(PredOpts.NumInnerFolds, ...
        {'numeric'}, ...
        {'real','finite','integer','scalar','>=',2});

    NumSplits = double(PredOpts.NumOuterSplits);

    NumInnerFolds = double(PredOpts.NumInnerFolds);

    validateattributes(PredOpts.LeftOutFraction, ...
        {'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});

    validateattributes(PredOpts.Lambda, ...
        {'single','double'}, ...
        {'real','finite','positive','vector','nonempty'});

    assert(islogical(PredOpts.IncludeIntercept) && ...
        isscalar(PredOpts.IncludeIntercept), ...
        'Invalid covariate intercept convention.');

    PredictionFields = { ...
        'NumOuterSplits', ...
        'NumInnerFolds', ...
        'LeftOutFraction', ...
        'Lambda'};

    for f = 1:numel(PredictionFields)

        Field = PredictionFields{f};

        assert(isequaln( ...
            PredOpts.(Field),Cfg.Prediction.(Field)), ...
            'Inconsistent prediction configuration: %s.', ...
            Field);
    end



    %% 5. Family kernel and motion covariates

    validateattributes(PredOpts.FamilyKernel, ...
        {'numeric','logical'}, ...
        {'real','finite','2d'});

    FamilyKernel = PredOpts.FamilyKernel;

    assert(isequal(size(FamilyKernel), ...
        [NumSubjects,NumSubjects]), ...
        'Incorrect family kernel dimensions.');

    assert(isequal(FamilyKernel,FamilyKernel'), ...
        'Family kernel must be symmetric.');

    assert(all(diag(FamilyKernel) == 1), ...
        'Family kernel must have a unit diagonal.');

    CovariateFields = { ...
        'Covariate_REST1','Covariate_REST2'};

    for f = 1:numel(CovariateFields)

        Field = CovariateFields{f};

        validateattributes(PredOpts.(Field), ...
            {'single','double'}, ...
            {'real','finite','vector','nonempty'});

        assert(numel(PredOpts.(Field)) == NumSubjects, ...
            'Incorrect covariate dimensions: %s.',Field);
    end



    %% 6. Spectral metadata

    validateattributes(Cfg.Atlas.NumRegions, ...
        {'numeric'}, ...
        {'real','finite','integer','scalar','positive'});

    NumRegions = double(Cfg.Atlas.NumRegions);

    validateattributes(Cfg.Atlas.RegionIndices, ...
        {'numeric'}, ...
        {'real','finite','integer', ...
         'positive','vector','nonempty'});

    RegionIndices = Cfg.Atlas.RegionIndices(:);

    assert(numel(RegionIndices) == NumRegions, ...
        'Region selection does not match atlas size.');

    assert(numel(unique(RegionIndices)) == NumRegions, ...
        'Region selection contains duplicate indices.');

    validateattributes(Results.KValues, ...
        {'numeric'}, ...
        {'real','finite','integer','positive','vector'});

    KValues = double(Results.KValues(:));

    NumCutoffs = numel(KValues);

    assert(NumCutoffs >= 2, ...
        'At least two spectral cutoffs are required.');

    assert(all(diff(KValues) > 0), ...
        'Spectral cutoffs must be strictly increasing.');

    assert(all(KValues <= NumRegions), ...
        'Spectral cutoff exceeds the atlas size.');

    ActualFractions = KValues/NumRegions;

    if isfield(Results,'NumRegions')

        assert(Results.NumRegions == NumRegions, ...
            'Inconsistent archived atlas size.');
    end

    if isfield(Results,'Scale')

        assert(Results.Scale == Cfg.Atlas.Scale, ...
            'Inconsistent archived atlas scale.');
    end

    if isfield(Results,'ActualSpectralFractions')

        ArchivedFractions = double( ...
            Results.ActualSpectralFractions(:));

        assert(isequal(size(ArchivedFractions), ...
            size(ActualFractions)), ...
            'Incorrect actual spectral fraction dimensions.');

        assert(all(abs(ArchivedFractions- ...
            ActualFractions) <= 1e-12), ...
            'Inconsistent actual spectral fractions.');
    end

    TargetFractions = [];

    if isfield(Results,'TargetSpectralFractions')

        validateattributes( ...
            Results.TargetSpectralFractions, ...
            {'numeric'}, ...
            {'real','finite','vector','positive','<=',1});

        TargetFractions = double( ...
            Results.TargetSpectralFractions(:));

        assert(numel(TargetFractions) == NumCutoffs, ...
            'Incorrect target spectral fraction dimensions.');

        assert(all(diff(TargetFractions) > 0), ...
            'Target spectral fractions must increase.');
    end
    
    
    
    %% 7. Prediction array dimensions

    ExpectedDimensions = [ ...
        NumCutoffs,NumSplits,NumFactors, ...
        NumSessions,NumDirections];

    ResultFields = {'R2','R2_Cova','LambdaOpt'};

    NumConfigurations = size(Results.R2_Cova,6);

    assert(NumConfigurations >= 1, ...
        'No prediction configurations are available.');

    for f = 1:numel(ResultFields)

        Field = ResultFields{f};

        Values = Results.(Field);

        validateattributes(Values, ...
            {'single','double'}, ...
            {'real','nonempty'});

        assert(ndims(Values) <= 6, ...
            'Unexpected prediction dimensions: %s.',Field);

        ActualDimensions = [ ...
            size(Values,1),size(Values,2), ...
            size(Values,3),size(Values,4), ...
            size(Values,5),size(Values,6)];

        assert(isequal(ActualDimensions, ...
            [ExpectedDimensions,NumConfigurations]), ...
            'Incorrect prediction dimensions: %s.',Field);

        assert(~any(isinf(Values(:))), ...
            'Infinite prediction values: %s.',Field);
    end
    
    
    
    %% 8. Completion status

    assert(islogical(Results.Completed), ...
        'Completion status must be logical.');

    % Layer 3 tracks completion by cutoff and split.
    % Other layers track completion by cutoff.

    if isfield(Results,'BasisType')

        ExpectedCompletionDimensions = ...
            [NumCutoffs,NumSplits];

    else

        ExpectedCompletionDimensions = ...
            [NumCutoffs,1];
    end

    assert(isequal(size(Results.Completed), ...
        ExpectedCompletionDimensions), ...
        'Incorrect completion status dimensions.');

    assert(all(Results.Completed(:)), ...
        'Prediction archive is incomplete.');



    %% 9. Prediction partition integrity

    Splits = PredOpts.Splits;

    SplitFields = {'tt','leftout','train','test'};

    RequireFields(Splits,SplitFields,'PredOpts.Splits');

    for f = 1:numel(SplitFields)

        Field = SplitFields{f};

        assert(iscell(Splits.(Field)) && ...
            isvector(Splits.(Field)) && ...
            numel(Splits.(Field)) == NumSplits, ...
            'Invalid outer partition structure: %s.',Field);
    end

    NumTrain = zeros(NumSplits,1);

    NumTest = zeros(NumSplits,1);

    AllSubjects = (1:NumSubjects)';

    for m = 1:NumSplits


        %% 9.1. Outer partition

        OuterTrain = ValidateIndices( ...
            Splits.tt{m},NumSubjects);

        OuterTest = ValidateIndices( ...
            Splits.leftout{m},NumSubjects);

        assert(isempty(intersect(OuterTrain,OuterTest)), ...
            'Participant overlap in outer split %d.',m);

        assert(isequal(sort([OuterTrain;OuterTest]), ...
            AllSubjects), ...
            'Incomplete participant coverage in split %d.',m);

        assert(~any( ...
            FamilyKernel(OuterTrain,OuterTest) ~= 0, ...
            'all'), ...
            'Family leakage in outer split %d.',m);

        NumTrain(m) = numel(OuterTrain);

        NumTest(m) = numel(OuterTest);


        %% 9.2. Inner partition structure

        InnerTrain = Splits.train{m};

        InnerTest = Splits.test{m};

        assert(iscell(InnerTrain) && ...
            isvector(InnerTrain) && ...
            numel(InnerTrain) == NumInnerFolds, ...
            'Invalid inner training folds in split %d.',m);

        assert(iscell(InnerTest) && ...
            isvector(InnerTest) && ...
            numel(InnerTest) == NumInnerFolds, ...
            'Invalid inner validation folds in split %d.',m);

        ValidationCount = zeros(NumSubjects,1);


        %% 9.3. Inner fold integrity

        for n = 1:NumInnerFolds

            Train = ValidateIndices( ...
                InnerTrain{n},NumSubjects);

            Test = ValidateIndices( ...
                InnerTest{n},NumSubjects);

            assert(isempty(intersect(Train,Test)), ...
                ['Participant overlap in outer split %d, ' ...
                 'inner fold %d.'],m,n);

            assert(isequal(sort([Train;Test]), ...
                sort(OuterTrain)), ...
                ['Incorrect participant coverage in outer ' ...
                 'split %d, inner fold %d.'],m,n);

            assert(~any( ...
                FamilyKernel(Train,Test) ~= 0,'all'), ...
                ['Family leakage in outer split %d, ' ...
                 'inner fold %d.'],m,n);

            ValidationCount(Test) = ...
                ValidationCount(Test)+1;
        end


        %% 9.4. Inner validation coverage

        assert(all(ValidationCount(OuterTrain) == 1), ...
            'Incorrect inner validation coverage in split %d.',m);

        assert(all(ValidationCount(OuterTest) == 0), ...
            'Outer test participants used in inner split %d.',m);
    end
    
    
    
    %% 10. Archive summary

    Archive = struct();

    Archive.Scale = Cfg.Atlas.Scale;

    Archive.IsCortexOnly = Cfg.Atlas.IsCortexOnly;

    Archive.NumRegions = NumRegions;

    Archive.RegionIndices = RegionIndices;

    Archive.NumCutoffs = NumCutoffs;

    Archive.KValues = KValues;

    Archive.ActualSpectralFractions = ActualFractions;

    Archive.TargetSpectralFractions = TargetFractions;

    Archive.NumConfigurations = NumConfigurations;

    Archive.ResultDimensions = ...
        [ExpectedDimensions,NumConfigurations];

    Archive.PredictionPrecision = ...
        class(Results.R2_Cova);

    Archive.NumNonfiniteR2 = ...
        nnz(~isfinite(Results.R2));

    Archive.NumNonfiniteR2_Cova = ...
        nnz(~isfinite(Results.R2_Cova));

    Archive.NumNonfiniteLambdaOpt = ...
        nnz(~isfinite(Results.LambdaOpt));
end
    
    
    
function RequireFields(Input,Fields,Description)
% Verify that a scalar structure contains all
% required fields.

    assert(isstruct(Input) && isscalar(Input), ...
        '%s must be a scalar structure.',Description);

    for f = 1:numel(Fields)

        assert(isfield(Input,Fields{f}), ...
            'Missing field: %s.%s.', ...
            Description,Fields{f});
    end
end
    
    
    
function Indices = ValidateIndices(Input,NumSubjects)
% Validate numeric participant positions in an
% archived prediction partition.
    
    validateattributes(Input,{'numeric'}, ...
        {'real','finite','integer', ...
         'positive','vector','nonempty'});

    Indices = double(Input(:));

    assert(all(Indices <= NumSubjects), ...
        'Partition index exceeds the participant count.');

    assert(numel(unique(Indices)) == numel(Indices), ...
        'Partition contains duplicate participant indices.');
end