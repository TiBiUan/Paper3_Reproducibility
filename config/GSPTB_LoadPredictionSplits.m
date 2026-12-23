function [PredSplits,SplitInfo] = ...
    GSPTB_LoadPredictionSplits(Cfg,Data,Root)
% GSPTB_LoadPredictionSplits - Load and verify the archived
% behavioral prediction partitions used in Paper 3.
%
% Syntax:
%   [PredSplits,SplitInfo] = ...
%       GSPTB_LoadPredictionSplits(Cfg,Data,Root)
%
% Description:
%   Loads the original nested cross-validation partitions
%   and their associated metadata from the Paper 3 input
%   directory.
%
%   Compatibility with the current participant selection,
%   participant ordering, family structure and prediction
%   configuration is verified before returning the
%   archived partitions.
%
%   The integrity of the outer and inner partitions is
%   additionally assessed, including participant coverage,
%   partition disjointness, family separation and inner
%   validation fold coverage.
%
% Inputs:
%   Cfg  - Paper 3 configuration structure initialized
%          using GSPTB_Paper3Config.
%
%   Data - Data structure returned by GSPTB_LoadPaper3Data.
%          Required fields:
%              SubjectIndices
%              NumSubjects
%              FamilyKernel
%
%   Root - Path to the Paper 3 Inputs directory.
%
% Outputs:
%   PredSplits - Original nested cross-validation structure
%                containing the following fields:
%
%                leftout:
%                    Outer test participant indices.
%
%                tt:
%                    Outer training participant indices.
%
%                test:
%                    Inner validation participant indices.
%
%                train:
%                    Inner training participant indices.
%
%                All indices refer to positions within the
%                complete ordered participant cohort.
%
%   SplitInfo  - Original metadata structure documenting
%                participant ordering, family structure
%                and partition generation parameters.
%
% Notes:
%   - The archived partitions are returned unchanged.
%   - Participant identity and ordering must match exactly.
%   - The family kernel must match exactly.
%   - Random seed and generator checks are performed for
%     provenance consistency.
%   - No new partitions are generated.
%   - No participant index remapping is performed.
%   - The random number generator state is not modified.
%   - The archived partitions cannot be directly reused
%     with a reduced or reordered participant cohort.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.
%
% See also:
%   GSPTB_Paper3Config
%   GSPTB_LoadPaper3Data
%   GSPTB_CreateBehavioralPredictionSplits
%   GSPTB_CreateInnerPredictionSplits



    %% 1. Load archived prediction partitions

    File = fullfile(Root,'Paper3_PredictionSplits.mat');

    assert(isfile(File), ...
        'Prediction partition file not found: %s',File);

    Loaded = load(File,'PredSplits','SplitInfo');

    assert(isfield(Loaded,'PredSplits') && ...
        isfield(Loaded,'SplitInfo'), ...
        'Missing prediction partitions or metadata.');

    PredSplits = Loaded.PredSplits;

    SplitInfo = Loaded.SplitInfo;

    assert(isstruct(PredSplits) && isscalar(PredSplits), ...
        'PredSplits must be a scalar structure.');

    assert(isstruct(SplitInfo) && isscalar(SplitInfo), ...
        'SplitInfo must be a scalar structure.');



    %% 2. Verify required fields

    RequiredSplitFields = {'leftout','tt','test','train'};

    assert(all(isfield(PredSplits,RequiredSplitFields)), ...
        'Missing required prediction partition fields.');

    RequiredInfoFields = {'SubjectIndices','FamilyKernel', ...
        'NumOuterSplits','NumInnerFolds','LeftOutFraction', ...
        'RandomSeed','RandomGenerator'};

    assert(all(isfield(SplitInfo,RequiredInfoFields)), ...
        'Missing required prediction partition metadata.');



    %% 3. Verify dataset compatibility

    S = Data.NumSubjects;

    % Participant identities and ordering must be preserved.
    assert(isequal(SplitInfo.SubjectIndices(:), ...
        Data.SubjectIndices(:)), ...
        'Archived prediction partition participant mismatch.');

    assert(numel(SplitInfo.SubjectIndices) == S, ...
        'Archived prediction partition participant count mismatch.');

    % Family relationships must match the current dataset.
    assert(isequal(SplitInfo.FamilyKernel,Data.FamilyKernel), ...
        'Archived prediction partition family kernel mismatch.');

    assert(isequal(size(Data.FamilyKernel),[S,S]), ...
        'Invalid family kernel dimensions.');



    %% 4. Verify prediction configuration compatibility

    NumOuter = Cfg.Prediction.NumOuterSplits;

    NumInner = Cfg.Prediction.NumInnerFolds;

    assert(isequal(SplitInfo.NumOuterSplits,NumOuter), ...
        'Archived number of outer splits mismatch.');

    assert(isequal(SplitInfo.NumInnerFolds,NumInner), ...
        'Archived number of inner folds mismatch.');

    assert(isequal(SplitInfo.LeftOutFraction, ...
        Cfg.Prediction.LeftOutFraction), ...
        'Archived left-out fraction mismatch.');

    assert(isequal(SplitInfo.RandomSeed, ...
        Cfg.Prediction.RandomSeed), ...
        'Archived random seed mismatch.');

    assert(strcmp(SplitInfo.RandomGenerator,'twister'), ...
        'Archived random generator mismatch.');



    %% 5. Verify partition structure

    for f = 1:numel(RequiredSplitFields)

        Field = RequiredSplitFields{f};

        assert(iscell(PredSplits.(Field)) && ...
            isvector(PredSplits.(Field)) && ...
            numel(PredSplits.(Field)) == NumOuter, ...
            'Invalid outer partition structure: %s.',Field);
    end

    % Complete participant index set.
    AllSubjects = 1:S;

    % Nonzero family kernel entries identify related
    % participants, including self-relationships.
    FamilyKernel = Data.FamilyKernel;



    %% 6. Verify outer and inner partition integrity

    for no = 1:NumOuter


        %% 6.1. Outer training and test partitions

        OuterTrain = PredSplits.tt{no};

        OuterTest = PredSplits.leftout{no};

        ValidateIndices(OuterTrain,S);

        ValidateIndices(OuterTest,S);

        % Outer partitions must be disjoint and jointly
        % cover the complete participant cohort.
        assert(isempty(intersect(OuterTrain,OuterTest)), ...
            'Participant overlap in outer split %d.',no);

        assert(isequal(sort([OuterTrain(:);OuterTest(:)])', ...
            AllSubjects), ...
            'Incomplete participant coverage in outer split %d.',no);

        % Related participants must not be assigned to
        % opposite sides of the outer partition.
        assert(~any(FamilyKernel(OuterTrain,OuterTest) ~= 0, ...
            'all'), ...
            'Family leakage in outer split %d.',no);


        %% 6.2. Inner partition structure

        InnerTrain = PredSplits.train{no};

        InnerTest = PredSplits.test{no};

        assert(iscell(InnerTrain) && isvector(InnerTrain) && ...
            numel(InnerTrain) == NumInner, ...
            'Invalid inner training structure in split %d.',no);

        assert(iscell(InnerTest) && isvector(InnerTest) && ...
            numel(InnerTest) == NumInner, ...
            'Invalid inner validation structure in split %d.',no);

        % Count how often each participant appears in
        % the inner validation folds.
        ValidationCount = zeros(S,1);


        %% 6.3. Individual inner folds

        for ni = 1:NumInner

            Train = InnerTrain{ni};

            Test = InnerTest{ni};

            ValidateIndices(Train,S);

            ValidateIndices(Test,S);

            % Inner training and validation partitions
            % must not contain overlapping participants.
            assert(isempty(intersect(Train,Test)), ...
                ['Participant overlap in outer split %d, ' ...
                 'inner fold %d.'],no,ni);

            % Each inner fold must partition exactly the
            % corresponding outer training participant set.
            assert(isequal(sort([Train(:);Test(:)]), ...
                sort(OuterTrain(:))), ...
                ['Invalid participant coverage in outer ' ...
                 'split %d, inner fold %d.'],no,ni);

            % Family separation must also be preserved
            % within the inner cross-validation procedure.
            assert(~any(FamilyKernel(Train,Test) ~= 0,'all'), ...
                ['Family leakage in outer split %d, ' ...
                 'inner fold %d.'],no,ni);

            % Record inner validation membership.
            ValidationCount(Test) = ValidationCount(Test)+1;
        end


        %% 6.4. Complete inner validation coverage

        % Every outer training participant must appear
        % exactly once across the inner validation folds.
        assert(all(ValidationCount(OuterTrain) == 1), ...
            'Invalid inner validation coverage in split %d.',no);

        % Outer test participants must never appear in
        % the inner validation folds.
        assert(all(ValidationCount(OuterTest) == 0), ...
            'Outer test leakage into inner folds in split %d.',no);
    end
end



function ValidateIndices(Indices,S)
% ValidateIndices - Verify participant partition indices.
%
% Inputs:
%   Indices - Vector of participant indices.
%
%   S       - Number of participants in the complete
%             ordered cohort.
%
% Notes:
%   Participant indices must be finite, positive integers,
%   unique within the partition and bounded by S.

    validateattributes(Indices,{'numeric'}, ...
        {'vector','nonempty','real','finite', ...
         'integer','positive','<=',S}, ...
        mfilename,'Indices');

    assert(numel(unique(Indices)) == numel(Indices), ...
        'Duplicate participant indices within a partition.');
end