function [PredSplits] = GSPTB_CreateBehavioralPredictionSplits(Opts)
% GSPTB_CreateBehavioralPredictionSplits - Generate family-aware cross-fitting folds.
%
% Syntax:
%   PredSplits = GSPTB_CreateBehavioralPredictionSplits(Opts)
%
% Description:
%   Generates mutually exclusive, approximately balanced folds
%   for cross-fitted generation of population-derived features.
%
%   Family groups are identified as connected components of the
%   supplied family kernel. Groups are ordered by decreasing
%   size, with randomized ordering among groups of equal size,
%   and progressively assigned to the currently smallest fold.
%
%   When several folds have the same minimum size, one of them
%   is selected randomly.
%
%   Each participant belongs to exactly one test fold and to
%   the training sets of all remaining folds. This allows
%   population-derived representations to be constructed from
%   training participants and subsequently applied to held-out
%   participants.
%
% Inputs:
%   Opts - Structure containing:
%
%       FamilyKernel - N-by-N symmetric binary family kernel.
%
%       NumFolds     - Number of cross-fitting folds.
%
% Outputs:
%   PredSplits - Structure containing:
%
%       Fold         - Structure array with one entry per fold,
%                      containing the following fields:
%
%           Test     - Column vector of test participant indices.
%
%           Train    - Column vector of training participant indices.
%
%           NumTest  - Realized number of test participants.
%
%           NumTrain - Realized number of training participants.
%
%       NumFolds     - Number of cross-fitting folds.
%
%       FoldID       - N-by-1 vector indicating the test fold
%                      assigned to each participant.
%
%       FoldSize     - 1-by-NumFolds vector containing the number
%                      of test participants in each fold.
%
%       NumSubjects  - Total number of participants.
%
%       NumFamilies  - Number of independent family groups.
%
% Notes:
%   - Returned indices refer to the complete supplied cohort.
%   - Complete family groups remain together in all folds.
%   - Every participant belongs to exactly one test fold.
%   - Fold sizes may differ because families are indivisible.
%   - Ties between equally sized family groups are resolved
%     through random permutation before sorting.
%   - Ties between equally populated folds are resolved randomly.
%   - Reproducibility depends on the externally controlled
%     random number generator state.
%   - An identity family kernel can be supplied when no
%     familial constraints are required.
%   - Training sets overlap across folds, but test sets are
%     mutually exclusive.
%   - The function displays the realized training and test
%     sample sizes in the command window.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.



    %% 1. Input validation and initialization

    NumSubjects = size(Opts.FamilyKernel,1);

    NumFolds = Opts.NumFolds;

    validateattributes(Opts.FamilyKernel, ...
        {'numeric','logical'}, ...
        {'2d','real','finite','nonempty', ...
         'size',[NumSubjects,NumSubjects]});

    assert(isequal(Opts.FamilyKernel,Opts.FamilyKernel.'), ...
        'The family kernel must be symmetric.');

    assert(all(Opts.FamilyKernel(:) == 0 | ...
               Opts.FamilyKernel(:) == 1), ...
        'The family kernel must be binary.');

    validateattributes(NumFolds,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',2});

    assert(NumFolds <= NumSubjects, ...
        'The number of folds cannot exceed the number of subjects.');



    %% 2. Identification of complete family groups

    % Connected components account for direct and transitive
    % familial relationships.
    G = graph(Opts.FamilyKernel);

    FamilyIndices = conncomp(G);

    Families = unique(FamilyIndices);

    NumFamilies = numel(Families);

    % Every test fold must contain at least one family.
    assert(NumFolds <= NumFamilies, ...
        ['The number of folds cannot exceed the number ' ...
         'of independent family groups.']);



    %% 3. Ordering of family groups

    % Determine the number of participants in each family.
    FamilySizes = zeros(NumFamilies,1);

    for f = 1:NumFamilies

        FamilySizes(f) = sum(FamilyIndices == Families(f));

    end

    % Randomize family ordering before sorting, so that
    % equally sized families are ordered randomly.
    Permutation = randperm(NumFamilies);

    Families = Families(Permutation);

    FamilySizes = FamilySizes(Permutation);

    % Order families by decreasing size to improve fold balance.
    [~,Order] = sort(FamilySizes,'descend');

    Families = Families(Order);



    %% 4. Allocation of complete families to folds

    % Number of participants currently assigned to each fold.
    FoldSize = zeros(1,NumFolds);

    % Fold membership of each participant.
    FoldID = zeros(NumSubjects,1);

    for f = 1:NumFamilies

        % Identify all participants belonging to the current family.
        FamilyMembers = find(FamilyIndices == Families(f));

        % Identify all folds with the smallest current size.
        MinFoldSize = min(FoldSize);

        CandidateFolds = find(FoldSize == MinFoldSize);

        % Randomly select one of the smallest folds.
        % Preserve the random draw even when only one candidate
        % is available, to maintain the original RNG procedure.
        k = CandidateFolds(randi(numel(CandidateFolds)));

        % Assign the complete family to the selected fold.
        FoldID(FamilyMembers) = k;

        % Update the number of participants in the fold.
        FoldSize(k) = FoldSize(k) + numel(FamilyMembers);
    end



    %% 5. Construction of training and test indices

    % Preallocate the fold structure while preserving the
    % original field names and ordering.
    PredSplits.Fold = repmat(struct( ...
        'Test',[], ...
        'Train',[], ...
        'NumTest',[], ...
        'NumTrain',[]),1,NumFolds);

    for k = 1:NumFolds

        % Participants assigned to this fold form the test set.
        PredSplits.Fold(k).Test = find(FoldID == k);

        % All remaining participants form the training set.
        PredSplits.Fold(k).Train = find(FoldID ~= k);

        % Store realized partition sizes.
        PredSplits.Fold(k).NumTest = ...
            numel(PredSplits.Fold(k).Test);

        PredSplits.Fold(k).NumTrain = ...
            numel(PredSplits.Fold(k).Train);
    end



    %% 6. Storage of partition metadata

    PredSplits.NumFolds = NumFolds;

    PredSplits.FoldID = FoldID;

    PredSplits.FoldSize = FoldSize;

    PredSplits.NumSubjects = NumSubjects;

    PredSplits.NumFamilies = NumFamilies;



    %% 7. Partition integrity checks

    % Collect the test indices across all folds.
    AllTest = zeros(NumSubjects,1);

    Offset = 0;

    for k = 1:NumFolds

        NumTest = PredSplits.Fold(k).NumTest;

        AllTest(Offset + (1:NumTest)) = ...
            PredSplits.Fold(k).Test;

        Offset = Offset + NumTest;
    end

    % Every participant must appear in a test fold.
    assert(Offset == NumSubjects, ...
        'Not every subject was assigned to exactly one test fold.');

    % No participant may appear in more than one test fold.
    assert(numel(unique(AllTest)) == NumSubjects, ...
        'At least one subject appears in more than one test fold.');

    % Test folds must collectively reproduce the complete cohort.
    assert(isequal(sort(AllTest),(1:NumSubjects)'), ...
        'Test folds do not reproduce the complete subject population.');

    % Verify that complete family groups remain together.
    for f = 1:NumFamilies

        FamilyMembers = find(FamilyIndices == Families(f));

        assert(numel(unique(FoldID(FamilyMembers))) == 1, ...
            'At least one family was split across folds.');
    end



    %% 8. Display of realized partition sizes

    fprintf('Prediction cross-fitting fold sizes:\n');

    for k = 1:NumFolds

        fprintf('Fold %d: %d train / %d test\n', ...
            k, ...
            PredSplits.Fold(k).NumTrain, ...
            PredSplits.Fold(k).NumTest);
    end
end
