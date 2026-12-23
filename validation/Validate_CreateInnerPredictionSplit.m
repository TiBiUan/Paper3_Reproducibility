%% Test 1. Fold completeness and family integrity.

ParentsTest = [
    1,2;
    3,4;
    1,4;
    5,6;
    5,6;
    7,8;
    9,10;
    11,12
];

KTest = GSPTB_IsSameFamily(ParentsTest);

PredOpts.NumInnerFolds = 3;

NumSubjects = size(KTest,1);

for Seed = 1:100

    rng(Seed,'twister');

    InnerSplits = GSPTB_CreateInnerPredictionSplits( ...
        KTest,PredOpts);

    AllValidation = [];

    for k = 1:PredOpts.NumInnerFolds

        Train = InnerSplits.idx_train{k};
        Test = InnerSplits.idx_test{k};

        % Both partitions must be nonempty.
        assert(~isempty(Train));
        assert(~isempty(Test));

        % No participant overlap.
        assert(isempty(intersect(Train,Test)));

        % Complete participant assignment.
        assert(isequal(sort([Train,Test]),1:NumSubjects));

        % No direct familial relationships across partitions.
        assert(nnz(KTest(Train,Test)) == 0);

        % Collect validation indices.
        AllValidation = [AllValidation,Test];
    end

    % Every participant must be validated exactly once.
    assert(isequal(sort(AllValidation),1:NumSubjects));
end

disp('Test 1 passed: completeness and family integrity.');



%% Test 2. Unconstrained fold balancing.

NumSubjects = 100;

KTest = eye(NumSubjects);

PredOpts.NumInnerFolds = 3;

for Seed = 1:100

    rng(Seed,'twister');

    InnerSplits = GSPTB_CreateInnerPredictionSplits( ...
        KTest,PredOpts);

    FoldSizes = cellfun(@numel,InnerSplits.idx_test);

    assert(isequal(sort(FoldSizes),[33,33,34]));

    assert(isequal(sort([InnerSplits.idx_test{:}]), ...
        1:NumSubjects));
end

disp('Test 2 passed: unconstrained fold balancing.');



%% Test 3. Reproducibility under identical seeds.

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

K = GSPTB_IsSameFamily(Loaded.Parents);

PredOpts.NumInnerFolds = 3;

rng(12345,'twister');

[Train,Test] = GSPTB_CreateSplit(700,175,K);

KTrain = K(Train,Train);

rng(54321,'twister');

InnerSplitsA = GSPTB_CreateInnerPredictionSplits( ...
    KTrain,PredOpts);

StateA = rng;

rng(54321,'twister');

InnerSplitsB = GSPTB_CreateInnerPredictionSplits( ...
    KTrain,PredOpts);

StateB = rng;

assert(isequal(InnerSplitsA,InnerSplitsB));
assert(isequal(StateA,StateB));

disp('Test 3 passed: random seed reproducibility.');



%% Test 4. Exact equivalence with the original implementation.

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

K = GSPTB_IsSameFamily(Loaded.Parents);

PredOpts.NumInnerFolds = 3;

NumSeeds = 100;

AllFoldSizes = zeros(NumSeeds,PredOpts.NumInnerFolds);

for Seed = 1:NumSeeds

    % Generate an outer training set.
    rng(Seed,'twister');

    [Train,Test] = GSPTB_CreateSplit(700,175,K);

    KTrain = K(Train,Train);

    % Retain the RNG state following outer partitioning.
    StateInitial = rng;

    % Original inner partitioning.
    InnerSplitsOld = CreateInnerPredictionSplits_Original( ...
        KTrain,PredOpts);

    StateOld = rng;

    % Revised inner partitioning.
    rng(StateInitial);

    InnerSplitsNew = GSPTB_CreateInnerPredictionSplits( ...
        KTrain,PredOpts);

    StateNew = rng;

    % Exact output and RNG state equivalence.
    assert(isequal(InnerSplitsOld,InnerSplitsNew));
    assert(isequal(StateOld,StateNew));

    % Record realized fold sizes.
    AllFoldSizes(Seed,:) = ...
        cellfun(@numel,InnerSplitsNew.idx_test);

    % Verify local and global participant assignments.
    for k = 1:PredOpts.NumInnerFolds

        InnerTrain = Train(InnerSplitsNew.idx_train{k});
        InnerTest = Train(InnerSplitsNew.idx_test{k});

        assert(isempty(intersect(InnerTrain,InnerTest)));
        assert(isempty(intersect(InnerTrain,Test)));
        assert(isempty(intersect(InnerTest,Test)));

        assert(isequal(sort([InnerTrain,InnerTest]),Train));

        assert(nnz(K(InnerTrain,InnerTest)) == 0);
    end

    assert(isequal(sort([InnerSplitsNew.idx_test{:}]), ...
        1:numel(Train)));
end

disp('Test 4 passed: exact equivalence across 100 outer splits.');

fprintf('\nMinimum inner validation size: %d\n', ...
    min(AllFoldSizes(:)));

fprintf('Maximum inner validation size: %d\n', ...
    max(AllFoldSizes(:)));

fprintf('Mean inner validation size: %.3f\n', ...
    mean(AllFoldSizes(:)));

FoldImbalance = max(AllFoldSizes,[],2) - ...
                min(AllFoldSizes,[],2);

fprintf('Maximum within-split fold imbalance: %d\n', ...
    max(FoldImbalance));

fprintf('Mean within-split fold imbalance: %.3f\n', ...
    mean(FoldImbalance));

[UniqueSizes,~,SizeIndices] = unique(AllFoldSizes(:));

SizeCounts = accumarray(SizeIndices,1);

disp(table(UniqueSizes,SizeCounts, ...
    'VariableNames',{'ValidationSize','Occurrences'}));



%% Test 5. Detection of impossible fold configurations.

% Six participants belonging to only two independent families.
ParentsTest = [
    1,2;
    1,2;
    1,2;
    3,4;
    3,4;
    3,4
];

KTest = GSPTB_IsSameFamily(ParentsTest);

PredOpts.NumInnerFolds = 3;

ErrorDetected = false;

try

    GSPTB_CreateInnerPredictionSplits(KTest,PredOpts);

catch ME

    ErrorDetected = contains(ME.message, ...
        'number of independent family groups');
end

assert(ErrorDetected);

disp('Test 5 passed: impossible fold configuration detected.');



%% Needed for Test 4.

function [InnerSplits] = CreateInnerPredictionSplits_Original(FamilyKernel_Train,PredOpts)

    % We consider the specific set of subjects in the current
    % train/test fold
    G = graph(FamilyKernel_Train);

    % family has size 1 x n_tt_actual, it has one index per family and
    % tags each subject
    family = conncomp(G);

    % Number of families
    families = unique(family);
    F = numel(families);

    % Number of subjects in each family
    FamSize = zeros(F,1);
    
    for f = 1:F
        FamSize(f) = sum(family == families(f));
    end

    % Randomizes within equal/similar sizes, and places larger families first
    % order has size F x 1
    randomTieBreaker = rand(F,1);
    [~,order] = sortrows([-FamSize,randomTieBreaker],[1 2]);

    % We will gradually add families to the smallest current fold, 
    % until all families are assigned. This ensures similarly-sized
    % folds
    FoldSize = zeros(PredOpts.NumInnerFolds,1);
    FamilyFold = zeros(F,1);

    % We go through each family sequentially...
    for fam = 1:F

        % Samples the index of the family at hand
        f = order(fam);
    
        % Puts this family into the currently smallest fold
        [~,k] = min(FoldSize);
        FamilyFold(f) = k;
        FoldSize(k) = FoldSize(k) + FamSize(f);
    end

    % Extracts subject-wise indices linked to the family partitioning
    for k = 1:PredOpts.NumInnerFolds
        isTestFamily = (FamilyFold == k);
        idx_testfams = families(isTestFamily);
        
        idx_test_subspace{k} = find(ismember(family,idx_testfams));
        idx_train_subspace{k} = find(~ismember(family,idx_testfams));

        InnerSplits.idx_test{k} = idx_test_subspace{k};
        InnerSplits.idx_train{k} = idx_train_subspace{k};
    end
end

