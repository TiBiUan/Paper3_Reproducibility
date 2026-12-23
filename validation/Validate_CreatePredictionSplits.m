%% Test 1. Complete nested partition integrity.

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

K = GSPTB_IsSameFamily(Loaded.Parents);

NumSubjects = size(K,1);

PredOpts = struct();

PredOpts.FamilyKernel = K;
PredOpts.LeftOutFraction = 0.2;
PredOpts.NumOuterSplits = 100;
PredOpts.NumInnerFolds = 3;

rng(1,'twister');

PredSplits = GSPTB_CreatePredictionSplits(PredOpts);

% Verify the number of outer splits.
assert(numel(PredSplits.tt) == PredOpts.NumOuterSplits);
assert(numel(PredSplits.leftout) == PredOpts.NumOuterSplits);
assert(numel(PredSplits.train) == PredOpts.NumOuterSplits);
assert(numel(PredSplits.test) == PredOpts.NumOuterSplits);

for no = 1:PredOpts.NumOuterSplits

    OuterTrain = PredSplits.tt{no};
    OuterTest = PredSplits.leftout{no};

    % Both outer partitions must be nonempty.
    assert(~isempty(OuterTrain));
    assert(~isempty(OuterTest));

    % Outer partitions must be disjoint and complete.
    assert(isempty(intersect(OuterTrain,OuterTest)));

    assert(isequal(sort([OuterTrain,OuterTest]), ...
        1:NumSubjects));

    % No familial relationships across outer partitions.
    assert(nnz(K(OuterTrain,OuterTest)) == 0);

    % Verify the number of inner folds.
    assert(numel(PredSplits.train{no}) == ...
        PredOpts.NumInnerFolds);

    assert(numel(PredSplits.test{no}) == ...
        PredOpts.NumInnerFolds);

    AllValidation = [];

    for k = 1:PredOpts.NumInnerFolds

        InnerTrain = PredSplits.train{no}{k};
        InnerTest = PredSplits.test{no}{k};

        % Both inner partitions must be nonempty.
        assert(~isempty(InnerTrain));
        assert(~isempty(InnerTest));

        % Inner partitions must be disjoint.
        assert(isempty(intersect(InnerTrain,InnerTest)));

        % Inner partitions must cover the outer training set.
        assert(isequal(sort([InnerTrain,InnerTest]), ...
            sort(OuterTrain)));

        % Outer test participants must remain excluded.
        assert(isempty(intersect(InnerTrain,OuterTest)));
        assert(isempty(intersect(InnerTest,OuterTest)));

        % No familial relationships across inner partitions.
        assert(nnz(K(InnerTrain,InnerTest)) == 0);

        AllValidation = [AllValidation,InnerTest];
    end

    % Every outer training participant must be validated once.
    assert(isequal(sort(AllValidation),sort(OuterTrain)));
end

disp('Test 1 passed: complete nested partition integrity.');



%% Test 2. Nested partitioning without family constraints.

PredOptsTest = struct();

PredOptsTest.FamilyKernel = eye(100);
PredOptsTest.LeftOutFraction = 0.2;
PredOptsTest.NumOuterSplits = 20;
PredOptsTest.NumInnerFolds = 3;

rng(2,'twister');

PredSplitsTest = ...
    GSPTB_CreatePredictionSplits(PredOptsTest);

for no = 1:PredOptsTest.NumOuterSplits

    OuterTrain = PredSplitsTest.tt{no};
    OuterTest = PredSplitsTest.leftout{no};

    assert(numel(OuterTrain) == 80);
    assert(numel(OuterTest) == 20);

    assert(isempty(intersect(OuterTrain,OuterTest)));

    assert(isequal(sort([OuterTrain,OuterTest]),1:100));

    FoldSizes = cellfun(@numel,PredSplitsTest.test{no});

    assert(isequal(sort(FoldSizes),[26,27,27]));

    for k = 1:PredOptsTest.NumInnerFolds

        InnerTrain = PredSplitsTest.train{no}{k};
        InnerTest = PredSplitsTest.test{no}{k};

        assert(isempty(intersect(InnerTrain,InnerTest)));

        assert(isequal(sort([InnerTrain,InnerTest]), ...
            sort(OuterTrain)));
    end

    assert(isequal(sort([PredSplitsTest.test{no}{:}]), ...
        sort(OuterTrain)));
end

disp('Test 2 passed: unconstrained nested partitioning.');



%% Test 3. Reproducibility under identical seeds.

rng(12345,'twister');

PredSplitsA = GSPTB_CreatePredictionSplits(PredOpts);

StateA = rng;

rng(12345,'twister');

PredSplitsB = GSPTB_CreatePredictionSplits(PredOpts);

StateB = rng;

assert(isequal(PredSplitsA,PredSplitsB));
assert(isequal(StateA,StateB));

disp('Test 3 passed: random seed reproducibility.');



%% Test 4. Exact equivalence with the original implementation

NumSeeds = 5;

for Seed = 1:NumSeeds

    % Original implementation.
    rng(Seed,'twister');

    PredSplitsOld = CreatePredictionSplits_Original(PredOpts);

    StateOld = rng;

    % Revised implementation.
    rng(Seed,'twister');

    PredSplitsNew = GSPTB_CreatePredictionSplits(PredOpts);

    StateNew = rng;

    % Verify exact equivalence of all output fields.
    assert(isequal(PredSplitsOld,PredSplitsNew));

    % Verify identical final random number generator states.
    assert(isequal(StateOld,StateNew));

    fprintf('Exact equivalence confirmed for seed %d.\n',Seed);
end

disp('Test 4 passed: exact equivalence with original implementation.');



%% Test 5. Detection of invalid partition configurations.

PredOptsInvalid = struct();

% All participants belong to the same family.
PredOptsInvalid.FamilyKernel = ones(10);

PredOptsInvalid.LeftOutFraction = 0.2;
PredOptsInvalid.NumOuterSplits = 1;
PredOptsInvalid.NumInnerFolds = 3;

ErrorDetected = false;

try

    GSPTB_CreatePredictionSplits(PredOptsInvalid);

catch ME

    ErrorDetected = contains(ME.message, ...
        'realized outer held-out test set is empty');
end

assert(ErrorDetected);

disp('Test 5 passed: empty outer test set detected.');





%% Needed for Test 4.

function [PredSplits] = CreatePredictionSplits_Original(PredOpts)

    % Number of subjects
    S = size(PredOpts.FamilyKernel,1);
    
    % How many subjects in each side of the outer split
    n_leftout = floor(PredOpts.LeftOutFraction*S);
    n_tt = S - n_leftout;

    % Splitting for each outer fold
    for no = 1:PredOpts.NumOuterSplits
    
        % Splitting (outer loop)
        [idx_tt{no},idx_leftout{no}] = GSPTB_CreateSplit(n_tt,n_leftout,PredOpts.FamilyKernel);
        
        % Samples the Family relationships
        K_Family_tt = PredOpts.FamilyKernel(idx_tt{no},idx_tt{no});
        
        % We consider the specific set of subjects in the current
        % train/test fold
        G = graph(K_Family_tt);
        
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
            
            idx_test{no}{k} = find(ismember(family,idx_testfams));
            idx_test_fullsubj{no}{k} = idx_tt{no}(idx_test{no}{k});

            idx_train{no}{k} = find(~ismember(family,idx_testfams));
            idx_train_fullsubj{no}{k} = idx_tt{no}(idx_train{no}{k});
        end  
    end

    % Summarizes the splitting information to return
    PredSplits.leftout = idx_leftout;
    PredSplits.tt = idx_tt;
    PredSplits.test = idx_test_fullsubj;
    PredSplits.train = idx_train_fullsubj;

end