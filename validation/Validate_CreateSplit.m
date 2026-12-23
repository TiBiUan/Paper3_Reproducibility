%% Test 1. Partition completeness

ParentsTest = [
    101,102;
    101,102;
    102,103;
    104,105;
    104,105;
    106,107;
    108,109;
    108,109;
    108,109;
    110,111
];

KTest = GSPTB_IsSameFamily(ParentsTest);

n1 = 6;
n2 = 4;

rng(1,'twister');

[idx1,idx2,le,le2] = GSPTB_CreateSplit(n1,n2,KTest);

% No overlap between partitions.
assert(isempty(intersect(idx1,idx2)));

% All participants are assigned exactly once.
assert(isequal(sort([idx1,idx2]),1:10));

% The requested first partition size is reached.
assert(numel(idx1) >= n1);

% The maximum family size is three.
assert(numel(idx1) <= n1+2);

% The first partition is sorted.
assert(issorted(idx1));

% Diagnostic outputs are consistent.
assert(le(end) == numel(idx1));
assert(le2(end) == numel(idx2));
assert(all(le+le2 == 10));
assert(all(diff(le) > 0));
assert(all(diff(le2) < 0));

disp('Test 1 passed: partition completeness.');



%% Test 2. Family integrity and transitive relationships.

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

for Seed = 1:100

    rng(Seed,'twister');

    [idx1,idx2] = GSPTB_CreateSplit(4,4,KTest);

    % No direct familial relationships across partitions.
    assert(nnz(KTest(idx1,idx2)) == 0);

    % The three transitively related participants must
    % all belong to the same partition.
    assert(all(ismember(1:3,idx1)) || ...
           all(ismember(1:3,idx2)));

    % The other sibling pair must also remain together.
    assert(all(ismember(4:5,idx1)) || ...
           all(ismember(4:5,idx2)));
end

disp('Test 2 passed: complete family-group integrity.');



%% Test 3. Partitioning without familial constraints.

NumSubjects = 100;

KTest = eye(NumSubjects);

for Seed = 1:100

    rng(Seed,'twister');

    [idx1,idx2,le,le2] = ...
        GSPTB_CreateSplit(80,20,KTest);

    assert(numel(idx1) == 80);
    assert(numel(idx2) == 20);

    assert(isempty(intersect(idx1,idx2)));

    assert(isequal(sort([idx1,idx2]),1:100));

    assert(isequal(le,1:80));
    assert(isequal(le2,99:-1:20));
end

disp('Test 3 passed: unconstrained partitioning.');



%% Test 4. Reproducibility under identical random seeds.

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

K = GSPTB_IsSameFamily(Loaded.Parents);

rng(12345,'twister');

[idx1A,idx2A,leA,le2A] = ...
    GSPTB_CreateSplit(700,175,K);

StateA = rng;

rng(12345,'twister');

[idx1B,idx2B,leB,le2B] = ...
    GSPTB_CreateSplit(700,175,K);

StateB = rng;

assert(isequal(idx1A,idx1B));
assert(isequal(idx2A,idx2B));
assert(isequal(leA,leB));
assert(isequal(le2A,le2B));

assert(isequal(StateA,StateB));

disp('Test 4 passed: random seed reproducibility.');



%% Test 5. Exact equivalence with the original implementation.

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

K = GSPTB_IsSameFamily(Loaded.Parents);

NumSeeds = 100;

PartitionSizes = zeros(NumSeeds,2);

for Seed = 1:NumSeeds

    % Original implementation.
    rng(Seed,'twister');

    [idx1Old,idx2Old,leOld,le2Old] = ...
        CreateSplit_Original(700,175,K);

    StateOld = rng;

    % Revised implementation.
    rng(Seed,'twister');

    [idx1New,idx2New,leNew,le2New] = ...
        GSPTB_CreateSplit(700,175,K);

    StateNew = rng;

    % Exact equivalence of all four outputs.
    assert(isequal(idx1Old,idx1New));
    assert(isequal(idx2Old,idx2New));
    assert(isequal(leOld,leNew));
    assert(isequal(le2Old,le2New));

    % Exact equivalence of the final RNG states.
    assert(isequal(StateOld,StateNew));

    % Additional partition consistency checks.
    assert(isempty(intersect(idx1New,idx2New)));
    assert(isequal(sort([idx1New,idx2New]),1:875));
    assert(nnz(K(idx1New,idx2New)) == 0);

    % Record realized partition sizes.
    PartitionSizes(Seed,:) = ...
        [numel(idx1New),numel(idx2New)];

end

disp('Test 5 passed: exact equivalence across 100 seeds.');

fprintf('\nRealized training sizes: %d-%d\n', ...
    min(PartitionSizes(:,1)),max(PartitionSizes(:,1)));

fprintf('Realized test sizes: %d-%d\n', ...
    min(PartitionSizes(:,2)),max(PartitionSizes(:,2)));

fprintf('Mean training size: %.2f\n', ...
    mean(PartitionSizes(:,1)));

fprintf('Mean test size: %.2f\n', ...
    mean(PartitionSizes(:,2)));

[UniqueSizes,~,SizeIndices] = unique(PartitionSizes(:,1));

SizeCounts = accumarray(SizeIndices,1);

disp(table(UniqueSizes,875-UniqueSizes,SizeCounts, ...
    'VariableNames',{'NumTrain','NumTest','Occurrences'}));



%% Needed for Test 5.

function [idx1,idx2,le,le2] = ...
    CreateSplit_Original(n1,n2,K_Family)

    idx = randperm(n1+n2);
    idx_fin = idx;

    G = graph(K_Family);
    family = conncomp(G);

    idx1 = [];

    i = 1;

    while length(idx1) < n1

        tmp_idx = idx(1);

        tmp_fam = family(tmp_idx);
        tmp = find(family == tmp_fam);

        idx1 = [idx1,tmp];
        idx1 = unique(idx1);

        le(i) = length(idx1);

        idx(ismember(idx,tmp)) = [];

        le2(i) = length(idx);

        i = i+1;

    end

    idx2 = idx_fin(~ismember(idx_fin,idx1));
end
