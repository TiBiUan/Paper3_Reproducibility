%% 1. Loading of archived reference partitions.

% Adjust to the location of the original Paper 3 results.
OldResultsRoot = '/Users/bolton/Desktop/GSP_Paper3/Results';

Reference = load(fullfile(OldResultsRoot, ...
    'Paper3_Property_NormalizedFiberDensity.mat'),'PredOpts');

Fields = {
    'NumOuterSplits';
    'NumInnerFolds';
    'LeftOutFraction';
    'Lambda'
};

PredSplitsOriginal = Reference.PredOpts.Splits;

disp('Archived reference partitions successfully loaded.');



%% Test 2. Agreement with the new configuration.

Cfg = GSPTB_Paper3Config();

Loaded = load(fullfile('Inputs','Parents.mat'),'Parents');

Parents = Loaded.Parents(Cfg.Data.ToLoad,:);

PredOpts = struct();

PredOpts.NumOuterSplits = Cfg.Prediction.NumOuterSplits;
PredOpts.NumInnerFolds = Cfg.Prediction.NumInnerFolds;
PredOpts.LeftOutFraction = Cfg.Prediction.LeftOutFraction;
PredOpts.Lambda = Cfg.Prediction.Lambda;

if Cfg.Data.UseFamilyStructure

    PredOpts.FamilyKernel = GSPTB_IsSameFamily(Parents);

else

    PredOpts.FamilyKernel = eye(numel(Cfg.Data.ToLoad));
end

assert(isequal(PredOpts.FamilyKernel, ...
    Reference.PredOpts.FamilyKernel));

for f = 1:numel(Fields)

    FieldName = Fields{f};

    assert(isequal( ...
        PredOpts.(FieldName), ...
        Reference.PredOpts.(FieldName)));
end

disp('Test 2 passed: new and archived configurations agree.');



%% Test 3. Exact regeneration of archived prediction partitions.

% Preserve the current RNG state.
PreviousState = rng;

% Candidate original seed.
rng(42,'twister');

% Regenerate partitions using the validated implementation.
PredSplits = GSPTB_CreatePredictionSplits(PredOpts);

% Restore the previous RNG state.
rng(PreviousState);

% Retrieve archived partitions.
PredSplitsOriginal = Reference.PredOpts.Splits;

% Compare the complete structures.
IsExactMatch = isequal(PredSplits,PredSplitsOriginal);

fprintf('Exact partition match: %d\n',IsExactMatch);

% Compare individual components.
FieldsSplits = fieldnames(PredSplitsOriginal);

for f = 1:numel(FieldsSplits)

    FieldName = FieldsSplits{f};

    IsFieldMatch = isfield(PredSplits,FieldName) && ...
        isequal(PredSplits.(FieldName), ...
                PredSplitsOriginal.(FieldName));

    fprintf('%s: %d\n',FieldName,IsFieldMatch);
end



%% Test 4. Characterization of the actual manuscript partitions.

OuterTrainSizes = cellfun(@numel,PredSplitsOriginal.tt);

OuterTestSizes = cellfun(@numel,PredSplitsOriginal.leftout);

InnerTrainSizes = cellfun(@numel, ...
    [PredSplitsOriginal.train{:}]);

InnerTestSizes = cellfun(@numel, ...
    [PredSplitsOriginal.test{:}]);

PartitionType = {
    'Outer training';
    'Outer test';
    'Inner training';
    'Inner validation'
};

Minimum = [
    min(OuterTrainSizes);
    min(OuterTestSizes);
    min(InnerTrainSizes);
    min(InnerTestSizes)
];

Maximum = [
    max(OuterTrainSizes);
    max(OuterTestSizes);
    max(InnerTrainSizes);
    max(InnerTestSizes)
];

Mean = [
    mean(OuterTrainSizes);
    mean(OuterTestSizes);
    mean(InnerTrainSizes);
    mean(InnerTestSizes)
];

disp(table(PartitionType,Minimum,Maximum,Mean));

TestTrainRatio = OuterTestSizes./OuterTrainSizes;

fprintf('Mean outer test/train ratio: %.9f\n', ...
    mean(TestTrainRatio));

fprintf('Minimum outer test/train ratio: %.9f\n', ...
    min(TestTrainRatio));

fprintf('Maximum outer test/train ratio: %.9f\n', ...
    max(TestTrainRatio));

[UniqueTrainSizes,~,SizeIndices] = unique(OuterTrainSizes(:));

Occurrences = accumarray(SizeIndices,1);

disp(table(UniqueTrainSizes, ...
    numel(Cfg.Data.ToLoad)-UniqueTrainSizes, ...
    Occurrences, ...
    'VariableNames',{'NumTrain','NumTest','Occurrences'}));



%% 5. Storage of validated manuscript partitions

% Only save partitions after exact correspondence with the
% archived manuscript partitions has been established.
assert(isequal(PredSplits,PredSplitsOriginal), ...
    'Regenerated partitions differ from archived partitions.');

% Retrieve the participant identifiers in their original order.
Loaded = load(fullfile('Inputs','Subject_Indices.mat'), ...
    'Subject_Indices');

SubjectIndices = Loaded.Subject_Indices(Cfg.Data.ToLoad);

% Store the metadata required to verify partition compatibility.
SplitInfo = struct();

SplitInfo.SubjectIndices = SubjectIndices(:);
SplitInfo.FamilyKernel = PredOpts.FamilyKernel;

SplitInfo.NumOuterSplits = PredOpts.NumOuterSplits;
SplitInfo.NumInnerFolds = PredOpts.NumInnerFolds;
SplitInfo.LeftOutFraction = PredOpts.LeftOutFraction;

SplitInfo.RandomSeed = Cfg.Prediction.RandomSeed;
SplitInfo.RandomGenerator = 'twister';

% Store the original manuscript partitions.
PredSplits = PredSplitsOriginal;

OutputFile = fullfile('Inputs', ...
    'Paper3_PredictionSplits.mat');

save(OutputFile,'PredSplits','SplitInfo','-v7');

fprintf('Validated manuscript partitions saved to:\n%s\n', ...
    OutputFile);