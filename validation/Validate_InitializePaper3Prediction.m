%% Initialization

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Loaded = load(fullfile(Root,'Parents.mat'),'Parents');

Data.FamilyKernel = GSPTB_IsSameFamily( ...
    Loaded.Parents(Cfg.Data.ToLoad,:));

Loaded = load(fullfile(Root,'FramewiseDisplacement.mat'), ...
    'FramewiseDisplacement');

Data.FramewiseDisplacement = ...
    Loaded.FramewiseDisplacement(:,Cfg.Data.ToLoad,:);

clear Loaded



%% Test 1. Archived partition retrieval.

StateBefore = rng;

PredOptsArchived = ...
    GSPTB_InitializePaper3Prediction(Cfg,Data,Root);

StateAfter = rng;

Loaded = load(fullfile(Root, ...
    'Paper3_PredictionSplits.mat'),'PredSplits');

assert(isequal(PredOptsArchived.Splits, ...
    Loaded.PredSplits));

assert(isequal(StateBefore,StateAfter));

disp('Test 1 passed: archived partition retrieval.');



%% Test 2. Exact partition regeneration.

StateBefore = rng;

PredOptsGenerated = ...
    GSPTB_InitializePaper3Prediction( ...
        Cfg,Data,Root,'generate');

StateAfter = rng;

assert(isequaln(PredOptsArchived,PredOptsGenerated));

assert(isequal(StateBefore,StateAfter));

disp('Test 2 passed: exact partition regeneration.');



%% Test 3. Exact motion covariate equivalence.

FD = Data.FramewiseDisplacement;

MeanFD_REST1 = reshape( ...
    mean(FD(:,:,1:2),[1,3],'omitnan'),[],1);

MeanFD_REST2 = reshape( ...
    mean(FD(:,:,3:4),[1,3],'omitnan'),[],1);

assert(isequaln(MeanFD_REST1, ...
    PredOptsArchived.Covariate_REST1));

assert(isequaln(MeanFD_REST2, ...
    PredOptsArchived.Covariate_REST2));

disp('Test 3 passed: exact motion covariate equivalence.');



%% Test 4. Comparison with the original manuscript options.

% Adjust to the original results directory.
OldResultsRoot = '/Users/bolton/Desktop/GSP_Paper3/Results';

Reference = load(fullfile(OldResultsRoot, ...
    'Paper3_Property_NormalizedFiberDensity.mat'),'PredOpts');

Fields = fieldnames(PredOptsArchived);

for f = 1:numel(Fields)

    FieldName = Fields{f};

    assert(isfield(Reference.PredOpts,FieldName), ...
        'Missing original field: %s',FieldName);

    assert(isequaln(PredOptsArchived.(FieldName), ...
        Reference.PredOpts.(FieldName)), ...
        'Mismatch in field: %s',FieldName);

    fprintf('%s: exact match\n',FieldName);
end

disp('Test 4 passed: original prediction options recovered.');



%% Test 5. Detection of incompatible archived partitions.

% Artificially modify participant ordering.
DataTest = Data;

DataTest.SubjectIndices([1,2]) = ...
    DataTest.SubjectIndices([2,1]);

ErrorDetected = false;

try

    GSPTB_InitializePaper3Prediction(Cfg,DataTest,Root);

catch ME

    ErrorDetected = contains(ME.message, ...
        'Participant identities or ordering differ');
end

assert(ErrorDetected);

% Artificially modify the number of outer partitions.
CfgTest = Cfg;

CfgTest.Prediction.NumOuterSplits = 10;

ErrorDetected = false;

try

    GSPTB_InitializePaper3Prediction(CfgTest,Data,Root);

catch ME

    ErrorDetected = contains(ME.message, ...
        'Numbers of outer partitions differ');
end

assert(ErrorDetected);

disp('Test 5 passed: incompatible partitions detected.');



%% Test 6. Generation for a modified configuration.

CfgTest = Cfg;

CfgTest.Prediction.NumOuterSplits = 10;
CfgTest.Prediction.NumInnerFolds = 5;
CfgTest.Prediction.RandomSeed = 123;

StateBefore = rng;

PredOptsTest = GSPTB_InitializePaper3Prediction( ...
    CfgTest,Data,Root,'generate');

StateAfter = rng;

assert(numel(PredOptsTest.Splits.tt) == 10);

for no = 1:10

    assert(numel(PredOptsTest.Splits.test{no}) == 5);

    assert(isequal( ...
        sort([PredOptsTest.Splits.test{no}{:}]), ...
        sort(PredOptsTest.Splits.tt{no})));
end

assert(isequal(StateBefore,StateAfter));

disp('Test 6 passed: generation for modified configuration.');