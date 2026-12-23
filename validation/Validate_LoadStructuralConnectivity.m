%% Validation of GSPTB_LoadStructuralConnectivity

%% Initialization

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

OriginalRoot = '/Volumes/T7 Shield/HCP_SC2';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

SubjectIndices = Loaded.Subject_Indices;

Data.SubjectIndices = SubjectIndices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;



%% Test 1 - Exact reference configuration equivalence

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

assert(isequal(size(Adj),[Data.NumSubjects,1]));

for s = 1:Data.NumSubjects

    FileName = sprintf( ...
        'sub-%d_atlas-L2018_res-scale%d.mat', ...
        Data.SubjectIndices(s),Cfg.Atlas.Scale);

    Loaded = load(fullfile(OriginalRoot,FileName),'A');

    W = Loaded.A( ...
        Cfg.Atlas.RegionIndices, ...
        Cfg.Atlas.RegionIndices, ...
        Cfg.Structural.ReferencePropertyIndex);

    assert(isequal(Adj{s},W));

    assert(strcmp(class(Adj{s}),class(W)));
end

disp('Test 1 passed: exact reference configuration equivalence.');



%% Test 2 - Structural property selection

DataTest = Data;

DataTest.SubjectIndices = Data.SubjectIndices(1:5);

DataTest.NumSubjects = numel(DataTest.SubjectIndices);

for p = 1:numel(Cfg.Structural.PropertyNames)

    AdjIndex = GSPTB_LoadStructuralConnectivity( ...
        Cfg,DataTest,Root,p);

    AdjName = GSPTB_LoadStructuralConnectivity( ...
        Cfg,DataTest,Root,Cfg.Structural.PropertyNames{p});

    assert(isequal(AdjIndex,AdjName));

    for s = 1:DataTest.NumSubjects

        FileName = sprintf( ...
            'sub-%d_atlas-L2018_res-scale%d.mat', ...
            DataTest.SubjectIndices(s),Cfg.Atlas.Scale);

        Loaded = load(fullfile(OriginalRoot,FileName),'A');

        W = Loaded.A( ...
            Cfg.Atlas.RegionIndices, ...
            Cfg.Atlas.RegionIndices,p);

        assert(isequal(AdjIndex{s},W));
    end
end

disp('Test 2 passed: all seven structural properties.');



%% Test 3 - Participant selection and ordering

Selection = [10,25,3,100,200];

DataTest = Data;

DataTest.SubjectIndices = Data.SubjectIndices(Selection);

DataTest.NumSubjects = numel(Selection);

AdjTest = GSPTB_LoadStructuralConnectivity( ...
    Cfg,DataTest,Root);

assert(isequal(AdjTest,Adj(Selection(:))));

disp('Test 3 passed: participant selection and ordering.');



%% Test 4 - Arbitrary regional selection and ordering

CfgTest = Cfg;

CfgTest.Atlas.RegionIndices = [10,3,150,2,274];

CfgTest.Atlas.NumRegions = ...
    numel(CfgTest.Atlas.RegionIndices);

DataTest.NumRegions = CfgTest.Atlas.NumRegions;

AdjTest = GSPTB_LoadStructuralConnectivity( ...
    CfgTest,DataTest,Root);

for s = 1:DataTest.NumSubjects

    FileName = sprintf( ...
        'sub-%d_atlas-L2018_res-scale%d.mat', ...
        DataTest.SubjectIndices(s),CfgTest.Atlas.Scale);

    Loaded = load(fullfile(OriginalRoot,FileName),'A');

    W = Loaded.A( ...
        CfgTest.Atlas.RegionIndices, ...
        CfgTest.Atlas.RegionIndices, ...
        CfgTest.Structural.ReferencePropertyIndex);

    assert(isequal(AdjTest{s},W));
end

disp('Test 4 passed: regional selection and ordering.');



%% Test 5 - Full parcellations across all scales

RegionsPerScale = [126,172,274,504];

for sc = 1:4

    CfgTest = Cfg;

    CfgTest.Atlas.Scale = sc;

    CfgTest.Atlas.NumRegionsFull = RegionsPerScale(sc);

    CfgTest.Atlas.RegionIndices = 1:RegionsPerScale(sc);

    CfgTest.Atlas.NumRegions = RegionsPerScale(sc);

    CfgTest.Atlas.IsCortexOnly = false;

    DataTest.NumRegions = RegionsPerScale(sc);

    AdjTest = GSPTB_LoadStructuralConnectivity( ...
        CfgTest,DataTest,Root);

    for s = 1:DataTest.NumSubjects

        FileName = sprintf( ...
            'sub-%d_atlas-L2018_res-scale%d.mat', ...
            DataTest.SubjectIndices(s),sc);

        Loaded = load(fullfile(OriginalRoot,FileName),'A');

        W = Loaded.A(:,:, ...
            CfgTest.Structural.ReferencePropertyIndex);

        assert(isequal(AdjTest{s},W));
    end
end

disp('Test 5 passed: full parcellations across all scales.');



%% Test 6 - Detection of invalid requests

DataTest = Data;

DataTest.SubjectIndices(1) = ...
    max(SubjectIndices(:)) + 1;

ErrorDetected = false;

try

    GSPTB_LoadStructuralConnectivity(Cfg,DataTest,Root);

catch ME

    ErrorDetected = contains(ME.message, ...
        'Some requested participants are absent');
end

assert(ErrorDetected);

% Request a nonexistent structural property.
ErrorDetected = false;

try

    GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,'InvalidProperty');

catch ME

    ErrorDetected = contains(ME.message, ...
        'Unknown or ambiguous structural property');
end

assert(ErrorDetected);

disp('Test 6 passed: invalid requests detected.');



%% Final summary

disp('All structural connectivity loading tests passed.');
