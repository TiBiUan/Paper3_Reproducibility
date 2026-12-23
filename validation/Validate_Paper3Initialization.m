%% Validate_Paper3Initialization
%
% Validate the joint operation of:
%
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%
% The validation focuses on correspondence between anatomical,
% structural, functional and participant-level information.
%
% Individual loading functions are validated separately.
% All comparisons involving input data require exact equality.

clear;
clc;



%% 0. Initialization

% Path to the Paper 3 Inputs directory.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Initialize validation.
NumTests = 7;
NumPassed = 0;
Timer = tic;

fprintf('Paper 3 initialization validation\n');
fprintf('=================================\n\n');

% Independent reference parcellation information.
ExpectedNumRegionsFull = [126,172,274,504];

ExpectedCorticalIndices = {
    [1:34,62:95]
    [1:57,85:141]
    [1:108,136:243]
    [1:223,251:473]
    };

% Independent reference structural property information.
ExpectedPropertyNames = {
    'NumberOfFibers'
    'FiberDensity'
    'NormalizedFiberDensity'
    'FiberProportion'
    'MedianFiberLength'
    'MedianFA'
    'MedianADC'
    };

ExpectedReferenceProperty = 3;

% Load participant-level reference information.
Reference = struct();

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Reference.SubjectIndices = Loaded.Subject_Indices;

Loaded = load(fullfile(Root,'Parents.mat'),'Parents');

Reference.Parents = Loaded.Parents;

Loaded = load(fullfile(Root,'Factor_Scores.mat'), ...
    'Factor_Scores');

Reference.FactorScores = Loaded.Factor_Scores;

Loaded = load(fullfile(Root,'FramewiseDisplacement.mat'), ...
    'FramewiseDisplacement');

Reference.FramewiseDisplacement = ...
    Loaded.FramewiseDisplacement;

clear Loaded

assert(numel(Reference.SubjectIndices) == 875, ...
    'Unexpected number of original Paper 3 participants.');



%% 1. Reference Scale 3 cortical-only configuration

fprintf('Test 1: Reference Scale 3 configuration\n');

TestTimer = tic;

Cfg = GSPTB_Paper3Config();

% Verify the default analytical configuration.
assert(Cfg.Atlas.Scale == 3);
assert(Cfg.Atlas.IsCortexOnly);
assert(isempty(Cfg.Atlas.RegionIndices));

assert(Cfg.Structural.ReferencePropertyIndex == ...
    ExpectedReferenceProperty);

assert(isequal(Cfg.Structural.PropertyNames(:), ...
    ExpectedPropertyNames(:)));

% Select participants in non-monotonic order.
ExpectedSubjects = [875,1,437,100,600];

ExpectedRegions = ExpectedCorticalIndices{3};

Cfg.Data.ToLoad = ExpectedSubjects;

% Complete initialization.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
Data = GSPTB_LoadPaper3Data(Cfg,Root);
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

% Validate all initialized quantities.
CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,ExpectedSubjects,ExpectedRegions, ...
    ExpectedNumRegionsFull(3), ...
    ExpectedCorticalIndices{3}, ...
    ExpectedReferenceProperty);

% Verify the reference spectral cutoff values.
assert(isequal(Cfg.Filtering.KValues,[5:2:215,216]));
assert(numel(Cfg.Filtering.KValues) == 107);

% Retain the reference initialization for Tests 6 and 7.
ReferenceCfg = Cfg;
ReferenceGeometry = Geometry;
ReferenceData = Data;
ReferenceAdj = Adj;

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Geometry Data Adj



%% 2. Scale 3 with reordered cortical selection

fprintf('Test 2: Reordered cortical selection\n');

TestTimer = tic;

Cfg = GSPTB_Paper3Config();

ExpectedSubjects = [437,875,1];

ExpectedRegions = [
    243,1,136,108,200,50, ...
    180,10,220,90,150,70
    ];

Cfg.Data.ToLoad = ExpectedSubjects;
Cfg.Atlas.RegionIndices = ExpectedRegions;

% Complete initialization.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
Data = GSPTB_LoadPaper3Data(Cfg,Root);
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,ExpectedSubjects,ExpectedRegions, ...
    ExpectedNumRegionsFull(3), ...
    ExpectedCorticalIndices{3}, ...
    ExpectedReferenceProperty);

assert(all(Geometry.IsCortical));
assert(isequal(Geometry.CorticalIndices,(1:12)'));

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Geometry Data Adj



%% 3. Scale 1 cortical-only configuration

fprintf('Test 3: Scale 1 cortical-only configuration\n');

TestTimer = tic;

Cfg = GSPTB_Paper3Config();

ExpectedSubjects = [600,100,1];
ExpectedRegions = ExpectedCorticalIndices{1};

Cfg.Data.ToLoad = ExpectedSubjects;
Cfg.Atlas.Scale = 1;

% Complete initialization.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
Data = GSPTB_LoadPaper3Data(Cfg,Root);
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,ExpectedSubjects,ExpectedRegions, ...
    ExpectedNumRegionsFull(1), ...
    ExpectedCorticalIndices{1}, ...
    ExpectedReferenceProperty);

assert(Data.NumRegions == 68);
assert(numel(Cfg.Filtering.KValues) == 33);

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Geometry Data Adj



%% 4. Scale 2 full-parcellation configuration

fprintf('Test 4: Scale 2 full-parcellation configuration\n');

TestTimer = tic;

Cfg = GSPTB_Paper3Config();

ExpectedSubjects = [1,875,437];
ExpectedRegions = 1:ExpectedNumRegionsFull(2);

Cfg.Data.ToLoad = ExpectedSubjects;
Cfg.Atlas.Scale = 2;
Cfg.Atlas.IsCortexOnly = false;

% Complete initialization.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
Data = GSPTB_LoadPaper3Data(Cfg,Root);
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,ExpectedSubjects,ExpectedRegions, ...
    ExpectedNumRegionsFull(2), ...
    ExpectedCorticalIndices{2}, ...
    ExpectedReferenceProperty);

assert(Data.NumRegions == 172);
assert(nnz(Geometry.IsCortical) == 114);
assert(nnz(Geometry.HemiID == 0) == 4);

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Geometry Data Adj



%% 5. Scale 4 with mixed regional selection

fprintf('Test 5: Scale 4 mixed regional selection\n');

TestTimer = tic;

Cfg = GSPTB_Paper3Config();

ExpectedSubjects = [875,600,100];

% Deliberately reordered cortical, non-cortical
% and brainstem regions.
ExpectedRegions = [
    504,251,1,224,473,223, ...
    474,502,300,100,250,500
    ];

Cfg.Data.ToLoad = ExpectedSubjects;
Cfg.Atlas.Scale = 4;
Cfg.Atlas.IsCortexOnly = false;
Cfg.Atlas.RegionIndices = ExpectedRegions;

% Complete initialization.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);
Data = GSPTB_LoadPaper3Data(Cfg,Root);
Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,ExpectedSubjects,ExpectedRegions, ...
    ExpectedNumRegionsFull(4), ...
    ExpectedCorticalIndices{4}, ...
    ExpectedReferenceProperty);

assert(Data.NumRegions == 12);

% Independently specified cortical positions
% within the returned geometry.
assert(isequal(Geometry.CorticalIndices, ...
    [2;3;5;6;9;10]));

% Verify that brainstem regions remain identifiable.
assert(isequal(find(Geometry.HemiID == 0),[1;8]));

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Geometry Data Adj



%% 6. Structural property selection

fprintf('Test 6: Structural property selection\n');

TestTimer = tic;

% Reuse the reference initialization to avoid
% unnecessarily reloading functional data.
Cfg = ReferenceCfg;
Data = ReferenceData;

NumProperties = numel(ExpectedPropertyNames);

for p = 1:NumProperties

    PropertyName = ExpectedPropertyNames{p};

    % Load by numerical property index.
    AdjIndex = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,p);

    % Load by structural property name.
    AdjName = GSPTB_LoadStructuralConnectivity( ...
        Cfg,Data,Root,PropertyName);

    % Verify exact equivalence between both interfaces.
    assert(isequaln(AdjIndex,AdjName), ...
        'Property name and index selection differ.');

    % Independently verify the selected adjacency matrices.
    CheckStructural(Cfg,Data,AdjIndex,Root, ...
        Data.SubjectIndices,Data.RegionIndices,p);

    % Verify equivalence with default property selection.
    if p == ExpectedReferenceProperty

        assert(isequaln(AdjIndex,ReferenceAdj), ...
            'Default and explicit property selection differ.');
    end

    fprintf('  Property %d (%s) -- PASS\n', ...
        p,PropertyName);

    clear AdjIndex AdjName
end

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Data



%% 7. Structural-functional correspondence safeguards

fprintf('Test 7: Correspondence safeguards\n');

TestTimer = tic;

% 7A. Identical regions, different ordering.
Cfg = ReferenceCfg;
Data = ReferenceData;

Cfg.Atlas.RegionIndices = ...
    fliplr(Cfg.Atlas.RegionIndices);

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Structural and functional regional selections');

fprintf('  Regional ordering mismatch -- PASS\n');

% 7B. Different regions, identical regional counts.
Cfg = ReferenceCfg;
Data = ReferenceData;

% Replace one cortical region with a non-cortical region.
Cfg.Atlas.RegionIndices(1) = 109;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Structural and functional regional selections');

fprintf('  Regional identity mismatch -- PASS\n');

% 7C. Inconsistent regional count in Cfg.
Cfg = ReferenceCfg;
Data = ReferenceData;

Cfg.Atlas.NumRegions = Cfg.Atlas.NumRegions + 1;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Inconsistent number of regions in Cfg');

fprintf('  Configuration region count mismatch -- PASS\n');

% 7D. Inconsistent regional count in Data.
Cfg = ReferenceCfg;
Data = ReferenceData;

Data.NumRegions = Data.NumRegions + 1;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Inconsistent number of requested regions');

fprintf('  Functional region count mismatch -- PASS\n');

% 7E. Inconsistent participant count.
Cfg = ReferenceCfg;
Data = ReferenceData;

Data.NumSubjects = Data.NumSubjects + 1;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Inconsistent number of participant identifiers');

fprintf('  Participant count mismatch -- PASS\n');

% 7F. Participant absent from structural input.
Cfg = ReferenceCfg;
Data = ReferenceData;

Data.SubjectIndices(1) = ...
    max(Reference.SubjectIndices(:)) + 1;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Some requested participants are absent');

fprintf('  Unknown participant -- PASS\n');

% 7G. Inconsistent structural parcellation scale.
Cfg = ReferenceCfg;
Data = ReferenceData;

Cfg.Atlas.Scale = 1;

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Structural file parcellation dimensions differ');

fprintf('  Parcellation dimension mismatch -- PASS\n');

% 7H. Inconsistent structural property metadata.
Cfg = ReferenceCfg;
Data = ReferenceData;

Cfg.Structural.PropertyNames([1,2]) = ...
    Cfg.Structural.PropertyNames([2,1]);

MustFail(@() GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root), ...
    'Structural property names or ordering differ');

fprintf('  Structural property ordering mismatch -- PASS\n');

% 7I. Recover valid initialization after invalid requests.
Adj = GSPTB_LoadStructuralConnectivity( ...
    ReferenceCfg,ReferenceData,Root);

assert(isequaln(Adj,ReferenceAdj));

fprintf('  Recovery of valid initialization -- PASS\n');

NumPassed = NumPassed + 1;

fprintf('  PASS (%.2f seconds)\n\n',toc(TestTimer));

clear Cfg Data Adj



%% 8. Global validation summary

fprintf('Global validation summary\n');
fprintf('=========================\n');

fprintf('Tests passed: %d/%d\n',NumPassed,NumTests);
fprintf('Parcellation scales tested: 4/4\n');
fprintf('Structural properties tested: %d/%d\n', ...
    NumProperties,numel(ExpectedPropertyNames));

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));

assert(NumPassed == NumTests, ...
    'Not all initialization validation tests passed.');

fprintf('\nAll initialization validation tests passed.\n');



%% Local validation functions

function CheckInitialization(Cfg,Geometry,Data,Adj,Root, ...
    Reference,Subjects,Regions,NumRegionsFull, ...
    CorticalIndices,PropertyIndex)
% Validate correspondence between all initialized components.

    NumSubjects = numel(Subjects);
    NumRegions = numel(Regions);

    %% Configuration consistency

    assert(Cfg.Atlas.NumRegionsFull == NumRegionsFull);
    assert(Cfg.Atlas.NumRegions == NumRegions);

    assert(isequal(Cfg.Data.ToLoad(:),Subjects(:)));

    assert(isequal(Cfg.Atlas.RegionIndices(:),Regions(:)));

    assert(isequal(Cfg.Atlas.CorticalIndices(:), ...
        CorticalIndices(:)));

    % Verify atlas-dependent filtering parameters.
    ExpectedKValues = unique([ ...
        Cfg.Filtering.KMin:Cfg.Filtering.KStep:NumRegions, ...
        NumRegions]);

    assert(isequal(Cfg.Filtering.KValues,ExpectedKValues));


    %% Cross-component dimensional consistency

    assert(Geometry.Scale == Cfg.Atlas.Scale);

    assert(Geometry.NumRegions == NumRegions);
    assert(Data.NumRegions == NumRegions);
    assert(Data.NumSubjects == NumSubjects);

    assert(isequal(size(Adj),[NumSubjects,1]));

    assert(isequal(Geometry.RegionIndices(:),Regions(:)));
    assert(isequal(Data.RegionIndices(:),Regions(:)));

    assert(isequal(size(Geometry.RegionDistances), ...
        [NumRegions,NumRegions]));

    assert(isequal(size(Geometry.RegionCoordinates), ...
        [NumRegions,3]));

    assert(numel(Geometry.RegionNames) == NumRegions);
    assert(numel(Geometry.HemiID) == NumRegions);


    %% Anatomical correspondence

    Loaded = load(fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale), ...
        'Geometry.mat'),'Geometry');

    FullGeometry = Loaded.Geometry;

    assert(isequal(Geometry.RegionNames, ...
        FullGeometry.RegionNames(Regions(:))));

    assert(isequaln(Geometry.RegionCoordinates, ...
        FullGeometry.RegionCoordinates(Regions,:)));

    assert(isequaln(Geometry.RegionDistances, ...
        FullGeometry.RegionDistances(Regions,Regions)));

    assert(isequal(Geometry.HemiID, ...
        FullGeometry.HemiID(Regions(:))));

    ExpectedIsCortical = ...
        ismember(Regions(:),CorticalIndices(:));

    assert(isequal(Geometry.IsCortical,ExpectedIsCortical));

    assert(isequal(Geometry.CorticalIndices, ...
        find(ExpectedIsCortical)));

    clear Loaded FullGeometry

    fprintf('  Configuration and anatomical geometry -- PASS\n');


    %% Participant correspondence

    ExpectedSubjectIndices = ...
        Reference.SubjectIndices(Subjects);

    assert(isequal(Data.SubjectIndices(:), ...
        ExpectedSubjectIndices(:)));

    assert(isequaln(Data.Parents, ...
        Reference.Parents(Subjects,:)));

    assert(isequal(size(Data.FamilyKernel), ...
        [NumSubjects,NumSubjects]));

    assert(isequal(Data.FamilyKernel,Data.FamilyKernel'));
    assert(all(diag(Data.FamilyKernel) == 1));

    ExpectedFamilyKernel = ...
        GSPTB_IsSameFamily(Reference.Parents(Subjects,:));

    assert(isequal(Data.FamilyKernel,ExpectedFamilyKernel));

    fprintf('  Participant identities and family kernel -- PASS\n');


    %% Behavioral correspondence

    for b = 1:numel(Cfg.Behavior.Names)

        Name = Cfg.Behavior.Names{b};

        assert(isequaln(Data.FactorScores.(Name), ...
            Reference.FactorScores(Subjects,b)));
    end

    fprintf('  Behavioral scores -- PASS\n');


    %% Framewise displacement correspondence

    assert(isequaln(Data.FramewiseDisplacement, ...
        Reference.FramewiseDisplacement(:,Subjects,:)));

    fprintf('  Framewise displacement -- PASS\n');


    %% Functional correspondence

    ScaleDir = fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale));

    for t = 1:numel(Cfg.Tasks.Names)

        VariableName = ['X_',Cfg.Tasks.Names{t}];

        Loaded = load(fullfile(ScaleDir, ...
            [VariableName,'.mat']),VariableName);

        X = Loaded.(VariableName);

        clear Loaded

        assert(numel(Data.(VariableName)) == NumSubjects);

        for s = 1:NumSubjects

            assert(numel(Data.(VariableName){s}) == ...
                Cfg.Tasks.NumRuns(t));

            for r = 1:Cfg.Tasks.NumRuns(t)

                Expected = X{Subjects(s)}{r}(:,Regions);

                Actual = Data.(VariableName){s}{r};

                assert(isequal(size(Actual), ...
                    [Cfg.Tasks.NumTimePoints(t),NumRegions]));

                assert(strcmp(class(Actual),class(Expected)));

                assert(isequaln(Actual,Expected), ...
                    ['Functional mismatch: %s, ' ...
                     'participant %d, run %d.'], ...
                    VariableName,Subjects(s),r);
            end
        end

        clear X

        fprintf('  Functional time courses (%s) -- PASS\n', ...
            Cfg.Tasks.Names{t});
    end


    %% Structural correspondence

    CheckStructural(Cfg,Data,Adj,Root, ...
        ExpectedSubjectIndices,Regions,PropertyIndex);

    fprintf('  Structural adjacency matrices -- PASS\n');

    fprintf('  Participants: %d | Regions: %d\n', ...
        NumSubjects,NumRegions);
end



function CheckStructural(Cfg,Data,Adj,Root, ...
    SubjectIndices,Regions,PropertyIndex)
% Compare structural matrices against independently selected
% entries of the consolidated structural connectivity file.

    FilePath = fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale),'SC.mat');

    Metadata = load(FilePath, ...
        'SubjectIndices','PropertyNames','Scale','NumRegions');

    M = matfile(FilePath);

    assert(Metadata.Scale == Cfg.Atlas.Scale);
    assert(Metadata.NumRegions == Cfg.Atlas.NumRegionsFull);

    assert(isequal(size(Adj),[numel(SubjectIndices),1]));

    for s = 1:numel(SubjectIndices)

        % Identify the original structural participant
        % independently of the loader's ismember procedure.
        Location = find(Metadata.SubjectIndices == ...
            SubjectIndices(s));

        assert(isscalar(Location), ...
            'Expected a unique structural participant.');

        % Independently load the full structural matrix.
        W = M.SC(:,:,PropertyIndex,Location);

        Expected = W(Regions,Regions);
        Actual = Adj{s};

        assert(isequal(size(Actual), ...
            [numel(Regions),numel(Regions)]));

        assert(strcmp(class(Actual),class(Expected)));

        assert(isequaln(Actual,Expected), ...
            'Structural matrix mismatch for participant %d.', ...
            SubjectIndices(s));

        % Verify correspondence with the functional participant.
        assert(Data.SubjectIndices(s) == SubjectIndices(s));
    end
end



function MustFail(FunctionHandle,ExpectedMessage)
% Verify that an invalid initialization request fails
% for the expected reason.

    Failed = false;

    try

        FunctionHandle();

    catch ME

        Failed = true;

        assert(contains(ME.message,ExpectedMessage), ...
            ['Unexpected error message.\n' ...
             'Expected: %s\nReceived: %s'], ...
            ExpectedMessage,ME.message);
    end

    assert(Failed,'Expected function call to fail.');
end