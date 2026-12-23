%% Validate_GSPTB_LoadGeometry
%
% Validate the loading and regional selection of atlas-specific geometry,
% as well as the population of derived atlas configuration parameters.
%
% Validation uses the actual Lausanne 2018 geometry files distributed
% with the Paper 3 reproducibility package.

clear;
clc;



%% 0. Configuration

% Path to the Paper 3 Inputs directory.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Path to the historical geometry files.
HistoricalRoot = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Expected numbers of regions in the complete parcellations.
ExpectedFull = [126,172,274,504];

% Expected numbers of cortical regions.
ExpectedCortex = [68,114,216,446];

% Expected cortical indices in the complete parcellations.
ExpectedCorticalIndices = {
    [1:34,62:95]
    [1:57,85:141]
    [1:108,136:243]
    [1:223,251:473]
    };

% Initialize validation.
NumPassed = 0;
NumTests = 8;
Timer = tic;

fprintf('GSPTB_LoadGeometry validation\n');
fprintf('=============================\n\n');



%% 1. Full-parcellation loading

fprintf('Test 1: Full-parcellation loading\n');

for Scale = 1:4

    % Load reference geometry directly.
    Reference = load(fullfile(Root, ...
        sprintf('Scale%d',Scale),'Geometry.mat'),'Geometry');

    Reference = Reference.Geometry;

    % Configure full-parcellation loading.
    Cfg = GSPTB_Paper3Config();
    Cfg.Atlas.Scale = Scale;
    Cfg.Atlas.IsCortexOnly = false;
    Cfg.Atlas.RegionIndices = [];

    % Preserve the original configuration.
    OriginalCfg = Cfg;

    % Load geometry.
    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Verify exact agreement of the complete structures.
    assert(isequal(Geometry,Reference), ...
        'Full geometry mismatch at Scale %d.',Scale);

    % Verify expected regional counts.
    assert(Geometry.NumRegions == ExpectedFull(Scale));
    assert(nnz(Geometry.IsCortical) == ExpectedCortex(Scale));

    % Verify hemisphere convention.
    assert(nnz(Geometry.HemiID == 0) == 4);
    assert(nnz(Geometry.HemiID == 1) == ...
        (ExpectedFull(Scale)-4)/2);
    assert(nnz(Geometry.HemiID == 2) == ...
        (ExpectedFull(Scale)-4)/2);

    % Verify derived configuration fields.
    assert(Cfg.Atlas.NumRegionsFull == ExpectedFull(Scale));
    assert(Cfg.Atlas.NumRegions == ExpectedFull(Scale));
    assert(isequal(Cfg.Atlas.RegionIndices, ...
        1:ExpectedFull(Scale)));
    assert(isequal(Cfg.Atlas.CorticalIndices, ...
        ExpectedCorticalIndices{Scale}));

    % Verify atlas-dependent spectral spans.
    ExpectedK = unique([5:2:Geometry.NumRegions, ...
        Geometry.NumRegions]);

    assert(isequal(Cfg.Filtering.KValues,ExpectedK));

    % Verify that unrelated configuration fields are unchanged.
    ComparisonCfg = Cfg;
    ComparisonCfg.Filtering = rmfield( ...
        ComparisonCfg.Filtering,'KValues');

    assert(isequaln(rmfield(ComparisonCfg,'Atlas'), ...
        rmfield(OriginalCfg,'Atlas')));

    fprintf('  Scale %d: %d regions -- PASS\n', ...
        Scale,Geometry.NumRegions);
end

NumPassed = NumPassed + 1;
fprintf('\n');



%% 2. Cortical-only loading

fprintf('Test 2: Cortical-only loading\n');

for Scale = 1:4

    % Load reference geometry directly.
    Reference = load(fullfile(Root, ...
        sprintf('Scale%d',Scale),'Geometry.mat'),'Geometry');

    Reference = Reference.Geometry;

    % Independently specified cortical indices.
    Idx = ExpectedCorticalIndices{Scale}(:);

    % Configure cortical-only loading.
    Cfg = GSPTB_Paper3Config();
    Cfg.Atlas.Scale = Scale;
    Cfg.Atlas.IsCortexOnly = true;
    Cfg.Atlas.RegionIndices = [];

    % Load geometry.
    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Verify all selected geometry fields.
    CheckSubset(Geometry,Reference,Idx);

    % Verify expected regional counts and classification.
    assert(Geometry.NumRegions == ExpectedCortex(Scale));
    assert(all(Geometry.IsCortical));
    assert(all(ismember(Geometry.HemiID,[1,2])));

    assert(nnz(Geometry.HemiID == 1) == ...
        ExpectedCortex(Scale)/2);
    assert(nnz(Geometry.HemiID == 2) == ...
        ExpectedCortex(Scale)/2);

    % Verify derived configuration fields.
    assert(Cfg.Atlas.NumRegionsFull == ExpectedFull(Scale));
    assert(Cfg.Atlas.NumRegions == ExpectedCortex(Scale));

    assert(isequal(Cfg.Atlas.RegionIndices,Idx'));
    assert(isequal(Cfg.Atlas.CorticalIndices,Idx'));

    % Verify atlas-dependent spectral spans.
    ExpectedK = unique([5:2:Geometry.NumRegions, ...
        Geometry.NumRegions]);

    assert(isequal(Cfg.Filtering.KValues,ExpectedK));

    % Verify local cortical indices.
    assert(isequal(Geometry.CorticalIndices, ...
        (1:ExpectedCortex(Scale))'));

    fprintf('  Scale %d: %d regions -- PASS\n', ...
        Scale,Geometry.NumRegions);
end

NumPassed = NumPassed + 1;
fprintf('\n');



%% 3. Historical Scale 3 backward compatibility

fprintf('Test 3: Historical Scale 3 backward compatibility\n');

% Load the original cortical distance matrix.
HistoricalDist = load(fullfile(HistoricalRoot, ...
    'd_scale3.mat'),'d_scale3');

HistoricalDist = HistoricalDist.d_scale3;

% Load the original cortical hemisphere vector.
HistoricalHemi = load(fullfile(HistoricalRoot, ...
    'HemiID.mat'),'HemiID');

HistoricalHemi = HistoricalHemi.HemiID;

% Configure the reference analysis.
Cfg = GSPTB_Paper3Config();
Cfg.Atlas.Scale = 3;
Cfg.Atlas.IsCortexOnly = true;
Cfg.Atlas.RegionIndices = [];

% Load geometry.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

% Check historical reference dimensions.
assert(isequal(size(HistoricalDist),[216,216]));
assert(numel(HistoricalHemi) == 216);

% Verify exact backward compatibility.
assert(isequal(Geometry.RegionDistances,HistoricalDist), ...
    'Historical distance matrix mismatch.');

assert(isequal(Geometry.HemiID,HistoricalHemi(:)), ...
    'Historical hemisphere vector mismatch.');

% Report maximum absolute differences.
DistanceError = max(abs( ...
    Geometry.RegionDistances-HistoricalDist),[],'all');

HemisphereError = max(abs( ...
    Geometry.HemiID-HistoricalHemi(:)));

fprintf('  Maximum distance difference:   %.3e\n', ...
    DistanceError);
fprintf('  Maximum hemisphere difference: %.3e\n', ...
    HemisphereError);

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 4. Arbitrary regional selection and ordering

fprintf('Test 4: Arbitrary regional selection and ordering\n');

for Scale = 1:4

    % Load reference geometry directly.
    Reference = load(fullfile(Root, ...
        sprintf('Scale%d',Scale),'Geometry.mat'),'Geometry');

    Reference = Reference.Geometry;

    % Select cortical, non-cortical and brainstem regions
    % in deliberately non-monotonic order.
    NonCortical = find(~Reference.IsCortical & ...
        Reference.HemiID ~= 0);

    Brainstem = find(Reference.HemiID == 0);

    Idx = [
        Brainstem(end)
        Reference.CorticalIndices(end)
        NonCortical(1)
        Reference.CorticalIndices(1)
        Brainstem(1)
        ];

    % Configure arbitrary regional selection.
    Cfg = GSPTB_Paper3Config();
    Cfg.Atlas.Scale = Scale;
    Cfg.Atlas.IsCortexOnly = false;
    Cfg.Atlas.RegionIndices = Idx';

    % Load geometry.
    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Verify exact subsetting and preservation of ordering.
    CheckSubset(Geometry,Reference,Idx);

    % Verify derived configuration fields.
    assert(Cfg.Atlas.NumRegionsFull == ExpectedFull(Scale));
    assert(Cfg.Atlas.NumRegions == numel(Idx));
    assert(isequal(Cfg.Atlas.RegionIndices,Idx'));

    assert(isequal(Cfg.Atlas.CorticalIndices, ...
        ExpectedCorticalIndices{Scale}));

    % Cortical regions occupy positions 2 and 4.
    assert(isequal(Geometry.CorticalIndices,[2;4]));

    fprintf('  Scale %d -- PASS\n',Scale);
end

NumPassed = NumPassed + 1;
fprintf('\n');



%% 5. Explicit cortical subset

fprintf('Test 5: Explicit cortical subset\n');

for Scale = 1:4

    % Load reference geometry directly.
    Reference = load(fullfile(Root, ...
        sprintf('Scale%d',Scale),'Geometry.mat'),'Geometry');

    Reference = Reference.Geometry;

    % Select a non-monotonic subset of cortical regions.
    CorticalIdx = ExpectedCorticalIndices{Scale};

    Idx = CorticalIdx([end,1,3,2])';

    % Configure explicit cortical selection.
    Cfg = GSPTB_Paper3Config();
    Cfg.Atlas.Scale = Scale;
    Cfg.Atlas.IsCortexOnly = true;
    Cfg.Atlas.RegionIndices = Idx;

    % Load geometry.
    [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Verify selected geometry.
    CheckSubset(Geometry,Reference,Idx);

    % Verify cortical classification.
    assert(all(Geometry.IsCortical));
    assert(isequal(Geometry.CorticalIndices,(1:4)'));

    % Verify derived configuration fields.
    assert(Cfg.Atlas.NumRegions == 4);
    assert(Cfg.Atlas.NumRegionsFull == ExpectedFull(Scale));
    assert(isequal(Cfg.Atlas.RegionIndices,Idx'));

    assert(isequal(Cfg.Atlas.CorticalIndices, ...
        ExpectedCorticalIndices{Scale}));

    fprintf('  Scale %d -- PASS\n',Scale);
end

NumPassed = NumPassed + 1;
fprintf('\n');



%% 6. Invalid regional selections

fprintf('Test 6: Invalid regional selections\n');

% Initialize Scale 3 configuration.
Cfg = GSPTB_Paper3Config();
Cfg.Atlas.Scale = 3;
Cfg.Atlas.IsCortexOnly = false;

% Invalid selections and expected error identifiers.
InvalidSelections = {
    [1,1,2],     'GSPTB:DuplicateRegions'
    [0,1,2],     ''
    [-1,1,2],    ''
    [1,275],     ''
    [1,2.5],     ''
    [1,NaN],     ''
    [1,Inf],     ''
    [1,2+1i],    ''
    'invalid',   ''
    };

for i = 1:size(InvalidSelections,1)

    Cfg.Atlas.RegionIndices = InvalidSelections{i,1};

    MustFail(@() GSPTB_LoadGeometry(Cfg,Root), ...
        InvalidSelections{i,2});

    fprintf('  Invalid selection %d -- PASS\n',i);
end

% Non-cortical region in cortical-only mode.
Cfg.Atlas.IsCortexOnly = true;
Cfg.Atlas.RegionIndices = [1,109];

MustFail(@() GSPTB_LoadGeometry(Cfg,Root), ...
    'GSPTB:RegionMismatch');

fprintf('  Non-cortical selection -- PASS\n');

% Brainstem region in cortical-only mode.
Cfg.Atlas.RegionIndices = [1,274];

MustFail(@() GSPTB_LoadGeometry(Cfg,Root), ...
    'GSPTB:RegionMismatch');

fprintf('  Brainstem selection -- PASS\n');

NumPassed = NumPassed + 1;
fprintf('\n');



%% 7. Switching atlas configurations

fprintf('Test 7: Switching atlas configurations\n');

% Initialize the reference configuration.
Cfg = GSPTB_Paper3Config();

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

assert(Geometry.Scale == 3);
assert(Geometry.NumRegions == 216);

% Switch to Scale 4 cortex-only.
Cfg.Atlas.Scale = 4;
Cfg.Atlas.RegionIndices = [];

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

assert(Geometry.Scale == 4);
assert(Geometry.NumRegions == 446);
assert(Cfg.Atlas.NumRegionsFull == 504);

fprintf('  Scale 3 cortex to Scale 4 cortex -- PASS\n');

% Switch to Scale 4 full parcellation.
Cfg.Atlas.IsCortexOnly = false;
Cfg.Atlas.RegionIndices = [];

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

assert(Geometry.NumRegions == 504);
assert(Cfg.Atlas.NumRegions == 504);
assert(isequal(Cfg.Atlas.RegionIndices,1:504));

fprintf('  Scale 4 cortex to Scale 4 full -- PASS\n');

% Switch to Scale 1 cortex-only.
Cfg.Atlas.Scale = 1;
Cfg.Atlas.IsCortexOnly = true;
Cfg.Atlas.RegionIndices = [];

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

assert(Geometry.Scale == 1);
assert(Geometry.NumRegions == 68);
assert(Cfg.Atlas.NumRegionsFull == 126);

assert(isequal(Cfg.Atlas.CorticalIndices, ...
    ExpectedCorticalIndices{1}));

fprintf('  Scale 4 full to Scale 1 cortex -- PASS\n');

NumPassed = NumPassed + 1;
fprintf('\n');



%% 8. Missing geometry file

fprintf('Test 8: Missing geometry file\n');

Cfg = GSPTB_Paper3Config();

% Create an empty temporary directory.
TemporaryRoot = tempname;
mkdir(TemporaryRoot);

% Ensure removal of the temporary directory.
Cleanup = onCleanup(@() rmdir(TemporaryRoot,'s'));

% Verify that the missing file is correctly detected.
MustFail(@() GSPTB_LoadGeometry(Cfg,TemporaryRoot), ...
    'GSPTB:MissingFile');

clear Cleanup;

NumPassed = NumPassed + 1;
fprintf('  PASS\n\n');



%% 9. Global validation summary

fprintf('Global validation summary\n');
fprintf('=========================\n');
fprintf('Tests passed: %d/%d\n',NumPassed,NumTests);
fprintf('Elapsed time: %.2f seconds\n',toc(Timer));

assert(NumPassed == NumTests, ...
    'Not all validation tests passed.');

fprintf('\nAll geometry loading tests passed.\n');



%% Local validation functions

function CheckSubset(Geometry,Reference,Idx)
% Verify exact agreement between the returned geometry and the
% independently indexed reference geometry.

    Idx = Idx(:);

    assert(Geometry.Scale == Reference.Scale);
    assert(Geometry.NumRegions == numel(Idx));

    assert(isequal(Geometry.RegionIndices, ...
        Reference.RegionIndices(Idx)));

    assert(isequal(Geometry.RegionNames, ...
        Reference.RegionNames(Idx)));

    assert(isequal(Geometry.RegionCoordinates, ...
        Reference.RegionCoordinates(Idx,:)));

    assert(isequal(Geometry.RegionDistances, ...
        Reference.RegionDistances(Idx,Idx)));

    assert(isequal(Geometry.HemiID, ...
        Reference.HemiID(Idx)));

    assert(isequal(Geometry.IsCortical, ...
        Reference.IsCortical(Idx)));

    assert(isequal(Geometry.CorticalIndices, ...
        find(Reference.IsCortical(Idx))));
end


function MustFail(FunctionHandle,ExpectedIdentifier)
% Verify that a function call fails, optionally with a specified
% error identifier.

    Failed = false;

    try

        FunctionHandle();

    catch ME

        Failed = true;

        if ~isempty(ExpectedIdentifier)

            assert(strcmp(ME.identifier,ExpectedIdentifier), ...
                'Expected error "%s", but received "%s".', ...
                ExpectedIdentifier,ME.identifier);

        else

            % Numeric selection validation should fail through
            % MATLAB's attribute validation mechanism.
            assert(startsWith(ME.identifier,'MATLAB:'), ...
                'Unexpected error identifier: %s.',ME.identifier);
        end
    end

    assert(Failed,'Expected function call to fail.');
end