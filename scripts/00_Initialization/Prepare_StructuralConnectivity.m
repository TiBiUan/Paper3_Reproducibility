%% Preparation of consolidated structural connectivity inputs
%
% Purpose:
%   Consolidate the original participant-specific structural
%   connectivity files into one MAT file per parcellation scale.
%
% Required inputs:
%   - Original participant-specific structural connectivity files.
%   - Subject_Indices.mat.
%   - GSPTB_Paper3Config.
%
% Generated outputs:
%   - Inputs/Scale1/SC.mat
%   - Inputs/Scale2/SC.mat
%   - Inputs/Scale3/SC.mat
%   - Inputs/Scale4/SC.mat
%
% Notes:
%   - All seven structural properties are retained.
%   - Full parcellations, including subcortical regions, are retained.
%   - Original double precision is preserved.
%   - No structural preprocessing is performed.
%   - Incremental writing limits memory requirements.



%% 1. Initialization

Cfg = GSPTB_Paper3Config();

OriginalRoot = '/Volumes/T7 Shield/HCP_SC2';

OutputRoot = 'Inputs';

Loaded = load(fullfile(OutputRoot,'Subject_Indices.mat'), ...
    'Subject_Indices');

SubjectIndices = Loaded.Subject_Indices(:);

NumSubjects = numel(SubjectIndices);

PropertyNames = Cfg.Structural.PropertyNames;

NumProperties = numel(PropertyNames);

Scales = 1:4;

RegionsPerScale = [126,172,274,504];



%% 2. Consolidation of structural connectivity data

for sc = Scales

    fprintf('\nProcessing Scale %d\n',sc);

    Scale = sc;

    NumRegions = RegionsPerScale(sc);

    OutputDir = fullfile(OutputRoot,sprintf('Scale%d',sc));

    if ~isfolder(OutputDir)

        mkdir(OutputDir);
    end

    OutputFile = fullfile(OutputDir,'SC.mat');

    TemporaryFile = fullfile(OutputDir,'SC_InProgress.mat');

    % Prevent accidental overwriting of existing structural data.
    assert(~isfile(OutputFile), ...
        'Output file already exists: %s',OutputFile);

    assert(~isfile(TemporaryFile), ...
        'Temporary file already exists: %s',TemporaryFile);


    %% 2.1. Initialize output file and metadata

    save(TemporaryFile, ...
        'SubjectIndices','PropertyNames', ...
        'Scale','NumRegions','-v7.3');

    M = matfile(TemporaryFile,'Writable',true);

    % Preallocate the four-dimensional double array on disk.
    M.SC(NumRegions,NumRegions, ...
        NumProperties,NumSubjects) = 0;


    %% 2.2. Incremental storage of participant matrices

    for s = 1:NumSubjects

        FileName = sprintf( ...
            'sub-%d_atlas-L2018_res-scale%d.mat', ...
            SubjectIndices(s),sc);

        FilePath = fullfile(OriginalRoot,FileName);

        assert(isfile(FilePath), ...
            'Missing structural file: %s',FilePath);

        Loaded = load(FilePath,'A');

        assert(isfield(Loaded,'A'), ...
            'Missing structural array in %s',FilePath);

        A = Loaded.A;

        assert(isequal(size(A), ...
            [NumRegions,NumRegions,NumProperties]), ...
            'Unexpected dimensions in %s',FilePath);

        assert(isa(A,'double') && isreal(A), ...
            'Unexpected data type in %s',FilePath);

        % Store the complete structural array unchanged.
        M.SC(:,:,:,s) = A;

        if mod(s,100) == 0 || s == NumSubjects

            fprintf('  %d/%d participants stored\n', ...
                s,NumSubjects);
        end
    end


    %% 2.3. Verification of stored dimensions

    assert(isequal(size(M,'SC'), ...
        [NumRegions,NumRegions, ...
         NumProperties,NumSubjects]), ...
        'Unexpected consolidated array dimensions.');

    clear M


    %% 2.4. Finalize output file

    [Success,Message] = movefile(TemporaryFile,OutputFile);

    assert(Success, ...
        'Could not finalize structural file: %s',Message);

    FileInfo = dir(OutputFile);

    fprintf('Completed Scale %d: %.3f GB\n', ...
        sc,FileInfo.bytes/1e9);
end

disp('Structural connectivity consolidation completed.');
