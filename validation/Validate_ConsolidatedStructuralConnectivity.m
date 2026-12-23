%% Validation of consolidated structural connectivity inputs
%
% Purpose:
%   Verify exact numerical equivalence between the original
%   participant-specific structural connectivity files and
%   the consolidated structural connectivity inputs.
%
% Required inputs:
%   - Original participant-specific SC files.
%   - Inputs/Subject_Indices.mat.
%   - Inputs/Scale1/SC.mat through Inputs/Scale4/SC.mat.
%   - GSPTB_Paper3Config.
%
% Notes:
%   - All participants, scales and structural properties
%     are exhaustively checked.
%   - Comparisons are performed without numerical tolerance.
%   - No modification of the input files is performed.
%   - Memory requirements are limited by participant-wise loading.



%% 1. Initialization

Cfg = GSPTB_Paper3Config();

OriginalRoot = '/Volumes/T7 Shield/HCP_SC2';

InputRoot = 'Inputs';

Loaded = load(fullfile(InputRoot,'Subject_Indices.mat'), ...
    'Subject_Indices');

SubjectIndices = Loaded.Subject_Indices(:);

NumSubjects = numel(SubjectIndices);

PropertyNames = Cfg.Structural.PropertyNames;

NumProperties = numel(PropertyNames);

Scales = 1:4;

RegionsPerScale = [126,172,274,504];

Validation = struct();

TotalTimer = tic;



%% 2. Validation across parcellation scales

for sc = Scales

    fprintf('\n========================================\n');
    fprintf('Validating Scale %d\n',sc);
    fprintf('========================================\n');

    ScaleTimer = tic;

    NumRegions = RegionsPerScale(sc);

    ConsolidatedFile = fullfile(InputRoot, ...
        sprintf('Scale%d',sc),'SC.mat');

    assert(isfile(ConsolidatedFile), ...
        'Missing consolidated file: %s',ConsolidatedFile);


    %% 2.1. Metadata validation

    Metadata = load(ConsolidatedFile, ...
        'SubjectIndices','PropertyNames', ...
        'Scale','NumRegions');

    assert(isequal(Metadata.SubjectIndices(:), ...
        SubjectIndices), ...
        'Participant identities or ordering differ.');

    assert(isequal(Metadata.PropertyNames,PropertyNames), ...
        'Structural property names or ordering differ.');

    assert(isequal(Metadata.Scale,sc), ...
        'Incorrect parcellation scale.');

    assert(isequal(Metadata.NumRegions,NumRegions), ...
        'Incorrect number of regions.');

    M = matfile(ConsolidatedFile);

    assert(isequal(size(M,'SC'), ...
        [NumRegions,NumRegions, ...
         NumProperties,NumSubjects]), ...
        'Incorrect consolidated array dimensions.');

    VariableInfo = whos(M,'SC');

    assert(strcmp(VariableInfo.class,'double'), ...
        'Consolidated structural data are not double precision.');

    fprintf('Metadata validation passed.\n');


    %% 2.2. Participant-level numerical equivalence

    Validation(sc).Scale = sc;

    Validation(sc).ExactMatch = ...
        false(NumSubjects,NumProperties);

    Validation(sc).MaxAbsDifference = ...
        nan(NumSubjects,NumProperties);

    for s = 1:NumSubjects

        % Load the original participant-specific array.
        FileName = sprintf( ...
            'sub-%d_atlas-L2018_res-scale%d.mat', ...
            SubjectIndices(s),sc);

        FilePath = fullfile(OriginalRoot,FileName);

        assert(isfile(FilePath), ...
            'Missing original file: %s',FilePath);

        Loaded = load(FilePath,'A');

        AOriginal = Loaded.A;

        % Retrieve the corresponding consolidated array.
        AConsolidated = M.SC(:,:,:,s);

        % Verify dimensions and numerical precision.
        assert(isequal(size(AOriginal), ...
            size(AConsolidated)), ...
            'Array dimensions differ for %s.',FileName);

        assert(strcmp(class(AOriginal), ...
            class(AConsolidated)), ...
            'Numerical precision differs for %s.',FileName);

        % Compare each structural property separately.
        for p = 1:NumProperties

            WOriginal = AOriginal(:,:,p);

            WConsolidated = AConsolidated(:,:,p);

            Validation(sc).ExactMatch(s,p) = ...
                isequal(WOriginal,WConsolidated);

            Validation(sc).MaxAbsDifference(s,p) = ...
                max(abs(WOriginal-WConsolidated),[],'all');

            assert(Validation(sc).ExactMatch(s,p), ...
                ['Numerical mismatch: Scale %d, ' ...
                 'participant %d, property %s.'], ...
                sc,SubjectIndices(s),PropertyNames{p});
        end

        if mod(s,100) == 0 || s == NumSubjects

            fprintf('  %d/%d participants validated\n', ...
                s,NumSubjects);
        end
    end


    %% 2.3. Scale-specific summary

    Validation(sc).NumMatrices = ...
        numel(Validation(sc).ExactMatch);

    Validation(sc).NumExactMatches = ...
        nnz(Validation(sc).ExactMatch);

    Validation(sc).GlobalMaxAbsDifference = ...
        max(Validation(sc).MaxAbsDifference,[],'all');

    Validation(sc).ElapsedTime = toc(ScaleTimer);

    FileInfo = dir(ConsolidatedFile);

    Validation(sc).FileSizeGB = FileInfo.bytes/1e9;

    fprintf('\nScale %d validation completed.\n',sc);

    fprintf('Exact matches: %d/%d\n', ...
        Validation(sc).NumExactMatches, ...
        Validation(sc).NumMatrices);

    fprintf('Maximum absolute difference: %.16g\n', ...
        Validation(sc).GlobalMaxAbsDifference);

    fprintf('Consolidated file size: %.3f GB\n', ...
        Validation(sc).FileSizeGB);

    fprintf('Elapsed time: %.2f seconds\n', ...
        Validation(sc).ElapsedTime);

    clear M AOriginal AConsolidated
    clear WOriginal WConsolidated
end



%% 3. Global validation summary

Summary = table( ...
    [Validation.Scale].', ...
    RegionsPerScale(:), ...
    [Validation.NumMatrices].', ...
    [Validation.NumExactMatches].', ...
    [Validation.GlobalMaxAbsDifference].', ...
    [Validation.FileSizeGB].', ...
    [Validation.ElapsedTime].', ...
    'VariableNames',{ ...
        'Scale', ...
        'NumRegions', ...
        'NumMatrices', ...
        'NumExactMatches', ...
        'MaxAbsDifference', ...
        'FileSizeGB', ...
        'ElapsedTimeSeconds'});

fprintf('\n========================================\n');
fprintf('Global validation summary\n');
fprintf('========================================\n');

disp(Summary);

TotalMatrices = sum([Validation.NumMatrices]);

TotalExactMatches = sum([Validation.NumExactMatches]);

GlobalMaxAbsDifference = ...
    max([Validation.GlobalMaxAbsDifference]);

TotalFileSizeGB = sum([Validation.FileSizeGB]);

assert(TotalExactMatches == TotalMatrices, ...
    'Some structural matrices differ.');

assert(GlobalMaxAbsDifference == 0, ...
    'Nonzero numerical differences detected.');

fprintf('Total exact matches: %d/%d\n', ...
    TotalExactMatches,TotalMatrices);

fprintf('Global maximum absolute difference: %.16g\n', ...
    GlobalMaxAbsDifference);

fprintf('Total consolidated file size: %.3f GB\n', ...
    TotalFileSizeGB);

fprintf('Total elapsed time: %.2f seconds\n', ...
    toc(TotalTimer));

disp('All structural connectivity validation tests passed.');