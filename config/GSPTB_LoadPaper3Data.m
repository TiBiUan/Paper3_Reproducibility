function [Data] = GSPTB_LoadPaper3Data(Cfg,Root)
% GSPTB_LoadPaper3Data - Load and validate the input data for Paper 3.
%
% Syntax:
%   Data = GSPTB_LoadPaper3Data(Cfg,Root)
%
% Description:
%   Loads participant identifiers, familial information, behavioral
%   scores, framewise displacement and functional time courses.
%
%   Participants and brain regions are selected according to the
%   supplied configuration. Functional time courses are loaded from
%   the complete parcellation and restricted to the requested regions.
%
% Inputs:
%   Cfg  - Configuration structure returned by GSPTB_Paper3Config
%          and subsequently completed by GSPTB_LoadGeometry,
%          potentially adjusted for an alternative dataset.
%
%   Root - Path to the directory containing the input data.
%
% Outputs:
%   Data - Structure containing the selected participant identifiers,
%          familial information, family kernel, behavioral scores,
%          framewise displacement and functional time courses.
%          Also contains the numbers of selected participants and
%          brain regions.
%
% Notes:
%   - All participant-level input arrays must follow the same
%     participant ordering.
%   - Functional time courses must be provided as nested cell arrays:
%     X{s}{r} contains the time points-by-regions matrix for run r
%     of participant s.
%   - Functional regions must follow the ordering of the complete
%     parcellation specified in Cfg.Atlas.
%   - Framewise displacement is organized as time points-by-subjects-
%     by-acquisitions, with runs grouped by functional session in
%     the order specified in Cfg.Tasks.Names.
%   - This function does not perform temporal preprocessing,
%     frame censoring or spectral filtering.
%   - The original numerical precision of the functional time
%     courses is preserved.
%
% Dependencies:
%   GSPTB_IsSameFamily



    %% 1. Configuration and participant identifiers

    % Verify that the atlas configuration has been initialized.
    RequiredAtlasFields = {'NumRegionsFull','CorticalIndices', ...
        'RegionIndices','NumRegions'};

    if ~all(isfield(Cfg.Atlas,RequiredAtlasFields)) || ...
            isempty(Cfg.Atlas.RegionIndices)

        error('GSPTB:UninitializedAtlas', ...
            ['The atlas configuration must first be initialized ' ...
             'using GSPTB_LoadGeometry.']);
    end

    % Participant identifiers in the original input data.
    SubjectIndices = loadVariable( ...
        fullfile(Root,'Subject_Indices.mat'), ...
        'Subject_Indices');

    validateattributes(SubjectIndices,{'numeric'}, ...
        {'vector','nonempty','real','finite'});

    NumSubjectsFull = numel(SubjectIndices);

    % Verify that participant identifiers are unique.
    assert(numel(unique(SubjectIndices)) == NumSubjectsFull, ...
        'Participant identifiers must be unique.');

    % Indices of the participants selected for analysis.
    ToLoad = Cfg.Data.ToLoad;

    validateattributes(ToLoad,{'numeric'}, ...
        {'vector','nonempty','integer','positive', ...
         '<=',NumSubjectsFull});

    assert(numel(unique(ToLoad)) == numel(ToLoad), ...
        'Participant selection indices must be unique.');

    % Indices of the brain regions selected for analysis.
    RegionIndices = Cfg.Atlas.RegionIndices;

    validateattributes(RegionIndices,{'numeric'}, ...
        {'vector','nonempty','integer','positive', ...
         '<=',Cfg.Atlas.NumRegionsFull});

    assert(numel(unique(RegionIndices)) == numel(RegionIndices), ...
        'Region selection indices must be unique.');

    assert(numel(RegionIndices) == Cfg.Atlas.NumRegions, ...
        'The number of selected regions is inconsistent with Cfg.');

    % Store selected participant identifiers, regional indices
    % and data dimensions.
    Data.SubjectIndices = SubjectIndices(ToLoad);
    Data.RegionIndices = RegionIndices;
    Data.NumSubjects = numel(ToLoad);
    Data.NumRegions = numel(RegionIndices);



    %% 2. Familial relationships

    if Cfg.Data.UseFamilyStructure

        Parents = loadVariable( ...
            fullfile(Root,'Parents.mat'),'Parents');

        assert(size(Parents,1) == NumSubjectsFull, ...
            'Familial information does not match the participant count.');

        % Retain familial information for the selected participants.
        Data.Parents = Parents(ToLoad,:);

        % Construct the family kernel used for family-aware
        % cross-validation.
        Data.FamilyKernel = GSPTB_IsSameFamily(Data.Parents);

    else

        % No familial information is required for datasets
        % containing unrelated participants.
        Data.Parents = [];

        % Each participant is considered related only to themselves.
        Data.FamilyKernel = eye(Data.NumSubjects);
    end

    assert(isequal(size(Data.FamilyKernel), ...
        [Data.NumSubjects,Data.NumSubjects]), ...
        'Unexpected family kernel dimensions.');



    %% 3. Behavioral scores

    FactorScores = loadVariable( ...
        fullfile(Root,'Factor_Scores.mat'),'Factor_Scores');

    NumFactors = numel(Cfg.Behavior.Names);

    assert(isequal(size(FactorScores), ...
        [NumSubjectsFull,NumFactors]), ...
        'Behavioral score dimensions are inconsistent with Cfg.');

    assert(all(cellfun(@isvarname,Cfg.Behavior.Names)), ...
        'Behavioral target names must be valid MATLAB field names.');

    assert(numel(unique(Cfg.Behavior.Names)) == NumFactors, ...
        'Behavioral target names must be unique.');

    % Store each behavioral target in a separate structure field.
    for b = 1:NumFactors

        FactorName = Cfg.Behavior.Names{b};

        Data.FactorScores.(FactorName) = ...
            FactorScores(ToLoad,b);
    end



    %% 4. Functional acquisition configuration

    NumSessions = numel(Cfg.Tasks.Names);

    assert(NumSessions > 0, ...
        'At least one functional session must be specified.');

    assert(numel(Cfg.Tasks.NumRuns) == NumSessions, ...
        'The number of runs must be specified for each session.');

    assert(numel(Cfg.Tasks.NumTimePoints) == NumSessions, ...
        'The number of time points must be specified for each session.');

    validateattributes(Cfg.Tasks.NumRuns,{'numeric'}, ...
        {'vector','integer','positive','finite'});

    validateattributes(Cfg.Tasks.NumTimePoints,{'numeric'}, ...
        {'vector','integer','positive','finite'});

    assert(numel(unique(Cfg.Tasks.Names)) == NumSessions, ...
        'Functional session names must be unique.');

    NumAcquisitions = sum(Cfg.Tasks.NumRuns);



    %% 5. Framewise displacement

    % The current numeric FD representation requires the same
    % number of time points across all functional acquisitions.
    assert(all(Cfg.Tasks.NumTimePoints == ...
        Cfg.Tasks.NumTimePoints(1)), ...
        ['The current FD representation requires equal ' ...
         'acquisition lengths across sessions.']);

    FramewiseDisplacement = loadVariable( ...
        fullfile(Root,'FramewiseDisplacement.mat'), ...
        'FramewiseDisplacement');

    assert(size(FramewiseDisplacement,1) == ...
        Cfg.Tasks.NumTimePoints(1) && ...
        size(FramewiseDisplacement,2) == NumSubjectsFull && ...
        size(FramewiseDisplacement,3) == NumAcquisitions && ...
        ndims(FramewiseDisplacement) <= 3, ...
        'Unexpected framewise displacement dimensions.');

    % Retain FD time courses for the selected participants.
    Data.FramewiseDisplacement = ...
        FramewiseDisplacement(:,ToLoad,:);

    clear FramewiseDisplacement



    %% 6. Functional time courses

    % Directory containing the complete functional time courses
    % for the selected parcellation.
    ScaleDir = fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale));

    % Process one functional session at a time to limit
    % unnecessary memory usage.
    for t = 1:NumSessions

        TaskName = Cfg.Tasks.Names{t};

        % Expected variable and file names, e.g., X_REST1.mat.
        VariableName = ['X_',TaskName];

        assert(isvarname(VariableName), ...
            'Invalid functional session name: %s.',TaskName);

        X = loadVariable( ...
            fullfile(ScaleDir,[VariableName,'.mat']), ...
            VariableName);

        % Verify the original participant dimension.
        assert(iscell(X) && isvector(X) && ...
            numel(X) == NumSubjectsFull, ...
            'Unexpected participant organization for %s.',TaskName);

        % Retain the selected participants.
        X = X(ToLoad);

        % Validate and restrict the functional data to the
        % selected brain regions.
        for s = 1:Data.NumSubjects

            assert(iscell(X{s}) && isvector(X{s}) && ...
                numel(X{s}) == Cfg.Tasks.NumRuns(t), ...
                'Unexpected run count for %s, subject %d.', ...
                TaskName,s);

            for r = 1:Cfg.Tasks.NumRuns(t)

                % Functional time courses must be real numeric
                % matrices with the expected acquisition length
                % and complete parcellation dimension.
                validateattributes(X{s}{r},{'single','double'}, ...
                    {'2d','real','size', ...
                    [Cfg.Tasks.NumTimePoints(t), ...
                     Cfg.Atlas.NumRegionsFull]});

                % Select the requested regions without changing
                % numerical precision or temporal organization.
                X{s}{r} = X{s}{r}(:,RegionIndices);

            end

        end

        % Store the selected functional time courses.
        Data.(VariableName) = X;

        clear X
    end
end



function Value = loadVariable(FilePath,VariableName)
% loadVariable - Load a specified variable from a MAT-file.
%
% Provides informative error messages if the required file
% or variable is missing.

    if ~isfile(FilePath)

        error('GSPTB:MissingFile', ...
            'Required file not found: %s',FilePath);

    end

    Loaded = load(FilePath,VariableName);

    if ~isfield(Loaded,VariableName)

        error('GSPTB:MissingVariable', ...
            'Variable "%s" was not found in %s.', ...
            VariableName,FilePath);

    end

    Value = Loaded.(VariableName);
end
