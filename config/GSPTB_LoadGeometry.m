function [Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root)
% GSPTB_LoadGeometry
%
% Load atlas-specific anatomical geometry, retain the regions specified
% in the configuration, and populate the derived atlas parameters.
%
% INPUTS
%   Cfg  : Configuration structure containing atlas parameters.
%          Cfg.Atlas.Scale specifies the Lausanne 2018 scale.
%          Cfg.Atlas.IsCortexOnly specifies whether to restrict the
%          analysis to cortical regions.
%          Cfg.Atlas.RegionIndices optionally specifies a subset of
%          regions in the complete parcellation.
%
%   Root : Path to the Inputs directory.
%
% OUTPUTS
%   Geometry : Geometry structure for the selected regions.
%              RegionIndices refers to the original atlas ordering.
%              CorticalIndices refers to the returned region ordering.
%
%   Cfg      : Updated configuration structure containing the derived
%              full-parcellation and selected-region descriptors.



    %% 1. Load full-parcellation geometry

    % Identify the scale-specific geometry file.
    FilePath = fullfile(Root, ...
        sprintf('Scale%d',Cfg.Atlas.Scale), ...
        'Geometry.mat');

    % Check file availability.
    if ~isfile(FilePath)
        error('GSPTB:MissingFile', ...
            'Required geometry file not found: %s',FilePath);
    end

    % Load geometry.
    Loaded = load(FilePath,'Geometry');

    if ~isfield(Loaded,'Geometry')
        error('GSPTB:MissingVariable', ...
            'Variable "Geometry" was not found in %s.',FilePath);
    end

    Geometry = Loaded.Geometry;

    % Check atlas scale.
    if Geometry.Scale ~= Cfg.Atlas.Scale
        error('GSPTB:ScaleMismatch', ...
            'Loaded geometry does not match the requested atlas scale.');
    end



    %% 2. Populate full-parcellation descriptors

    % Number of regions in the complete parcellation.
    Cfg.Atlas.NumRegionsFull = Geometry.NumRegions;

    % Cortical indices in the complete parcellation.
    Cfg.Atlas.CorticalIndices = Geometry.CorticalIndices(:)';



    %% 3. Determine the regions to retain

    if isfield(Cfg.Atlas,'RegionIndices') && ...
            ~isempty(Cfg.Atlas.RegionIndices)

        % Explicit regional selection.
        Idx = Cfg.Atlas.RegionIndices(:);

    elseif Cfg.Atlas.IsCortexOnly

        % Retain all cortical regions.
        Idx = Geometry.CorticalIndices(:);

    else

        % Retain all regions in the complete parcellation.
        Idx = Geometry.RegionIndices(:);
    end

    % Validate regional selection.
    validateattributes(Idx,{'numeric'}, ...
        {'vector','nonempty','real','finite','integer', ...
        'positive','<=',Geometry.NumRegions});

    % Check that each region is selected at most once.
    if numel(unique(Idx)) ~= numel(Idx)
        error('GSPTB:DuplicateRegions', ...
            'Selected region indices must be unique.');
    end

    % Check consistency with the cortical-only configuration.
    if Cfg.Atlas.IsCortexOnly && ...
            any(~Geometry.IsCortical(Idx))

        error('GSPTB:RegionMismatch', ...
            ['Non-cortical regions selected in ' ...
             'cortical-only configuration.']);
    end



    %% 4. Subset region-dependent geometry fields

    Geometry.RegionIndices = Geometry.RegionIndices(Idx);
    Geometry.RegionNames = Geometry.RegionNames(Idx);
    Geometry.RegionCoordinates = Geometry.RegionCoordinates(Idx,:);
    Geometry.RegionDistances = Geometry.RegionDistances(Idx,Idx);
    Geometry.HemiID = Geometry.HemiID(Idx);
    Geometry.IsCortical = Geometry.IsCortical(Idx);

    % Update descriptors of the selected geometry.
    Geometry.NumRegions = numel(Idx);
    Geometry.CorticalIndices = find(Geometry.IsCortical);



    %% 5. Populate selected-region descriptors

    % Indices of retained regions in the complete parcellation.
    Cfg.Atlas.RegionIndices = Geometry.RegionIndices(:)';

    % Number of retained regions.
    Cfg.Atlas.NumRegions = Geometry.NumRegions;

    

    %% 6. Populate atlas-dependent filtering parameters

    % Absolute spectral spans used in Layers 2-7.
    % The complete spectrum is always included.
    Cfg.Filtering.KValues = unique([ ...
        Cfg.Filtering.KMin:Cfg.Filtering.KStep: ...
        Cfg.Atlas.NumRegions,Cfg.Atlas.NumRegions]);
end