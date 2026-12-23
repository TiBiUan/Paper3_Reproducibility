function [G] = GSPTB_ComputePopulationConsensusMask(A,idx,dist,hemiid,nbins)
% GSPTB_ComputePopulationConsensusMask - Compute a consensus topology.
%
% Syntax:
%   G = GSPTB_ComputePopulationConsensusMask(A,idx,dist,hemiid,nbins)
%
% Description:
%   Computes a binary population-representative structural
%   connectivity mask using distance-dependent consensus
%   thresholding.
%
%   Intrahemispheric and interhemispheric connections are
%   considered separately. Within each distance bin,
%   connections are selected according to their prevalence
%   across the selected participants.
%
% Inputs:
%   A      - Cell vector containing participant-specific
%            structural adjacency matrices of identical
%            dimensions.
%
%   idx    - Vector of indices identifying the participants
%            included in consensus estimation.
%
%   dist   - Symmetric NumRegions-by-NumRegions matrix of
%            nonnegative interregional distances.
%
%   hemiid - NumRegions-element vector of hemisphere labels:
%            1 for the left hemisphere and 2 for the right
%            hemisphere.
%
%   nbins  - Number of equally spaced distance bins.
%
% Outputs:
%   G      - Symmetric binary NumRegions-by-NumRegions
%            consensus mask with a zero diagonal.
%
% Notes:
%   - Connections are defined by strictly positive weights.
%   - Input adjacency matrices must be finite, symmetric
%     and nonnegative.
%   - Interregional distances must be strictly positive.
%   - Both hemisphere categories must contain connections
%     across the selected participants.
%   - The consensus mask approximately preserves the mean
%     individual connection density and distance distribution.
%   - Diagonal entries are excluded from the consensus mask.
%   - Participant indices must be unique.
%   - Population edge weights are estimated separately.
%
% Dependencies:
%   fcn_group_bins (Richard Betzel, 2018).
%
% See also:
%   GSPTB_ComputePopulationAverage
%   GSPTB_ComputePopulationAverageNonZero
%   GSPTB_ComputePopulationConnectome



    %% 1. Participant selection validation

    assert(iscell(A) && isvector(A) && ~isempty(A), ...
        'A must be a nonempty cell vector.');

    validateattributes(idx,{'numeric'}, ...
        {'vector','real','finite','nonempty', ...
         'integer','positive','<=',numel(A)});

    assert(numel(unique(idx)) == numel(idx), ...
        'Participant indices must be unique.');



    %% 2. Structural adjacency matrix validation

    NumRegions = size(A{idx(1)},1);

    for s = idx(:).'

        validateattributes(A{s},{'single','double'}, ...
            {'2d','real','finite','nonnegative', ...
             'size',[NumRegions,NumRegions]});

        assert(isequal(A{s},A{s}.'), ...
            'Structural adjacency matrices must be symmetric.');
    end



    %% 3. Distance matrix and hemisphere label validation

    validateattributes(dist,{'numeric'}, ...
        {'2d','real','finite','nonnegative', ...
         'size',[NumRegions,NumRegions]});

    assert(isequal(dist,dist.'), ...
        'The distance matrix must be symmetric.');

    assert(all(diag(dist) == 0), ...
        'The distance matrix must have a zero diagonal.');

    OffDiagonal = ~eye(NumRegions);

    assert(all(dist(OffDiagonal) > 0), ...
        'Interregional distances must be strictly positive.');

    validateattributes(hemiid,{'numeric'}, ...
        {'vector','real','finite','numel',NumRegions});

    hemiid = hemiid(:);

    assert(all(ismember(hemiid,[1,2])), ...
        'Hemisphere labels must be either 1 or 2.');

    assert(any(hemiid == 1) && any(hemiid == 2), ...
        'Both hemispheres must be represented.');

    validateattributes(nbins,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});



    %% 4. Selection of individual adjacency matrices

    A_Selected = cat(3,A{idx});



    %% 5. Hemisphere-specific connection validation

    Support = any(A_Selected > 0,3);

    InterHemisphere = hemiid ~= hemiid.';

    IntraHemisphere = hemiid == hemiid.';

    assert(any(Support & InterHemisphere,'all'), ...
        'No interhemispheric connections are present.');

    assert(any(Support & IntraHemisphere & OffDiagonal,'all'), ...
        'No intrahemispheric connections are present.');



    %% 6. Distance-dependent consensus mask

    G = fcn_group_bins(A_Selected,dist,hemiid,nbins);
end
