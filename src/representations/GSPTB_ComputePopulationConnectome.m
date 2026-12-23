function [A_Pop] = GSPTB_ComputePopulationConnectome( ...
    A,idx,PopulationMethod,dist,hemiid,nbins)
% GSPTB_ComputePopulationConnectome - Construct a population connectome.
%
% Syntax:
%   A_Pop = GSPTB_ComputePopulationConnectome( ...
%       A,idx,PopulationMethod)
%
%   A_Pop = GSPTB_ComputePopulationConnectome( ...
%       A,idx,PopulationMethod,dist,hemiid,nbins)
%
% Description:
%   Constructs a population-level structural adjacency matrix
%   from a selected subset of participants using one of four
%   combinations of topology and edge-weight estimation.
%
% Inputs:
%   A                - Cell vector containing participant-specific
%                      structural adjacency matrices of identical
%                      dimensions.
%
%   idx              - Vector of indices identifying the
%                      participants included in population
%                      connectome construction.
%
%   PopulationMethod - Population connectome construction method:
%
%                      1: AllEdges_AllValues
%                      2: AllEdges_NonZeroValues
%                      3: ConsensusEdges_AllValues
%                      4: ConsensusEdges_NonZeroValues
%
%   dist             - Matrix of interregional distances.
%
%   hemiid           - Vector of hemisphere labels.
%
%   nbins            - Number of distance bins used for
%                      consensus thresholding.
%
% Outputs:
%   A_Pop            - Population-level structural adjacency
%                      matrix.
%
% Notes:
%   - AllEdges retains the union of individual connections
%     for nonnegative adjacency matrices.
%   - ConsensusEdges uses distance-dependent consensus
%     thresholding to select connections.
%   - AllValues averages weights across all selected
%     participants, including zero-valued entries.
%   - NonZeroValues averages weights only across participants
%     exhibiting the corresponding connection.
%   - Diagonal entries are retained for Methods 1 and 2
%     and excluded for Methods 3 and 4.
%   - Geometrical inputs are only required for Methods 3 and 4.
%   - No additional normalization or symmetrization is performed.
%
% Dependencies:
%   GSPTB_ComputePopulationAverage
%   GSPTB_ComputePopulationAverageNonZero
%   GSPTB_ComputePopulationConsensusMask



    %% 1. Population construction method validation

    validateattributes(PopulationMethod,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',1,'<=',4});

    if PopulationMethod >= 3

        assert(nargin == 6, ...
            ['Consensus-based construction requires ' ...
             'dist, hemiid and nbins.']);
    end



    %% 2. Population connectome construction

    switch PopulationMethod

        case 1 % AllEdges_AllValues

            A_Pop = GSPTB_ComputePopulationAverage(A,idx);

        case 2 % AllEdges_NonZeroValues

            A_Pop = GSPTB_ComputePopulationAverageNonZero(A,idx);

        case 3 % ConsensusEdges_AllValues

            A_Pop = GSPTB_ComputePopulationAverage(A,idx);

            G = GSPTB_ComputePopulationConsensusMask( ...
                A,idx,dist,hemiid,nbins);

            A_Pop = A_Pop .* G;

        case 4 % ConsensusEdges_NonZeroValues

            A_Pop = GSPTB_ComputePopulationAverageNonZero(A,idx);

            G = GSPTB_ComputePopulationConsensusMask( ...
                A,idx,dist,hemiid,nbins);

            A_Pop = A_Pop .* G;
    end
end
