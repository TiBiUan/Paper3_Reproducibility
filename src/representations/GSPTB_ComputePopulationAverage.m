function [A_Pop] = GSPTB_ComputePopulationAverage(A,idx)
% GSPTB_ComputePopulationAverage - Compute a population-average connectome.
%
% Syntax:
%   A_Pop = GSPTB_ComputePopulationAverage(A,idx)
%
% Description:
%   Computes the element-wise arithmetic mean of the structural
%   adjacency matrices of a selected subset of participants.
%   All entries, including zero-valued entries, contribute to
%   the average.
%
% Inputs:
%   A     - Cell vector containing participant-specific
%           adjacency matrices of identical dimensions.
%
%   idx   - Vector of indices identifying the participants
%           included in the population average.
%
% Outputs:
%   A_Pop - Population-average adjacency matrix.
%
% Notes:
%   - Zero-valued entries contribute to the average.
%   - For nonnegative adjacency matrices, the resulting
%     off-diagonal support corresponds to the union of the
%     selected individual off-diagonal supports.
%   - Diagonal entries are treated identically to all other
%     matrix entries.
%   - No normalization, thresholding or symmetrization is
%     performed.
%   - Participant indices must be unique.
%
% See also:
%   GSPTB_ComputePopulationAverageNonZero
%   GSPTB_ComputePopulationConnectome



    %% 1. Input validation

    assert(iscell(A) && isvector(A) && ~isempty(A), ...
        'A must be a nonempty cell vector.');

    validateattributes(idx,{'numeric'}, ...
        {'vector','real','finite','nonempty', ...
         'integer','positive','<=',numel(A)});

    assert(numel(unique(idx)) == numel(idx), ...
        'Participant indices must be unique.');



    %% 2. Selection of individual adjacency matrices

    A_Selected = cat(3,A{idx});



    %% 3. Population averaging

    A_Pop = mean(A_Selected,3);
end
