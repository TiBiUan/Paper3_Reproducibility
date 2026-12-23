function [A_Pop] = GSPTB_ComputePopulationAverageNonZero(A,idx)
% GSPTB_ComputePopulationAverageNonZero - Average nonzero edge weights.
%
% Syntax:
%   A_Pop = GSPTB_ComputePopulationAverageNonZero(A,idx)
%
% Description:
%   Computes the element-wise arithmetic mean of the nonzero
%   weights of structural adjacency matrices from a selected
%   subset of participants.
%
%   Each entry is averaged only across participants exhibiting
%   a strictly positive weight at that entry. Entries that are
%   zero in all selected participants remain zero.
%
% Inputs:
%   A     - Cell vector containing participant-specific
%           nonnegative adjacency matrices of identical
%           dimensions.
%
%   idx   - Vector of indices identifying the participants
%           included in the population average.
%
% Outputs:
%   A_Pop - Population-average adjacency matrix.
%
% Notes:
%   - Input adjacency matrices must contain finite,
%     nonnegative weights.
%   - Zero-valued entries do not contribute to the average.
%   - The resulting off-diagonal support corresponds to the
%     union of the selected individual off-diagonal supports.
%   - Diagonal entries are treated identically to all other
%     matrix entries.
%   - No normalization, thresholding or symmetrization is
%     performed.
%   - Participant indices must be unique.
%
% See also:
%   GSPTB_ComputePopulationAverage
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

    validateattributes(A_Selected,{'single','double'}, ...
        {'real','finite','nonnegative'});



    %% 3. Number of nonzero weights at each entry

    C = sum(A_Selected > 0,3);



    %% 4. Population averaging over nonzero weights

    A_Pop = sum(A_Selected,3)./C;

    % Entries absent in all selected participants remain zero.
    A_Pop(C == 0) = 0;
end
