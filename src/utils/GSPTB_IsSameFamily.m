function [K] = GSPTB_IsSameFamily(Parents)
% GSPTB_IsSameFamily - Identify participants sharing parental identifiers.
%
% Syntax:
%   K = GSPTB_IsSameFamily(Parents)
%
% Description:
%   Constructs a symmetric binary matrix indicating whether pairs of
%   participants share at least one parental identifier.
%
%   Both full siblings and half-siblings are identified, irrespective
%   of the ordering of parental identifiers within each row.
%
% Inputs:
%   Parents - N-by-P array of parental identifiers, where N is the
%             number of participants and P is the number of parental
%             identifiers provided per participant (typically two).
%
% Outputs:
%   K       - N-by-N symmetric binary matrix, stored in double
%             precision. K(i,j) equals 1 if participants i and j
%             share at least one parental identifier, and 0 otherwise.
%
% Notes:
%   - Parental identifiers must be consistent across participants.
%   - Shared placeholders for missing parental identifiers should
%     not be used, as they may induce spurious family relationships.
%   - The function identifies directly shared parental identifiers,
%     rather than complete family groups. Transitive relationships
%     can subsequently be identified using connected components.
%   - With valid parental identifiers, the diagonal entries of K
%     are equal to 1.
%
% Dependencies:
%   None.



    %% 1. Initialization

    % Number of participants.
    NumSubjects = size(Parents,1);

    % Preallocate the binary family kernel.
    K = zeros(NumSubjects,NumSubjects);



    %% 2. Identification of shared parental identifiers

    % Exploit symmetry by evaluating only the upper triangular
    % portion of the matrix, including the diagonal.
    for s1 = 1:NumSubjects
        for s2 = s1:NumSubjects

            % Determine whether the two participants share at
            % least one parental identifier.
            IsSameFamily = any(ismember( ...
                Parents(s1,:),Parents(s2,:)));

            % Populate both symmetric entries.
            K(s1,s2) = IsSameFamily;
            K(s2,s1) = IsSameFamily;
        end
    end
end
