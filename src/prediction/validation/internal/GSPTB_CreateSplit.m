function [idx1,idx2,le,le2] = GSPTB_CreateSplit(n1,n2,K_Family)
% GSPTB_CreateSplit - Generate two family-aware participant partitions.
%
% Syntax:
%   [idx1,idx2] = GSPTB_CreateSplit(n1,n2,K_Family)
%   [idx1,idx2,le,le2] = GSPTB_CreateSplit(n1,n2,K_Family)
%
% Description:
%   Randomly partitions participants into two non-overlapping sets
%   while ensuring that complete family groups remain together.
%
%   Participants are initially randomly ordered. Complete family
%   groups, identified as connected components of the family kernel,
%   are progressively assigned to the first partition until its
%   requested size is reached or exceeded. Remaining participants
%   form the second partition.
%
% Inputs:
%   n1       - Requested number of participants in the first
%              partition.
%
%   n2       - Nominal number of participants in the second
%              partition.
%
%   K_Family - N-by-N symmetric binary family kernel, where
%              N = n1+n2. Nonzero off-diagonal entries indicate
%              direct familial relationships.
%
% Outputs:
%   idx1     - Row vector containing the indices of participants
%              assigned to the first partition, in ascending order.
%
%   idx2     - Row vector containing the indices of participants
%              assigned to the second partition, in their original
%              randomized order.
%
%   le       - Progressive size of the first partition after each
%              complete family assignment.
%
%   le2      - Progressive number of remaining participants after
%              each complete family assignment.
%
% Notes:
%   - The realized size of the first partition may exceed n1
%     because complete family groups are assigned together.
%   - Family groups are defined through connected components,
%     accounting for both direct and transitive relationships.
%   - Randomization occurs at the participant level rather than
%     at the family-group level.
%   - Reproducibility depends on the random number generator
%     state, which should be controlled externally when needed.
%   - An identity family kernel can be supplied when no familial
%     constraints are required.
%   - The second partition may be smaller than requested, or
%     potentially empty, because family groups are indivisible.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.



    %% 1. Input validation and initialization

    validateattributes(n1,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    validateattributes(n2,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    NumSubjects = n1+n2;

    validateattributes(K_Family,{'numeric','logical'}, ...
        {'2d','real','finite','size',[NumSubjects,NumSubjects]});

    assert(isequal(K_Family,K_Family.'), ...
        'The family kernel must be symmetric.');

    assert(all(K_Family(:) == 0 | K_Family(:) == 1), ...
        'The family kernel must be binary.');

    % Generate a random ordering of all participants.
    RemainingIndices = randperm(NumSubjects);

    % Retain the initial ordering for the second partition.
    InitialIndices = RemainingIndices;



    %% 2. Identification of complete family groups

    % Connected components account for both direct and
    % transitive familial relationships.
    G = graph(K_Family);

    FamilyIndices = conncomp(G);



    %% 3. Construction of the first partition

    idx1 = [];

    % Preallocate diagnostic outputs. At most n1 complete
    % family assignments are required.
    le = zeros(1,n1);
    le2 = zeros(1,n1);

    i = 0;

    while numel(idx1) < n1

        i = i+1;

        % Select the next participant in the random ordering.
        Candidate = RemainingIndices(1);

        % Identify all participants in the same family group.
        CandidateFamily = FamilyIndices(Candidate);

        FamilyMembers = find(FamilyIndices == CandidateFamily);

        % Assign the complete family to the first partition.
        % Retain the original ascending ordering convention.
        idx1 = unique([idx1,FamilyMembers]);

        % Remove assigned participants from the candidate pool.
        RemainingIndices(ismember( ...
            RemainingIndices,FamilyMembers)) = [];

        % Record the progressive partition sizes.
        le(i) = numel(idx1);
        le2(i) = numel(RemainingIndices);

    end

    % Retain only the diagnostic entries actually populated.
    le = le(1:i);
    le2 = le2(1:i);



    %% 4. Construction of the second partition

    % Assign all remaining participants to the second partition,
    % preserving their initial randomized ordering.
    idx2 = InitialIndices(~ismember(InitialIndices,idx1));
end
