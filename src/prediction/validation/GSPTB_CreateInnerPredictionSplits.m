function [InnerSplits] = GSPTB_CreateInnerPredictionSplits(FamilyKernel_Train,PredOpts)
% GSPTB_CreateInnerPredictionSplits - Generate family-aware inner folds.
%
% Syntax:
%   InnerSplits = GSPTB_CreateInnerPredictionSplits( ...
%       FamilyKernel_Train,PredOpts)
%
% Description:
%   Generates mutually exclusive, approximately balanced inner
%   validation folds while preserving complete family groups.
%
%   Family groups are identified as connected components of the
%   supplied family kernel. Groups are ordered by decreasing size,
%   with random tie-breaking between groups of equal size, and
%   progressively assigned to the currently smallest fold.
%
%   For each inner fold, the participants assigned to that fold
%   form the validation set, while all remaining participants
%   form the training set.
%
% Inputs:
%   FamilyKernel_Train - N-by-N symmetric binary family kernel
%                        restricted to the outer training set.
%
%   PredOpts           - Structure containing:
%
%       NumInnerFolds  - Number of inner cross-validation folds.
%
% Outputs:
%   InnerSplits        - Structure containing:
%
%       idx_test       - Cell array containing the validation
%                        indices for each inner fold.
%
%       idx_train      - Cell array containing the training
%                        indices for each inner fold.
%
% Notes:
%   - Returned indices are local to the outer training set.
%   - Every participant belongs to exactly one validation fold.
%   - Complete family groups remain together in all folds.
%   - Fold sizes may differ because families are indivisible.
%   - Ties between equally sized family groups are resolved
%     randomly.
%   - Ties between equally populated folds are resolved by
%     selecting the first fold with the minimum size.
%   - Reproducibility depends on the externally controlled
%     random number generator state.
%   - An identity family kernel can be supplied when no
%     familial constraints are required.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.



    %% 1. Input validation and initialization

    NumSubjects = size(FamilyKernel_Train,1);

    NumInnerFolds = PredOpts.NumInnerFolds;

    validateattributes(FamilyKernel_Train, ...
        {'numeric','logical'}, ...
        {'2d','real','finite','nonempty', ...
         'size',[NumSubjects,NumSubjects]});

    assert(isequal(FamilyKernel_Train,FamilyKernel_Train.'), ...
        'The family kernel must be symmetric.');

    assert(all(FamilyKernel_Train(:) == 0 | ...
               FamilyKernel_Train(:) == 1), ...
        'The family kernel must be binary.');

    validateattributes(NumInnerFolds,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',2});



    %% 2. Identification of complete family groups

    % Connected components account for direct and transitive
    % familial relationships.
    G = graph(FamilyKernel_Train);

    FamilyIndices = conncomp(G);

    Families = unique(FamilyIndices);

    NumFamilies = numel(Families);

    % Every validation fold must contain at least one family.
    assert(NumInnerFolds <= NumFamilies, ...
        ['The number of inner folds cannot exceed the ' ...
         'number of independent family groups.']);



    %% 3. Ordering of family groups

    % Determine the number of participants in each family.
    FamilySizes = zeros(NumFamilies,1);

    for f = 1:NumFamilies

        FamilySizes(f) = sum(FamilyIndices == Families(f));
    end

    % Order families by decreasing size, with random
    % tie-breaking between families of equal size.
    RandomTieBreaker = rand(NumFamilies,1);

    [~,Order] = sortrows( ...
        [-FamilySizes,RandomTieBreaker],[1,2]);



    %% 4. Allocation of complete families to inner folds

    % Number of participants currently assigned to each fold.
    FoldSize = zeros(NumInnerFolds,1);

    % Fold membership of each family.
    FamilyFold = zeros(NumFamilies,1);

    for fam = 1:NumFamilies

        % Select the next family in the prescribed ordering.
        f = Order(fam);

        % Assign the family to the currently smallest fold.
        % MATLAB selects the first minimum in case of ties.
        [~,k] = min(FoldSize);

        FamilyFold(f) = k;

        FoldSize(k) = FoldSize(k) + FamilySizes(f);
    end



    %% 5. Construction of training and validation indices

    InnerSplits.idx_test = cell(1,NumInnerFolds);
    InnerSplits.idx_train = cell(1,NumInnerFolds);

    for k = 1:NumInnerFolds

        % Identify families assigned to the validation fold.
        ValidationFamilies = Families(FamilyFold == k);

        % Determine validation membership at the participant
        % level.
        IsValidation = ismember( ...
            FamilyIndices,ValidationFamilies);

        % Return local indices within the outer training set.
        InnerSplits.idx_test{k} = find(IsValidation);

        InnerSplits.idx_train{k} = find(~IsValidation);
    end
end
