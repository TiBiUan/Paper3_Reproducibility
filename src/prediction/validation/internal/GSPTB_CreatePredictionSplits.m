function [PredSplits] = GSPTB_CreatePredictionSplits(PredOpts)
% GSPTB_CreatePredictionSplits - Generate nested family-aware prediction splits.
%
% Syntax:
%   PredSplits = GSPTB_CreatePredictionSplits(PredOpts)
%
% Description:
%   Generates repeated outer training/test partitions and nested
%   inner cross-validation folds while preserving complete family
%   groups.
%
%   Outer partitions are generated through randomized participant
%   sampling, subject to familial constraints. Within each outer
%   training set, complete family groups are allocated to
%   approximately balanced inner validation folds.
%
% Inputs:
%   PredOpts - Structure containing:
%
%       FamilyKernel    - N-by-N symmetric binary family kernel.
%
%       LeftOutFraction - Nominal fraction of participants assigned
%                         to the outer held-out test set.
%
%       NumOuterSplits  - Number of repeated outer partitions.
%
%       NumInnerFolds   - Number of inner cross-validation folds.
%
% Outputs:
%   PredSplits - Structure containing:
%
%       leftout - Cell array containing the held-out test indices
%                 for each outer split.
%
%       tt      - Cell array containing the training indices for
%                 each outer split.
%
%       test    - Nested cell array containing the validation
%                 indices for each inner fold of each outer split.
%
%       train   - Nested cell array containing the training
%                 indices for each inner fold of each outer split.
%
% Notes:
%   - All returned indices refer to the complete supplied cohort,
%     rather than to positions within an outer training set.
%   - Outer partition sizes may deviate from their nominal values
%     because complete family groups are indivisible.
%   - Inner validation folds are approximately balanced and
%     mutually exclusive within each outer training set.
%   - Outer held-out participants are excluded from all inner
%     training and validation folds of the corresponding split.
%   - Outer and inner partitions are generated sequentially for
%     each outer split.
%   - Reproducibility depends on the externally controlled random
%     number generator state.
%   - An identity family kernel can be supplied when no familial
%     constraints are required.
%
% Dependencies:
%   GSPTB_CreateSplit
%   GSPTB_CreateInnerPredictionSplits



    %% 1. Input validation and initialization

    NumSubjects = size(PredOpts.FamilyKernel,1);

    NumOuterSplits = PredOpts.NumOuterSplits;
    NumInnerFolds = PredOpts.NumInnerFolds;

    validateattributes(PredOpts.LeftOutFraction, ...
        {'numeric'}, ...
        {'scalar','real','finite','>',0,'<',1});

    validateattributes(NumOuterSplits,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    validateattributes(NumInnerFolds,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',2});

    % Determine nominal outer partition sizes.
    NumLeftOut = floor(PredOpts.LeftOutFraction*NumSubjects);

    NumTrain = NumSubjects - NumLeftOut;

    assert(NumLeftOut > 0 && NumTrain > 0, ...
        'Nominal outer partitions must be nonempty.');

    % Preallocate the output structure.
    PredSplits.leftout = cell(1,NumOuterSplits);
    PredSplits.tt = cell(1,NumOuterSplits);
    PredSplits.test = cell(1,NumOuterSplits);
    PredSplits.train = cell(1,NumOuterSplits);

    

    %% 2. Generation of nested prediction partitions

    for no = 1:NumOuterSplits


        %% 2.1. Outer training and held-out test sets

        [PredSplits.tt{no},PredSplits.leftout{no}] = ...
            GSPTB_CreateSplit( ...
                NumTrain,NumLeftOut,PredOpts.FamilyKernel);

        % Ensure that familial constraints have not exhausted
        % the held-out test set.
        assert(~isempty(PredSplits.leftout{no}), ...
            'The realized outer held-out test set is empty.');


        %% 2.2. Inner cross-validation folds

        % Restrict the family kernel to outer training subjects.
        TrainIndices = PredSplits.tt{no};

        FamilyKernel_Train = PredOpts.FamilyKernel( ...
            TrainIndices,TrainIndices);

        % Generate balanced, family-aware inner folds.
        InnerSplits = GSPTB_CreateInnerPredictionSplits( ...
            FamilyKernel_Train,PredOpts);


        %% 2.3. Mapping to complete cohort indices

        PredSplits.test{no} = cell(1,NumInnerFolds);
        PredSplits.train{no} = cell(1,NumInnerFolds);

        for k = 1:NumInnerFolds

            % Map local validation indices to cohort indices.
            PredSplits.test{no}{k} = ...
                TrainIndices(InnerSplits.idx_test{k});

            % Map local training indices to cohort indices.
            PredSplits.train{no}{k} = ...
                TrainIndices(InnerSplits.idx_train{k});
        end
    end
end