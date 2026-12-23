function [PopSplits] = GSPTB_CreatePopulationSplits(Opts)
% GSPTB_CreatePopulationSplits - Generate nested population samples.
%
% Syntax:
%   PopSplits = GSPTB_CreatePopulationSplits(Opts)
%
% Description:
%   Generates repeated family-aware outer partitions and nested
%   Monte Carlo samples of increasing sizes within the retained
%   participants.
%
%   For each outer partition and Monte Carlo realization, the
%   retained participants are randomly ordered. Samples of
%   increasing sizes are extracted from the beginning of this
%   ordering, ensuring nested participant selection.
%
%   When possible, a second sample of equal size is extracted
%   from the end of the same ordering, providing two samples
%   with no participant overlap.
%
% Inputs:
%   Opts - Structure containing:
%
%       FamilyKernel    - N-by-N symmetric binary family kernel.
%
%       LeftOutFraction - Nominal fraction of participants
%                         assigned to the outer test set.
%
%       NumOuterSplits  - Number of repeated outer partitions.
%
%       NumMonteCarlo   - Number of Monte Carlo realizations
%                         per outer partition.
%
%       SampleSizes     - Vector of strictly increasing
%                         positive integer sample sizes.
%
% Outputs:
%   PopSplits - Structure containing:
%
%       Outer           - Structure array with one entry per
%                         outer partition, containing:
%
%           MonteCarlo  - Structure array with one entry per
%                         Monte Carlo realization, containing:
%
%               Order   - Random ordering of all retained
%                         participant indices.
%
%               SampleA - Cell array of nested participant
%                         samples of the requested sizes.
%
%               SampleB - Cell array of complementary nested
%                         samples, disjoint from SampleA at
%                         each corresponding sample size.
%                         Empty when two disjoint samples
%                         cannot be constructed.
%
%           Train       - Retained participant indices.
%
%           Test        - Held-out participant indices.
%
%           NumTrain    - Realized retained sample size.
%
%           NumTest     - Realized held-out sample size.
%
%       SampleSizes     - Requested sample sizes.
%
%       NumOuterSplits  - Number of outer partitions.
%
%       NumMonteCarlo   - Number of Monte Carlo realizations
%                         per outer partition.
%
%       LeftOutFraction - Nominal held-out fraction.
%
% Notes:
%   - All returned indices refer to the complete supplied cohort.
%   - Complete family groups are preserved during outer
%     partitioning.
%   - Monte Carlo sampling within the retained participants
%     is performed at the participant level, without additional
%     familial constraints.
%   - SampleA and SampleB are participant-disjoint whenever
%     SampleB is available, but may contain related participants.
%   - Samples are nested across increasing sample sizes within
%     each Monte Carlo realization.
%   - SampleB is available only when twice the requested sample
%     size does not exceed the retained sample size.
%   - Reproducibility depends on the externally controlled
%     random number generator state.
%
% Dependencies:
%   GSPTB_CreateSplit



    %% 1. Input validation and initialization

    NumSubjects = size(Opts.FamilyKernel,1);

    NumOuterSplits = Opts.NumOuterSplits;
    NumMonteCarlo = Opts.NumMonteCarlo;

    SampleSizes = Opts.SampleSizes;
    NumSampleSizes = numel(SampleSizes);

    validateattributes(Opts.LeftOutFraction, ...
        {'numeric'}, ...
        {'scalar','real','finite','>',0,'<',1});

    validateattributes(NumOuterSplits,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    validateattributes(NumMonteCarlo,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    validateattributes(SampleSizes,{'numeric'}, ...
        {'vector','real','finite','nonempty', ...
         'integer','positive'});

    assert(all(diff(SampleSizes) > 0), ...
        'SampleSizes must contain strictly increasing values.');

    % Determine nominal outer partition sizes.
    NumLeftOut = floor(Opts.LeftOutFraction*NumSubjects);

    NumTrain = NumSubjects - NumLeftOut;

    assert(NumLeftOut > 0 && NumTrain > 0, ...
        'Nominal outer partitions must be nonempty.');



    %% 2. Preallocation of output structures

    MonteCarloTemplate = struct();

    MonteCarloTemplate.Order = [];
    MonteCarloTemplate.SampleA = cell(1,NumSampleSizes);
    MonteCarloTemplate.SampleB = cell(1,NumSampleSizes);

    OuterTemplate = struct();

    OuterTemplate.MonteCarlo = repmat( ...
        MonteCarloTemplate,1,NumMonteCarlo);

    OuterTemplate.Train = [];
    OuterTemplate.Test = [];
    OuterTemplate.NumTrain = [];
    OuterTemplate.NumTest = [];

    PopSplits.Outer = repmat( ...
        OuterTemplate,1,NumOuterSplits);



    %% 3. Generation of outer partitions and nested samples

    for no = 1:NumOuterSplits


        %% 3.1. Family-aware outer partitioning

        [TrainIndices,TestIndices] = GSPTB_CreateSplit( ...
            NumTrain,NumLeftOut,Opts.FamilyKernel);

        NumTrainActual = numel(TrainIndices);
        NumTestActual = numel(TestIndices);

        assert(NumTestActual > 0, ...
            'The realized outer held-out test set is empty.');

        % Verify that all requested sample sizes are feasible.
        assert(all(SampleSizes <= NumTrainActual), ...
            ['Requested sample sizes cannot exceed the ' ...
             'realized number of retained participants.']);


        %% 3.2. Monte Carlo sampling

        for nm = 1:NumMonteCarlo

            % Randomly order the retained participants.
            Permutation = randperm(NumTrainActual);

            Order = TrainIndices(Permutation);

            % Store indices relative to the complete cohort.
            PopSplits.Outer(no).MonteCarlo(nm).Order = Order;

            % Generate nested samples of increasing sizes.
            for nn = 1:NumSampleSizes

                N = SampleSizes(nn);

                % Extract Sample A from the beginning of
                % the randomized participant ordering.
                PopSplits.Outer(no).MonteCarlo(nm). ...
                    SampleA{nn} = Order(1:N);

                % Extract Sample B from the end of the same
                % ordering when two disjoint samples are
                % feasible.
                if 2*N <= NumTrainActual

                    PopSplits.Outer(no).MonteCarlo(nm). ...
                        SampleB{nn} = Order(end-N+1:end);

                else

                    % No disjoint second sample is available.
                    PopSplits.Outer(no).MonteCarlo(nm). ...
                        SampleB{nn} = [];
                end
            end
        end


        %% 3.3. Storage of outer partition metadata

        PopSplits.Outer(no).Train = TrainIndices;
        PopSplits.Outer(no).Test = TestIndices;

        PopSplits.Outer(no).NumTrain = NumTrainActual;
        PopSplits.Outer(no).NumTest = NumTestActual;
    end


    
    %% 4. Storage of sampling parameters

    PopSplits.SampleSizes = SampleSizes;

    PopSplits.NumOuterSplits = NumOuterSplits;

    PopSplits.NumMonteCarlo = NumMonteCarlo;

    PopSplits.LeftOutFraction = Opts.LeftOutFraction;
end
