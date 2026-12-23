function Stats = Paper3_SummarizeStructureFunction(Archive)
% Paper3_SummarizeStructureFunction
%
% Syntax
% ------
%   Stats = Paper3_SummarizeStructureFunction(Archive)
%
% Description
% -----------
%   Summarize participant-level structural and functional
%   representational similarities for Paper 3, Layers 2-5.
%
%   Pointwise summaries reproduce the historical
%   aggregation across finite participant observations.
%
%   Additional scalar descriptors summarize harmonic-wise
%   similarities and normalized spectral AUCs.
%
% Inputs
% ------
%   Archive
%       Scalar structure containing Out, Cfg and Metadata,
%       as saved by Script_CompareSF.
%
% Outputs
% -------
%   Stats
%       Structure containing:
%
%       Metadata
%           Analysis and aggregation conventions.
%
%       ConfigurationMetadata
%           Table identifying the alternative conditions.
%
%       ProjectorLow, ProjectorHigh, Hungarian, Functional
%           Pointwise Mean, SD, SEM and NumValid arrays.
%
%       Coverage
%           Participant coverage and, for Layer 3,
%           verified outer-test appearance counts.
%
%       Scalar
%           Participant-level scalar similarities and
%           their across-participant summaries.
%
%       Summary
%           Tabular scalar similarity summaries.
%
% Notes
% -----
%   - Participants contribute equally to all summaries.
%   - Layer 3 inputs have already been averaged within
%     participants across outer-test appearances.
%   - Pointwise summaries exclude nonfinite observations.
%   - SD uses sample normalization and is undefined when
%     fewer than two observations are available.
%   - SEM is descriptive and does not account for family
%     structure or shared population harmonic bases.
%   - Scalar descriptors require complete finite support.
%   - No interpolation or missing-value imputation occurs.
%   - Terminal high-frequency projector similarities are
%     undefined and excluded from scalar integration.
%   - Terminal high-pass FC similarities are retained.
%   - FC similarities remain signed Pearson correlations.
%   - Archive configuration ordering is preserved.
%   - All aggregation is performed in double precision.
%   - No inferential statistical tests are performed.
%
% Dependencies
% ------------
%   GSPTB_ComputeNormalizedAUC
%
% See also
% --------
%   Script_CompareSF
%   GSPTB_CompareHarmonicBases
%   GSPTB_ComputeFCSimilarity
%   GSPTB_ComputeNormalizedAUC



    %% 1. Validate the input archive
    
    Info = ValidateArchive(Archive);
    
    Out = Archive.Out;
    
    Meta = Archive.Metadata;
    
    Spec = Meta.Specification;
    
    S = Info.NumSubjects;
    
    R = Info.NumRegions;
    
    C = Info.NumConfigurations;
    
    K = Info.KValues;
    
    NK = numel(K);
    
    HighValid = K < R;
    
    NH = nnz(HighValid);
    
    
    
    %% 2. Spectral coordinates and configuration metadata
    
    X = K/R;
    
    KLow = K;
    
    KHigh = R-K;
    
    XLow = KLow/R;
    
    XHigh = KHigh/R;
    
    HarmonicIndices = (1:R)';
    
    ConditionNames = Spec.ConditionNames(:)';
    
    SessionNames = Meta.SessionNames(:)';
    
    DirectionNames = Meta.DirectionNames(:)';
    
    ConfigurationMetadata = CreateConfigurationMetadata( ...
        Meta);
    
    
    
    %% 3. Pointwise representational similarity summaries
    
    ProjectorLow = SummarizeParticipants( ...
        Out.ProjectorLow,[NK,C]);
    
    ProjectorHigh = SummarizeParticipants( ...
        Out.ProjectorHigh,[NK,C]);
    
    Hungarian = SummarizeParticipants( ...
        Out.HungarianPerHarmonic,[R,C]);
    
    Functional = SummarizeParticipants( ...
        Out.FCSimilarity,[2,2,NK,C]);
    
    
    
    %% 4. Participant coverage
    
    Coverage = struct();
    
    Coverage.NumSubjects = S;
    
    Coverage.NumObserved = nnz(Info.Observed);
    
    Coverage.NumUnobserved = nnz(~Info.Observed);
    
    Coverage.FractionObserved = ...
        Coverage.NumObserved/S;
    
    Coverage.Observed = Info.Observed;
    
    Coverage.ObservedSubjectIndices = ...
        Info.SubjectIndices(Info.Observed);
    
    Coverage.UnobservedSubjectIndices = ...
        Info.SubjectIndices(~Info.Observed);
    
    Coverage.TestAppearanceCount = ...
        Info.TestAppearanceCount;
    
    Coverage.NumOuterSplits = Info.NumOuterSplits;
    
    Coverage.MinTestAppearances = [];
    
    Coverage.MaxTestAppearances = [];
    
    Coverage.MeanTestAppearances = [];
    
    Coverage.MeanObservedTestAppearances = [];
    
    if Meta.Layer == 3
    
        Count = Info.TestAppearanceCount(:,1);
    
        Coverage.MinTestAppearances = min(Count);
    
        Coverage.MaxTestAppearances = max(Count);
    
        Coverage.MeanTestAppearances = mean(Count);
    
        Coverage.MeanObservedTestAppearances = ...
            mean(Count(Info.Observed));
    end
    
    
    
    %% 5. Participant-level scalar descriptors
    
    
    %% 5.1. Descriptor metadata
    
    DescriptorNames = { ...
        'HungarianMean', ...
        'ProjectorLowAUC', ...
        'ProjectorHighAUC', ...
        'REST1_Low_FCAUC', ...
        'REST1_High_FCAUC', ...
        'REST2_Low_FCAUC', ...
        'REST2_High_FCAUC'};
    
    DescriptorMethods = { ...
        'ArithmeticMean', ...
        'NormalizedAUC', ...
        'NormalizedAUC', ...
        'NormalizedAUC', ...
        'NormalizedAUC', ...
        'NormalizedAUC', ...
        'NormalizedAUC'};
    
    DescriptorCoordinates = { ...
        'HarmonicIndex', ...
        'LowSpectralFraction', ...
        'HighSpectralFraction', ...
        'SpectralFraction', ...
        'SpectralFraction', ...
        'SpectralFraction', ...
        'SpectralFraction'};
    
    NumDescriptors = numel(DescriptorNames);
    
    NumSpectralPositions = [R;NK;NH;repmat(NK,4,1)];
    
    IntegrationBounds = nan(NumDescriptors,2);
    
    if NK >= 2
    
        IntegrationBounds(2,:) = ...
            [XLow(1),XLow(end)];
    
        IntegrationBounds(4:7,:) = ...
            repmat([X(1),X(end)],4,1);
    end
    
    % The complementary dimension decreases with K.
    % Reverse both coordinates and observations for AUC.
    
    XHighIncreasing = flipud(XHigh(HighValid));
    
    if NH >= 2
    
        IntegrationBounds(3,:) = ...
            [XHighIncreasing(1),XHighIncreasing(end)];
    end
    
    
    %% 5.2. Initialize participant-level descriptors
    
    ParticipantValues = nan(S,NumDescriptors,C);
    
    
    %% 5.3. Harmonic-wise Hungarian similarity
    
    Y = double(Out.HungarianPerHarmonic);
    
    Complete = all(isfinite(Y),2);
    
    Current = mean(Y,2);
    
    Current(~Complete) = NaN;
    
    ParticipantValues(:,1,:) = Current;
    
    
    %% 5.4. Low-frequency projector similarity
    
    ParticipantValues(:,2,:) = ...
        ComputeCompleteAUC(XLow,Out.ProjectorLow,S,C);
    
    
    %% 5.5. High-frequency projector similarity
    
    Y = Out.ProjectorHigh(:,HighValid,:);
    
    Y = flip(Y,2);
    
    ParticipantValues(:,3,:) = ...
        ComputeCompleteAUC(XHighIncreasing,Y,S,C);
    
    
    %% 5.6. Functional connectivity similarity
    
    DescriptorIndex = 4;
    
    for session = 1:2
    
        for direction = 1:2
    
            Y = reshape( ...
                Out.FCSimilarity(:,session,direction,:,:), ...
                S,NK,C);
    
            ParticipantValues(:,DescriptorIndex,:) = ...
                ComputeCompleteAUC(X,Y,S,C);
    
            DescriptorIndex = DescriptorIndex+1;
        end
    end
    
    
    %% 5.7. Across-participant scalar summaries
    
    Scalar = SummarizeParticipants( ...
        ParticipantValues,[NumDescriptors,C]);
    
    Scalar.DescriptorNames = DescriptorNames;
    
    Scalar.DescriptorMethods = DescriptorMethods;
    
    Scalar.DescriptorCoordinates = DescriptorCoordinates;
    
    Scalar.ParticipantValues = ParticipantValues;
    
    Scalar.IntegrationBounds = IntegrationBounds;
    
    Scalar.NumSpectralPositions = NumSpectralPositions;
    
    
    
    %% 6. Tabular scalar summaries
    
    NumRows = C*NumDescriptors;
    
    ConfigurationIndex = zeros(NumRows,1);
    
    ConfigurationName = strings(NumRows,1);
    
    DescriptorIndex = zeros(NumRows,1);
    
    Descriptor = strings(NumRows,1);
    
    Method = strings(NumRows,1);
    
    Coordinate = strings(NumRows,1);
    
    NumPositions = zeros(NumRows,1);
    
    IntegrationMin = nan(NumRows,1);
    
    IntegrationMax = nan(NumRows,1);
    
    Mean = nan(NumRows,1);
    
    SD = nan(NumRows,1);
    
    SEM = nan(NumRows,1);
    
    NumValid = zeros(NumRows,1);
    
    row = 0;
    
    for c = 1:C
    
        for q = 1:NumDescriptors
    
            row = row+1;
    
            ConfigurationIndex(row) = c;
    
            ConfigurationName(row) = ...
                string(ConditionNames{c});
    
            DescriptorIndex(row) = q;
    
            Descriptor(row) = string(DescriptorNames{q});
    
            Method(row) = string(DescriptorMethods{q});
    
            Coordinate(row) = ...
                string(DescriptorCoordinates{q});
    
            NumPositions(row) = NumSpectralPositions(q);
    
            IntegrationMin(row) = IntegrationBounds(q,1);
    
            IntegrationMax(row) = IntegrationBounds(q,2);
    
            Mean(row) = Scalar.Mean(q,c);
    
            SD(row) = Scalar.SD(q,c);
    
            SEM(row) = Scalar.SEM(q,c);
    
            NumValid(row) = Scalar.NumValid(q,c);
        end
    end
    
    Summary = struct();
    
    Summary.ScalarSimilarity = table( ...
        ConfigurationIndex,ConfigurationName, ...
        DescriptorIndex,Descriptor,Method,Coordinate, ...
        NumPositions,IntegrationMin,IntegrationMax, ...
        Mean,SD,SEM,NumValid);
    
    
    
    %% 7. Analysis metadata
    
    Metadata = struct();
    
    Metadata.FormatVersion = 1;
    
    Metadata.SourceFormatVersion = Meta.FormatVersion;
    
    Metadata.Layer = Meta.Layer;
    
    Metadata.LayerName = Spec.Description;
    
    Metadata.AtlasScale = Archive.Cfg.Atlas.Scale;
    
    Metadata.IsCortexOnly = Archive.Cfg.Atlas.IsCortexOnly;
    
    Metadata.NumSubjects = S;
    
    Metadata.NumRegions = R;
    
    Metadata.NumConfigurations = C;
    
    Metadata.NumCutoffs = NK;
    
    Metadata.NumHighProjectorCutoffs = NH;
    
    Metadata.NumScalarDescriptors = NumDescriptors;
    
    Metadata.ReferenceProperty = Meta.ReferenceProperty;
    
    Metadata.ReferencePropertyName = ...
        'NormalizedFiberDensity';
    
    Metadata.ReferenceGraphOperator = ...
        Meta.ReferenceGraphOperator;
    
    Metadata.HungarianReferenceOrder = ...
        Meta.HungarianReferenceOrder;
    
    Metadata.FCMask = Meta.FCMask;
    
    Metadata.ScrubbingThreshold = ...
        Meta.ScrubbingThreshold;
    
    Metadata.RetainTerminalHighFC = ...
        Meta.RetainTerminalHighFC;
    
    Metadata.ValidationMode = Meta.ValidationMode;
    
    Metadata.ConfigurationOrdering = 'Archive';
    
    Metadata.AggregationPrecision = 'double';
    
    Metadata.ParticipantWeighting = 'Equal';
    
    Metadata.PointwiseMissingness = ...
        'Available finite observations';
    
    Metadata.ScalarMissingness = ...
        'Complete prescribed support';
    
    Metadata.ScalarAggregationOrder = ...
        'Participant first, cohort second';
    
    Metadata.StandardDeviationNormalization = 'N-1';
    
    Metadata.SEMIsInferential = false;
    
    Metadata.InferentialTestsPerformed = false;
    
    Metadata.ScalarDescriptorsAreHistorical = false;
    
    Metadata.IntegrationConvention = ...
        'Normalized AUC over actual spectral fractions';
    
    Metadata.HighProjectorIntegrationConvention = ...
        'Increasing complementary spectral fraction';
    
    Metadata.FCIntegrationConvention = ...
        'Original spectral cutoff fraction';
    
    Metadata.Specification = Spec;
    
    
    
    %% 8. Assemble the output
    
    Stats = struct();
    
    Stats.Metadata = Metadata;
    
    Stats.ConfigurationMetadata = ConfigurationMetadata;
    
    Stats.NumSubjects = S;
    
    Stats.NumRegions = R;
    
    Stats.NumConfigurations = C;
    
    Stats.SubjectIndices = Info.SubjectIndices;
    
    Stats.RegionIndices = Info.RegionIndices;
    
    Stats.ConditionNames = ConditionNames;
    
    Stats.SessionNames = SessionNames;
    
    Stats.DirectionNames = DirectionNames;
    
    Stats.KValues = K;
    
    Stats.KValuesLow = KLow;
    
    Stats.KValuesHigh = KHigh;
    
    Stats.SpectralFractions = X;
    
    Stats.SpectralFractionsLow = XLow;
    
    Stats.SpectralFractionsHigh = XHigh;
    
    Stats.HarmonicIndices = HarmonicIndices;
    
    Stats.ProjectorLow = ProjectorLow;
    
    Stats.ProjectorHigh = ProjectorHigh;
    
    Stats.Hungarian = Hungarian;
    
    Stats.Functional = Functional;
    
    Stats.Coverage = Coverage;
    
    Stats.Scalar = Scalar;
    
    Stats.Summary = Summary;
    
    Stats.Notes = { ...
        'Pointwise summaries preserve historical aggregation.'; ...
        'Scalar descriptors are new descriptive extensions.'; ...
        'Each observed participant contributes equally.'; ...
        'Scalar descriptors require complete finite support.'; ...
        'Terminal high-frequency projectors are undefined.'; ...
        'Terminal high-pass FC similarities are retained.'; ...
        'SEM does not account for participant dependencies.'; ...
        'No inferential statistical tests are performed.'};
end



%% Local functions

function Info = ValidateArchive(Archive)
% Verify the completed structure-function archive and
% independently reconstruct Layer 3 participant coverage.



    %% 1. Archive structure

    RequireFields(Archive,{'Out','Cfg','Metadata'});

    assert(~isfield(Archive,'State'), ...
        'Checkpoint archives are not supported.');

    Out = Archive.Out;

    Cfg = Archive.Cfg;

    Meta = Archive.Metadata;

    RequireFields(Meta,{ ...
        'FormatVersion','Layer','Specification', ...
        'SubjectIndices','RegionIndices', ...
        'NumSubjects','NumRegions', ...
        'KValues','KValuesLow','KValuesHigh', ...
        'ReferenceProperty','SessionNames', ...
        'DirectionNames','ScrubbingThreshold', ...
        'HungarianReferenceOrder','FCMask', ...
        'RetainTerminalHighFC','ValidationMode', ...
        'ReferenceGraphOperator','Splits'});

    RequireFields(Out,{ ...
        'ProjectorLow','ProjectorHigh', ...
        'HungarianPerHarmonic','FCSimilarity', ...
        'KValues','KValuesLow','KValuesHigh', ...
        'ConditionNames','SubjectIndices', ...
        'RegionIndices','HungarianReferenceOrder', ...
        'Layer','Completed','Runtime','NumNonfiniteFC'});

    RequireFields(Cfg,{'Atlas','Filtering','Data'});

    RequireFields(Cfg.Atlas,{ ...
        'Scale','IsCortexOnly','NumRegions', ...
        'RegionIndices'});

    RequireFields(Cfg.Filtering,{'KValues'});

    RequireFields(Cfg.Data,{'ScrubbingThreshold'});

    assert(isequal(Meta.FormatVersion,1), ...
        'Unsupported archive format version.');

    validateattributes(Meta.Layer,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',2,'<=',5});

    ValidateLogicalScalar(Meta.ValidationMode);

    ValidateLogicalScalar(Meta.HungarianReferenceOrder);

    ValidateLogicalScalar(Meta.RetainTerminalHighFC);

    assert(Meta.RetainTerminalHighFC);



    %% 2. Participant and atlas metadata

    S = Meta.NumSubjects;

    R = Meta.NumRegions;

    validateattributes(S,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});

    assert(isequal(R,216));

    assert(isequal(Cfg.Atlas.Scale,3));

    assert(isequal(Cfg.Atlas.IsCortexOnly,true));

    assert(isequal(Cfg.Atlas.NumRegions,R));

    SubjectIndices = Meta.SubjectIndices(:);

    RegionIndices = Meta.RegionIndices(:);

    validateattributes(SubjectIndices,{'numeric'}, ...
        {'vector','real','finite','integer','positive'});

    assert(numel(SubjectIndices) == S);

    assert(numel(unique(SubjectIndices)) == S);

    assert(isequal(RegionIndices,[1:108,136:243]'));

    assert(isequal(Cfg.Atlas.RegionIndices(:), ...
        RegionIndices));

    assert(isequal(Out.SubjectIndices(:), ...
        SubjectIndices));

    assert(isequal(Out.RegionIndices(:),RegionIndices));

    if ~Meta.ValidationMode

        assert(S == 875, ...
            'Unexpected production cohort size.');
    end



    %% 3. Spectral support

    validateattributes(Meta.KValues,{'numeric'}, ...
        {'vector','real','finite','integer', ...
         'nonempty','>=',1,'<=',R});

    K = double(Meta.KValues(:));

    NK = numel(K);

    assert(all(diff(K) > 0));

    if ~Meta.ValidationMode

        assert(isequal(K,[5:2:215,216]'));
    end

    assert(isequal(Meta.KValuesLow(:),K));

    assert(isequal(Meta.KValuesHigh(:),R-K));

    assert(isequal(Cfg.Filtering.KValues(:),K));

    assert(isequal(Out.KValues(:),K));

    assert(isequal(Out.KValuesLow(:),K));

    assert(isequal(Out.KValuesHigh(:),R-K));



    %% 4. Reference and analysis metadata

    assert(isequal(Meta.ReferenceProperty,3));

    assert(strcmp(Meta.FCMask,'offdiag'));

    assert(isequal(Meta.SessionNames(:)', ...
        {'REST1','REST2'}));

    assert(isequal(Meta.DirectionNames(:)', ...
        {'Low','High'}));

    validateattributes(Meta.ScrubbingThreshold, ...
        {'numeric'}, ...
        {'scalar','real','finite','nonnegative'});

    assert(isequal(Meta.ScrubbingThreshold, ...
        Cfg.Data.ScrubbingThreshold));

    assert(isequal(Out.HungarianReferenceOrder, ...
        Meta.HungarianReferenceOrder));

    assert(isequal(Out.Layer,Meta.Layer));

    if Meta.Layer == 3

        assert(strcmp(Meta.ReferenceGraphOperator, ...
            'NormalizedLaplacian'));

    else

        assert(strcmp(Meta.ReferenceGraphOperator, ...
            'GraphOperator_normalized'));

        assert(isempty(Meta.Splits));
    end



    %% 5. Configuration identities

    ValidateSpecification(Meta,Out);

    C = Meta.Specification.NumConditions;



    %% 6. Similarity arrays

    ValidateSimilarityArray( ...
        Out.ProjectorLow,[S,NK,C],0,1);

    ValidateSimilarityArray( ...
        Out.ProjectorHigh,[S,NK,C],0,1);

    ValidateSimilarityArray( ...
        Out.HungarianPerHarmonic,[S,R,C],0,1);

    ValidateSimilarityArray( ...
        Out.FCSimilarity,[S,2,2,NK,C],-1,1);

    assert(all(isnan( ...
        Out.ProjectorHigh(:,K == R,:)),'all'), ...
        'Terminal high-frequency projector must be NaN.');



    %% 7. Completion and participant coverage

    Observed = true(S,1);

    TestAppearanceCount = [];

    NumOuterSplits = 0;

    NumUnits = S;

    if Meta.Layer == 3

        RequireFields(Cfg,{'Prediction'});

        RequireFields(Cfg.Prediction,{'NumOuterSplits'});

        RequireFields(Meta.Splits,{'tt','leftout'});

        RequireFields(Out,{'TestAppearanceCount'});

        assert(iscell(Meta.Splits.tt));

        assert(iscell(Meta.Splits.leftout));

        assert(isvector(Meta.Splits.tt));

        assert(isvector(Meta.Splits.leftout));

        NumOuterSplits = numel(Meta.Splits.tt);

        assert(NumOuterSplits >= 1);

        assert(NumOuterSplits == ...
            Cfg.Prediction.NumOuterSplits);

        assert(numel(Meta.Splits.leftout) == ...
            NumOuterSplits);

        NumUnits = NumOuterSplits;

        ExpectedCount = zeros(S,1);

        for no = 1:NumOuterSplits

            Train = PartitionIndices( ...
                Meta.Splits.tt{no},S);

            Test = PartitionIndices( ...
                Meta.Splits.leftout{no},S);

            assert(isempty(intersect(Train,Test)));

            assert(isequal(sort([Train;Test]),(1:S)'));

            ExpectedCount(Test) = ...
                ExpectedCount(Test)+1;
        end

        TestAppearanceCount = ...
            repmat(ExpectedCount,1,C);

        assert(isequal(Out.TestAppearanceCount, ...
            TestAppearanceCount), ...
            'Inconsistent outer-test appearance counts.');

        Observed = ExpectedCount > 0;

        Unobserved = ~Observed;

        assert(all(isnan( ...
            Out.ProjectorLow(Unobserved,:,:)),'all'));

        assert(all(isnan( ...
            Out.ProjectorHigh(Unobserved,:,:)),'all'));

        assert(all(isnan( ...
            Out.HungarianPerHarmonic(Unobserved,:,:)), ...
            'all'));

        assert(all(isnan( ...
            Out.FCSimilarity(Unobserved,:,:,:,:)), ...
            'all'));

    else

        assert(~isfield(Out,'TestAppearanceCount'), ...
            'Unexpected population appearance counts.');
    end

    assert(islogical(Out.Completed));

    assert(isequal(size(Out.Completed),[NumUnits,1]));

    assert(all(Out.Completed), ...
        'The archived analysis is incomplete.');

    validateattributes(Out.Runtime,{'numeric'}, ...
        {'real','finite','nonnegative', ...
         'size',[NumUnits,1]});

    validateattributes(Out.NumNonfiniteFC,{'numeric'}, ...
        {'real','finite','nonnegative','integer', ...
         'size',[NumUnits,1]});



    %% 8. Return validated information

    Info = struct();

    Info.NumSubjects = S;

    Info.NumRegions = R;

    Info.NumConfigurations = C;

    Info.SubjectIndices = SubjectIndices;

    Info.RegionIndices = RegionIndices;

    Info.KValues = K;

    Info.Observed = Observed;

    Info.TestAppearanceCount = TestAppearanceCount;

    Info.NumOuterSplits = NumOuterSplits;
end



function ValidateSpecification(Meta,Out)
% Verify layer-specific configuration identities and
% consistency between the metadata and result arrays.

    Spec = Meta.Specification;

    RequireFields(Spec,{ ...
        'Description','ConditionNames','NumConditions'});

    Names = Spec.ConditionNames;

    assert(iscell(Names) && isvector(Names));

    assert(all(cellfun(@(x) ...
        ischar(x) && isrow(x) && ...
        ~isempty(strtrim(x)),Names)));

    Names = Names(:)';

    C = numel(Names);

    assert(isequal(Spec.NumConditions,C));

    assert(numel(unique(Names)) == C);

    assert(iscell(Out.ConditionNames));

    assert(isequal(Out.ConditionNames(:)',Names));



    %% 1. Structural connectivity properties

    switch Meta.Layer

        case 2

            RequireFields(Spec,{'PropertyIndices'});

            RequireFields(Out,{'PropertyIndices'});

            ExpectedNames = { ...
                'FiberCount','MedianLength', ...
                'MedianFA','MedianADC'};

            ExpectedIndices = [1,5,6,7];

            assert(C == 4);

            [Found,Index] = ismember(Names,ExpectedNames);

            assert(all(Found));

            assert(isequal(Spec.PropertyIndices(:)', ...
                ExpectedIndices(Index)));

            assert(isequal(Out.PropertyIndices(:)', ...
                Spec.PropertyIndices(:)'));



        %% 2. Population harmonic bases

        case 3

            RequireFields(Spec,{ ...
                'PopulationMethods','NumDistanceBins'});

            RequireFields(Out,{ ...
                'PopulationMethods','NumDistanceBins'});

            ExpectedNames = { ...
                'AllEdges_AllValues', ...
                'ConsensusEdges_AllValues'};

            ExpectedMethods = [1,3];

            assert(C == 2);

            [Found,Index] = ismember(Names,ExpectedNames);

            assert(all(Found));

            assert(isequal(Spec.PopulationMethods(:)', ...
                ExpectedMethods(Index)));

            assert(isequal(Out.PopulationMethods(:)', ...
                Spec.PopulationMethods(:)'));

            assert(isequal(Spec.NumDistanceBins,20));

            assert(isequal(Out.NumDistanceBins,20));



        %% 3. Affinity graph construction

        case 4

            Fields = { ...
                'KernelNames','DensityLevels', ...
                'SparsificationTypes'};

            RequireFields(Spec,Fields);

            RequireFields(Out,Fields);

            Kernels = Spec.KernelNames(:)';

            Densities = Spec.DensityLevels(:)';

            Methods = Spec.SparsificationTypes(:)';

            assert(isequal(sort(Kernels), ...
                {'cosine','gaussian','spearman'}));

            assert(isequal(sort(Densities), ...
                [0.1,0.2,0.3,0.4]));

            assert(isequal(sort(Methods),{'knn','mst'}));

            assert(isequal(Out.KernelNames(:)',Kernels));

            assert(isequal(Out.DensityLevels(:)', ...
                Densities));

            assert(isequal(Out.SparsificationTypes(:)', ...
                Methods));

            assert(C == 24);

            ExpectedNames = cell(1,C);

            c = 0;

            for ker = 1:numel(Kernels)

                for d = 1:numel(Densities)

                    for st = 1:numel(Methods)

                        c = c+1;

                        ExpectedNames{c} = sprintf( ...
                            '%s_%s_%g', ...
                            Kernels{ker},Methods{st}, ...
                            Densities(d));
                    end
                end
            end

            assert(isequal(sort(Names), ...
                sort(ExpectedNames)));



        %% 4. Graph shift operators

        case 5

            RequireFields(Spec,{'GSONames','AlphaLevels'});

            RequireFields(Out,{'GSONames','AlphaLevels'});

            ExpectedNames = { ...
                'Laplacian','Adjacency','Modularity', ...
                'Diffusion_0','Diffusion_05','Diffusion_1'};

            ExpectedGSO = { ...
                'laplacian','adjacency','modularity', ...
                'diffusion','diffusion','diffusion'};

            ExpectedAlpha = [0,0,0,0,0.5,1];

            assert(C == 6);

            [Found,Index] = ismember(Names,ExpectedNames);

            assert(all(Found));

            assert(isequal(Spec.GSONames(:)', ...
                ExpectedGSO(Index)));

            assert(isequal(Spec.AlphaLevels(:)', ...
                ExpectedAlpha(Index)));

            assert(isequal(Out.GSONames(:)', ...
                Spec.GSONames(:)'));

            assert(isequal(Out.AlphaLevels(:)', ...
                Spec.AlphaLevels(:)'));
    end
end



function T = CreateConfigurationMetadata(Meta)
% Construct explicit condition identities independently
% of the ordering used by behavioral statistics.

    Spec = Meta.Specification;

    C = Spec.NumConditions;

    ConfigurationIndex = (1:C)';

    ConditionName = string(Spec.ConditionNames(:));

    Layer = repmat(Meta.Layer,C,1);

    ReferencePropertyIndex = ...
        repmat(Meta.ReferenceProperty,C,1);

    ReferenceGraphOperator = ...
        repmat(string(Meta.ReferenceGraphOperator),C,1);

    PropertyIndex = repmat(Meta.ReferenceProperty,C,1);

    PopulationMethod = nan(C,1);

    NumDistanceBins = nan(C,1);

    AffinityKernel = strings(C,1);

    Sparsification = strings(C,1);

    TargetDensity = nan(C,1);

    GraphOperator = repmat("normalized",C,1);

    Alpha = nan(C,1);

    switch Meta.Layer

        case 2

            PropertyIndex = Spec.PropertyIndices(:);

        case 3

            PopulationMethod = Spec.PopulationMethods(:);

            NumDistanceBins(:) = Spec.NumDistanceBins;

            GraphOperator(:) = "NormalizedLaplacian";

        case 4

            for c = 1:C

                Parts = split(ConditionName(c),"_");

                AffinityKernel(c) = Parts(1);

                Sparsification(c) = Parts(2);

                TargetDensity(c) = str2double(Parts(3));
            end

        case 5

            GraphOperator = string(Spec.GSONames(:));

            Alpha = Spec.AlphaLevels(:);
    end

    T = table( ...
        ConfigurationIndex,ConditionName,Layer, ...
        ReferencePropertyIndex,ReferenceGraphOperator, ...
        PropertyIndex,PopulationMethod,NumDistanceBins, ...
        AffinityKernel,Sparsification,TargetDensity, ...
        GraphOperator,Alpha);
end



function Summary = SummarizeParticipants(Y,OutputSize)
% Compute pointwise summaries across the first dimension.
%
% Missing observations are excluded independently for
% every remaining array position.

    S = size(Y,1);

    Y = reshape(double(Y),S,[]);

    Valid = isfinite(Y);

    NumValid = sum(Valid,1);

    % Replace missing observations by zero only for
    % accumulation. They do not contribute to counts.

    Y(~Valid) = 0;

    Mean = sum(Y,1)./NumValid;

    Mean(NumValid == 0) = NaN;

    % Sample standard deviation, using the finite
    % observations and their corresponding mean.

    Centered = Y-Mean;

    Centered(~Valid) = 0;

    SumSquares = sum(Centered.^2,1);

    SD = nan(size(Mean));

    Enough = NumValid >= 2;

    SD(Enough) = sqrt( ...
        SumSquares(Enough)./(NumValid(Enough)-1));

    SEM = nan(size(Mean));

    SEM(Enough) = SD(Enough)./sqrt(NumValid(Enough));

    Summary = struct();

    Summary.Mean = reshape(Mean,OutputSize);

    Summary.SD = reshape(SD,OutputSize);

    Summary.SEM = reshape(SEM,OutputSize);

    Summary.NumValid = reshape(NumValid,OutputSize);
end



function AUC = ComputeCompleteAUC(X,Y,S,C)
% Compute participant-level normalized AUCs on a common
% spectral support, without interpolation or imputation.

    X = double(X(:));

    AUC = nan(S,1,C);

    if numel(X) < 2

        return;
    end

    Y = double(Y);

    assert(isequal(size(Y),[S,numel(X),C]));

    for c = 1:C

        Current = Y(:,:,c);

        Complete = all(isfinite(Current),2);

        if any(Complete)

            AUC(Complete,1,c) = ...
                GSPTB_ComputeNormalizedAUC( ...
                    X,Current(Complete,:),2);
        end
    end
end



function ValidateSimilarityArray(Y,ExpectedSize,Lower,Upper)
% Verify similarity dimensions and admissible ranges.
%
% Small floating-point boundary excursions are retained
% without clipping. NaNs are permitted as missing values.

    assert(isa(Y,'double') || isa(Y,'single'));

    assert(isreal(Y));

    assert(isequal(size(Y),ExpectedSize), ...
        'Unexpected similarity array dimensions.');

    assert(~any(isinf(Y(:))), ...
        'Infinite similarities are not supported.');

    if isa(Y,'single')

        Tol = 1e-6;

    else

        Tol = 1e-10;
    end

    Finite = double(Y(isfinite(Y)));

    assert(all(Finite >= Lower-Tol));

    assert(all(Finite <= Upper+Tol));
end



function Indices = PartitionIndices(Partition,S)
% Normalize logical masks and numeric partition indices.

    if islogical(Partition)

        assert(isvector(Partition));

        assert(numel(Partition) == S);

        Indices = find(Partition(:));

    else

        validateattributes(Partition,{'numeric'}, ...
            {'vector','real','finite','integer', ...
             'nonempty','>=',1,'<=',S});

        Indices = double(Partition(:));
    end

    assert(~isempty(Indices));

    assert(numel(unique(Indices)) == numel(Indices));
end



function RequireFields(Value,Fields)
% Verify a scalar structure and its required fields.

    assert(isstruct(Value) && isscalar(Value), ...
        'Expected a scalar structure.');

    for i = 1:numel(Fields)

        assert(isfield(Value,Fields{i}), ...
            'Missing required field: %s',Fields{i});
    end
end



function ValidateLogicalScalar(Value)
% Verify a scalar logical metadata value.

    assert(islogical(Value) && isscalar(Value));
end