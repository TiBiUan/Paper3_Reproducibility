function Files = Generate_StatisticsValidationArchives(Directory)
% Generate_StatisticsValidationArchives
% Generate synthetic completed computational archives for orchestration
% validation. No HCP data or computational prediction runs are required.
% Directory must be empty or nonexistent. All data are synthetic.
% Output Files lists the generated MAT filenames.

    if ~isfolder(Directory)
        mkdir(Directory);
    end
    assert(isempty(dir(fullfile(Directory,'*.mat'))), ...
        'Synthetic archive destination must contain no MAT files.');

    S = 60;
    M = 100;
    J = 3;
    R = 216;
    K = [5:2:215,216];
    Stream = RandStream('mt19937ar','Seed',271828);
    Files = strings(0,1);



    %% 1. Shared prediction metadata

    Splits = struct('tt',{cell(1,M)},'leftout',{cell(1,M)}, ...
        'train',{cell(1,M)},'test',{cell(1,M)});
    for m = 1:M
        Order = randperm(Stream,S);
        Test = sort(Order(1:12));
        Train = sort(Order(13:end));
        Splits.tt{m} = Train;
        Splits.leftout{m} = Test;
        Inner = Train(randperm(Stream,numel(Train)));
        for j = 1:J
            V = sort(Inner(j:J:end));
            Splits.test{m}{j} = V;
            Splits.train{m}{j} = setdiff(Train,V);
        end
    end
    PredOpts = struct();
    PredOpts.NumOuterSplits = M;
    PredOpts.NumInnerFolds = J;
    PredOpts.LeftOutFraction = 0.2;
    PredOpts.Lambda = logspace(-4,4,25);
    PredOpts.FamilyKernel = eye(S);
    PredOpts.IncludeIntercept = false;
    PredOpts.Covariate_REST1 = 0.05+0.1*rand(Stream,S,1);
    PredOpts.Covariate_REST2 = 0.05+0.1*rand(Stream,S,1);
    PredOpts.Splits = Splits;
    Cfg = struct();
    Cfg.Atlas = struct('Scale',3,'IsCortexOnly',true, ...
        'NumRegions',R,'NumRegionsFull',274, ...
        'RegionIndices',[1:108,136:243]);
    Cfg.Tasks.Names = {'REST1','REST2'};
    Cfg.Tasks.NumRuns = [2,2];
    Cfg.Tasks.NumTimePoints = [1194,1194];
    Cfg.Data.TR = 0.72;
    Cfg.Data.ScrubbingThreshold = 0.5;
    Cfg.Prediction.NumOuterSplits = M;
    Cfg.Prediction.NumInnerFolds = J;
    Cfg.Prediction.LeftOutFraction = 0.2;
    Cfg.Prediction.Lambda = PredOpts.Lambda;
    Offset = 0.005*randn(Stream,1,M,4,2,2);
    Reference = Profile(K/R,0,Offset);



    %% 2. Atlas configurations

    Counts = [68,126;114,172;216,274;446,504];
    Cortex = {[1:34,62:95],[1:57,85:141], ...
        [1:108,136:243],[1:223,251:473]};
    X = 0.025:0.025:1;
    for sc = 1:4
        for v = 1:2
            N = Counts(sc,v);
            Cutoffs = max(round(X*N),1);
            Local = Cfg;
            Local.Atlas.Scale = sc;
            Local.Atlas.IsCortexOnly = v == 1;
            Local.Atlas.NumRegions = N;
            Local.Atlas.NumRegionsFull = Counts(sc,2);
            if v == 1
                Local.Atlas.RegionIndices = Cortex{sc};
                Name = sprintf('Paper3_Scale%d.mat',sc);
            else
                Local.Atlas.RegionIndices = 1:N;
                Name = sprintf('Paper3_Scale%d_WithSC.mat',sc);
            end
            ID = sc+4*(v-1);
            if sc == 3 && v == 1
                ID = 0;
            end
            A = MakeArchive(Profile(Cutoffs/N,ID,Offset), ...
                Cutoffs,Local,PredOpts,S);
            A.Results.TargetSpectralFractions = X;
            Write(Name,A);
        end
    end



    %% 3. Structural properties and harmonic bases

    Names = {'FiberCount','NormalizedFiberDensity', ...
        'MedianLength','MedianFA','MedianADC'};
    Indices = [1,3,5,6,7];
    for c = 1:5
        Y = Profile(K/R,8+c,Offset);
        if c == 2
            Y = Reference;
        end
        A = MakeArchive(Y,K,Cfg,PredOpts,S);
        A.Results.PropertyIndex = Indices(c);
        A.Results.PropertyName = Names{c};
        Write(['Paper3_Property_',Names{c},'.mat'],A);
    end
    Names = {'AllEdges_AllValues','ConsensusEdges_AllValues'};
    for c = 1:2
        A = MakeArchive(Profile(K/R,14+c,Offset), ...
            K,Cfg,PredOpts,S);
        A.Results.PropertyIndex = 3;
        A.Results.BasisType = 'PopulationFromOuterTraining';
        A.Results.PopulationMethod = 2*c-1;
        A.Results.PopulationName = Names{c};
        A.Results.NumDistanceBins = 20;
        A.Results.Completed = true(numel(K),M);
        Write(['Paper3_Population_',Names{c},'.mat'],A);
    end
    A = MakeArchive(Profile(K/R,17,Offset),K,Cfg,PredOpts,S);
    A.Results.PropertyIndex = 3;
    A.Results.BasisType = 'ShuffledIndividualWithinOuterPartition';
    A.Results.Realization = 1;
    A.Results.SeedBase = 271828;
    A.Results.Completed = true(numel(K),M);
    Donors = zeros(S,M);
    for m = 1:M
        for P = {Splits.tt{m},Splits.leftout{m}}
            I = P{1};
            Donors(I,m) = circshift(I(:),1);
        end
    end
    A.Results.DonorIndex = Donors;
    Write('Paper3_ShuffledIndividual_Realization01.mat',A);



    %% 4. Affinity and graph operators

    ID = 20;
    for Kernel = {'cosine','gaussian','spearman'}
        for Method = {'knn','mst'}
            for Density = [10,20,30,40]
                ID = ID+1;
                A = MakeArchive(Profile(K/R,ID,Offset), ...
                    K,Cfg,PredOpts,S);
                A.Results.PropertyIndex = 3;
                A.Results.AffinityKernel = Kernel{1};
                A.Results.Sparsification = Method{1};
                A.Results.TargetDensity = Density/100;
                A.Results.AffinityParameter = [];
                if strcmp(Kernel{1},'gaussian')
                    A.Results.AffinityParameter = 1;
                end
                Write(sprintf('Paper3_Aff_%s_%s_%02d.mat', ...
                    Kernel{1},Method{1},Density),A);
            end
        end
    end
    Names = {'Normalized','Laplacian','Adjacency','Modularity', ...
        'Diffusion_0','Diffusion_05','Diffusion_1'};
    Operators = {'normalized','laplacian','adjacency', ...
        'modularity','diffusion','diffusion','diffusion'};
    Alphas = [0,0,0,0,0,0.5,1];
    for c = 1:7
        Y = Profile(K/R,45+c,Offset);
        if ismember(c,[1,5])
            Y = Reference;
        end
        A = MakeArchive(Y,K,Cfg,PredOpts,S);
        A.Results.PropertyIndex = 3;
        A.Results.GraphShiftOperator = Operators{c};
        A.Results.Alpha = Alphas(c);
        A.Results.EigenvalueOrder = 'descend';
        if c <= 2
            A.Results.EigenvalueOrder = 'ascend';
        end
        Write(['Paper3_GSO_',Names{c},'.mat'],A);
    end



    %% 5. Filtering and output features

    Y = zeros(numel(K),M,4,2,2,4);
    for c = 1:4
        Y(:,:,:,:,:,c) = Profile(K/R,53+c,Offset);
    end
    A = MakeArchive(Y,K,Cfg,PredOpts,S);
    A.Results.Layer = '6A';
    A.Results.FilterMethods = {'heat','heat','regularized','regularized'};
    A.Results.FilterCriteria = {'indices','power','indices','power'};
    A.Results.FilterLabels = {'Heat_Indices','Heat_Power', ...
        'Regularized_Indices','Regularized_Power'};
    A.Results.EffectiveK = repmat(reshape(K,[],1,1,1),1,2,2,4);
    A.Results.RetainedPower = A.Results.EffectiveK/R;
    Write('Paper3_Filter_Layer6A.mat',A);

    Y = zeros(numel(K),M,4,2,2,13);
    Y(:,:,:,:,:,1) = Reference;
    for c = 2:13
        Y(:,:,:,:,:,c) = Profile(K/R,60+c,Offset);
    end
    Y(end,:,:,:,1,8:13) = NaN;
    Y(:,:,:,:,2,8:13) = NaN;
    A = MakeArchive(Y,K,Cfg,PredOpts,S);
    A.Results.Layer = '7';
    A.Results.FeatureLabels = {'FC','Cov_off','Cov_full', ...
        'Variance_Pearson','Variance_Cosine','Energy_Pearson', ...
        'Energy_Cosine','LogSDI_Pearson','LogSDI_Cosine', ...
        'CrossRegional_Pearson','CrossRegional_Cosine', ...
        'CrossOff','CrossFull'};
    E = R*(R-1)/2;
    A.Results.FeatureDimension = [E,E,E+R,repmat(R,1,8),R*(R-1),R^2];
    A.Results.FeatureIsJoint = [false(1,7),true(1,6)];
    A.Results.FeatureIsCosine = ismember(1:13,[5,7,9,11]);
    A.Results.DirectionLabels = {'low','high'};
    A.Results.JointDirectionIndex = 1;
    Write('Paper3_Layer7.mat',A);



    %% 6. Structure-function archives

    for L = 2:5
        A = BuildSFArchive(L,S,R,K,Stream,Splits);
        Write(sprintf('Paper3_Layer%d_StructureFunction.mat',L),A);
    end
    assert(numel(Files) == 53);
    fprintf('Generated %d synthetic computational archives.\n',numel(Files));

    function Write(Name,A)
        save(fullfile(Directory,Name),'-struct','A','-v7.3');
        Files(end+1,1) = string(Name);
    end
end



function Y = Profile(X,ID,Offset)
% Analytic, nonconstant curves on actual spectral coordinates.
    X = X(:);
    Y = zeros(numel(X),size(Offset,2),4,2,2);
    for b = 1:4
        for s = 1:2
            for d = 1:2
                Base = 0.04+0.012*b+0.004*s-0.003*d ...
                    +0.035*sin(pi*X/2)+0.012*cos(pi*X*d);
                Effect = 0.015*sin(ID*0.73+s+d) ...
                    +0.008*sin((1+mod(ID,7))*pi*X+ID/9);
                if ID == 0
                    Effect = 0;
                end
                Y(:,:,b,s,d) = Base+Effect+Offset(:,:,b,s,d);
            end
        end
    end
end



function A = MakeArchive(Y,K,Cfg,PredOpts,S)
    F = struct();
    F.R2 = Y;
    F.R2_Cova = Y-0.15;
    F.LambdaOpt = nan(size(Y));
    F.LambdaOpt(isfinite(Y)) = PredOpts.Lambda(10);
    F.KValues = K(:)';
    F.ActualSpectralFractions = F.KValues/Cfg.Atlas.NumRegions;
    F.Scale = Cfg.Atlas.Scale;
    F.NumRegions = Cfg.Atlas.NumRegions;
    F.FactorNames = {'MentalHealth','Cognition','ProcessingSpeed','SubstanceUse'};
    F.SubjectIndices = (1:S)';
    F.Completed = true(numel(K),1);
    F.Runtime = zeros(numel(K),1);
    A = struct('Results',F,'PredOpts',PredOpts,'Cfg',Cfg);
end



function Archive = BuildSFArchive(Layer,S,R,K,Stream,CommonSplits)
% Generate a synthetic completed archive matching
% Script_CompareSF output conventions.



    %% 1. Layer specification

    Spec = struct();

    switch Layer

        case 2

            Spec.Description = ...
                'Structural connectivity properties';

            Spec.PropertyIndices = [1,5,6,7];

            Spec.ConditionNames = { ...
                'FiberCount','MedianLength', ...
                'MedianFA','MedianADC'};

        case 3

            Spec.Description = ...
                'Individualized versus population harmonics';

            Spec.PopulationMethods = [1,3];

            Spec.NumDistanceBins = 20;

            Spec.ConditionNames = { ...
                'AllEdges_AllValues', ...
                'ConsensusEdges_AllValues'};

        case 4

            Spec.Description = ...
                'Affinity graph construction';

            Spec.KernelNames = { ...
                'gaussian','cosine','spearman'};

            Spec.DensityLevels = [0.1,0.2,0.3,0.4];

            Spec.SparsificationTypes = {'knn','mst'};

            Spec.ConditionNames = cell(1,24);

            c = 0;

            for ker = 1:3

                for d = 1:4

                    for st = 1:2

                        c = c+1;

                        Spec.ConditionNames{c} = sprintf( ...
                            '%s_%s_%g', ...
                            Spec.KernelNames{ker}, ...
                            Spec.SparsificationTypes{st}, ...
                            Spec.DensityLevels(d));
                    end
                end
            end

        case 5

            Spec.Description = 'Graph shift operators';

            Spec.GSONames = { ...
                'laplacian','adjacency','modularity', ...
                'diffusion','diffusion','diffusion'};

            Spec.AlphaLevels = [0,0,0,0,0.5,1];

            Spec.ConditionNames = { ...
                'Laplacian','Adjacency','Modularity', ...
                'Diffusion_0','Diffusion_05','Diffusion_1'};

        otherwise

            error('Unsupported synthetic layer.');
    end

    C = numel(Spec.ConditionNames);

    Spec.NumConditions = C;

    K = double(K(:)');

    NK = numel(K);



    %% 2. Shared configuration and metadata

    SubjectIndices = (1:S)';

    RegionIndices = [1:108,136:243]';

    Cfg = struct();

    Cfg.Atlas.Scale = 3;

    Cfg.Atlas.IsCortexOnly = true;

    Cfg.Atlas.NumRegions = R;

    Cfg.Atlas.RegionIndices = RegionIndices;

    Cfg.Filtering.KValues = K;

    Cfg.Data.ScrubbingThreshold = 0.5;
    Cfg.Data.TR = 0.72;
    Cfg.Tasks.Names = {'REST1','REST2'};
    Cfg.Tasks.NumRuns = [2,2];
    Cfg.Tasks.NumTimePoints = [1194,1194];

    Cfg.Data.UseFamilyStructure = false;

    Meta = struct();

    Meta.FormatVersion = 1;

    Meta.Layer = Layer;

    Meta.Specification = Spec;

    Meta.SubjectIndices = SubjectIndices;

    Meta.RegionIndices = RegionIndices;

    Meta.NumSubjects = S;

    Meta.NumRegions = R;

    Meta.KValues = K;

    Meta.KValuesLow = K;

    Meta.KValuesHigh = R-K;

    Meta.ReferenceProperty = 3;

    Meta.SessionNames = {'REST1','REST2'};

    Meta.DirectionNames = {'Low','High'};

    Meta.ScrubbingThreshold = 0.5;

    Meta.HungarianReferenceOrder = true;

    Meta.FCMask = 'offdiag';

    Meta.RetainTerminalHighFC = true;

    Meta.ValidationMode = true;

    Meta.ReferenceGraphOperator = ...
        'GraphOperator_normalized';

    Meta.Splits = [];



    %% 3. Generate similarity arrays

    Out = struct();

    Out.ProjectorLow = 0.15+0.7*rand(Stream,S,NK,C);

    Out.ProjectorHigh = 0.1+0.75*rand(Stream,S,NK,C);

    Out.HungarianPerHarmonic = ...
        0.05+0.85*rand(Stream,S,R,C);

    Out.FCSimilarity = ...
        -0.3+1.1*rand(Stream,S,2,2,NK,C);

    Out.ProjectorHigh(:,K == R,:) = NaN;

    % Full-dimensional low-frequency projectors span
    % the same complete harmonic space.

    Out.ProjectorLow(:,K == R,:) = 1;

    Out.KValues = Meta.KValues;

    Out.KValuesLow = Meta.KValuesLow;

    Out.KValuesHigh = Meta.KValuesHigh;

    Out.ConditionNames = Spec.ConditionNames;

    Out.SubjectIndices = SubjectIndices;

    Out.RegionIndices = RegionIndices;

    Out.HungarianReferenceOrder = true;

    Out.Layer = Layer;

    NumUnits = S;



    %% 4. Layer-specific archive fields

    switch Layer

        case 2

            Out.PropertyIndices = Spec.PropertyIndices;

        case 3

            assert(S >= 20);

            Out.PopulationMethods = Spec.PopulationMethods;

            Out.NumDistanceBins = Spec.NumDistanceBins;

            Meta.ReferenceGraphOperator = ...
                'NormalizedLaplacian';

            NumOuter = numel(CommonSplits.tt);
            NumUnits = NumOuter;
            Cfg.Prediction.NumOuterSplits = NumOuter;
            Count = zeros(S,1);
            for no = 1:NumOuter
                Test = CommonSplits.leftout{no};
                Count(Test) = Count(Test)+1;
            end
            Meta.Splits = CommonSplits;

            Meta.RegionDistances = zeros(R,R);

            Meta.HemiID = [ones(R/2,1);2*ones(R/2,1)];

            Out.TestAppearanceCount = repmat(Count,1,C);

            Unobserved = Count == 0;

            Out.ProjectorLow(Unobserved,:,:) = NaN;

            Out.ProjectorHigh(Unobserved,:,:) = NaN;

            Out.HungarianPerHarmonic(Unobserved,:,:) = NaN;

            Out.FCSimilarity(Unobserved,:,:,:,:) = NaN;

        case 4

            Out.KernelNames = Spec.KernelNames;

            Out.DensityLevels = Spec.DensityLevels;

            Out.SparsificationTypes = ...
                Spec.SparsificationTypes;

        case 5

            Out.GSONames = Spec.GSONames;

            Out.AlphaLevels = Spec.AlphaLevels;
    end



    %% 5. Completion metadata

    Out.Completed = true(NumUnits,1);

    Out.Runtime = zeros(NumUnits,1);

    Out.NumNonfiniteFC = zeros(NumUnits,1);

    Archive = struct();

    Archive.Out = Out;

    Archive.Cfg = Cfg;

    Archive.Metadata = Meta;
end



