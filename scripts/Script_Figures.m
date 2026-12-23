% Script_Figures
%
% Regenerate the scientific figures of Paper 3
% from the computational and statistical archives.
%
% The historical graphical conventions are
% retained wherever possible.
%
% No behavioral prediction or inferential
% statistical analysis is performed.



%% 0. Initialization

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(Root,'src')));

if ~exist('FigureOpts','var') || isempty(FigureOpts)

    FigureOpts = struct();
end

if ~isfield(FigureOpts,'DataDirLoad')

    FigureOpts.DataDirLoad = fullfile(Root,'Results');
end

if ~isfield(FigureOpts,'StatisticsDir')

    FigureOpts.StatisticsDir = ...
        fullfile(Root,'Statistics');
end

if ~isfield(FigureOpts,'FigureDir')

    FigureOpts.FigureDir = fullfile(Root,'Figures');
end

DataDirLoad = FigureOpts.DataDirLoad;

StatisticsDir = FigureOpts.StatisticsDir;

FigureDir = FigureOpts.FigureDir;

if ~exist(FigureDir,'dir')

    mkdir(FigureDir);
end

% Historical color palette:
% Red, green, blue, orange, purple and gray.

CM = [ ...
    202, 83, 70; ...
    240,120, 85; ...
     73,139,139; ...
    112,225,161; ...
     46,102,152; ...
     41,157,177; ...
    194,134, 34; ...
    233,182, 94; ...
    128, 87,197; ...
    185,154,205; ...
     76, 79, 84; ...
    200,195,186]/255;

set(groot,'defaultAxesToolbarVisible','off');



%% 1. Atlas resolution and coverage


%% 1.1. Load the results

A = load(fullfile(StatisticsDir, ...
    'Paper3_Layer1_Statistics.mat'),'Stats');

Stats = A.Stats;

SpectralFractions = Stats.NominalFractions;

Factor_Cognition = find(strcmpi( ...
    Stats.FactorNames,'Cognition'));

assert(isscalar(Factor_Cognition), ...
    'Cognition factor not uniquely identified.');

RES = cell(1,4);

DRES = cell(1,4);

for sc = 1:4

    Cortex = load(fullfile(DataDirLoad, ...
        sprintf('Paper3_Scale%d.mat',sc)), ...
        'Results');

    Full = load(fullfile(DataDirLoad, ...
        sprintf('Paper3_Scale%d_WithSC.mat',sc)), ...
        'Results');

    RES{sc}.R2 = Cortex.Results.R2;

    DRES{sc}.R2 = Full.Results.R2 - ...
        Cortex.Results.R2;
end

CurveNames = {'S1','S2','S3','S4'};


%% 1.2. Prediction across cortical scales

Colors = CM([2,4,6,8],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,SpectralFractions,'R2', ...
    Factor_Cognition,'none','L1', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure1_CorticalScales.pdf'), ...
    'ContentType','vector');


%% 1.3. Effect of full-atlas inclusion

Colors = CM([1,3,5,7],:);

YL = [-0.13,0.1];

GSPTB_PlotPaper3Curves( ...
    DRES,SpectralFractions,'R2', ...
    Factor_Cognition,'IQR','L1', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure1_FullAtlasEffect.pdf'), ...
    'ContentType','vector');

clear A Stats Cortex Full RES DRES Fig


%% 2. Structural connectivity properties


%% 2.1. Structural and functional similarities

A = load(fullfile(DataDirLoad, ...
    'Paper3_Layer2_StructureFunction.mat'), ...
    'Out','Metadata');

Out = A.Out;

Out.KValues = A.Metadata.KValues;

Opts = struct();

Opts.ConditionNames = { ...
    'FC','ML','MFA','MADC'};

Opts.Colors = CM([3,5,7,9],:);

Opts.Band = 'sd';

Opts.Alpha = 0.1;

Opts.LineWidth = 2;

Opts.StructureYLim = [0,1];

Opts.FunctionYLim = [-0.2,1];

Opts.TitlePrefix = 'Layer 2';

Figures = GSPTB_PlotStructureFunction(Out,Opts);

exportgraphics(Figures.Structure, ...
    fullfile(FigureDir,'Figure2_Structure.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Function, ...
    fullfile(FigureDir,'Figure2_Function.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Hungarian, ...
    fullfile(FigureDir,'Figure2_Hungarian.pdf'), ...
    'ContentType','vector');


%% 2.2. Load behavioral prediction results

PropertyNames = { ...
    'NormalizedFiberDensity', ...
    'FiberCount', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};

CurveNames = {'NFD','FC','ML','MFA','MADC'};

RES = cell(1,5);

DRES = cell(1,4);

for c = 1:5

    A = load(fullfile(DataDirLoad, ...
        sprintf('Paper3_Property_%s.mat', ...
        PropertyNames{c})),'Results');

    RES{c}.R2 = A.Results.R2;

    if c == 1

        KValues = A.Results.KValues;

        Factor_Cognition = find(strcmpi( ...
            A.Results.FactorNames,'Cognition'));

        assert(isscalar(Factor_Cognition), ...
            'Cognition factor not uniquely identified.');
    end
end


%% 2.3. Absolute prediction performance

Colors = CM([2,4,6,8,10],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L2', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure2_Prediction.pdf'), ...
    'ContentType','vector');


%% 2.4. Prediction differences relative to NFD

for c = 1:4

    DRES{c}.R2 = RES{c+1}.R2 - RES{1}.R2;
end

Colors = CM([3,5,7,9],:);

YL = [-0.1,0.12];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L2', ...
    CurveNames(2:end),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure2_PredictionDifferences.pdf'), ...
    'ContentType','vector');

clear A Out Opts Figures RES DRES Fig


%% 3. Harmonic basis construction


%% 3.1. Structural and functional similarities

A = load(fullfile(DataDirLoad, ...
    'Paper3_Layer3_StructureFunction.mat'), ...
    'Out','Metadata');

Out = A.Out;

Out.KValues = A.Metadata.KValues;

Opts = struct();

Opts.ConditionNames = {'POP AVG','POP CONS'};

Opts.Colors = CM([3,5],:);

Opts.Band = 'sd';

Opts.Alpha = 0.1;

Opts.LineWidth = 2;

Opts.StructureYLim = [0,1];

Opts.FunctionYLim = [0,1];

Opts.TitlePrefix = 'Layer 3';

Figures = GSPTB_PlotStructureFunction(Out,Opts);

exportgraphics(Figures.Structure, ...
    fullfile(FigureDir,'Figure3_Structure.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Function, ...
    fullfile(FigureDir,'Figure3_Function.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Hungarian, ...
    fullfile(FigureDir,'Figure3_Hungarian.pdf'), ...
    'ContentType','vector');


%% 3.2. Load behavioral prediction results

FileNames = { ...
    'Paper3_Property_NormalizedFiberDensity.mat', ...
    'Paper3_Population_AllEdges_AllValues.mat', ...
    'Paper3_Population_ConsensusEdges_AllValues.mat', ...
    'Paper3_ShuffledIndividual_Realization01.mat'};

CurveNames = { ...
    'IND','POP AVG','POP CONS','SHUFFLED'};

RES = cell(1,4);

DRES = cell(1,2);

for c = 1:4

    A = load(fullfile(DataDirLoad, ...
        FileNames{c}),'Results');

    RES{c}.R2 = A.Results.R2;

    if c == 1

        KValues = A.Results.KValues;

        Factor_Cognition = find(strcmpi( ...
            A.Results.FactorNames,'Cognition'));

        assert(isscalar(Factor_Cognition), ...
            'Cognition factor not uniquely identified.');
    end
end


%% 3.3. Absolute prediction performance

Colors = CM([2,4,6,8],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L3', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure3_Prediction.pdf'), ...
    'ContentType','vector');


%% 3.4. Prediction differences relative to IND

for c = 1:2

    DRES{c}.R2 = RES{c+1}.R2 - RES{1}.R2;
end

Colors = CM([3,5],:);

YL = [-0.04,0.13];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L3', ...
    CurveNames(2:3),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure3_PredictionDifferences.pdf'), ...
    'ContentType','vector');

clear A Out Opts Figures RES DRES Fig


%% 4. Affinity graph construction


%% 4.1. Select affinity configurations

KernelNames = { ...
    'gaussian','gaussian','gaussian','gaussian', ...
    'cosine','cosine', ...
    'spearman','spearman','spearman','spearman'};

SparsificationNames = { ...
    'knn','knn','mst','mst', ...
    'knn','mst', ...
    'knn','knn','mst','mst'};

DensityLevels = [ ...
    0.1,0.4,0.1,0.4, ...
    0.1,0.4, ...
    0.1,0.4,0.1,0.4];

NumConditions = numel(KernelNames);

ConditionNames = cell(1,NumConditions);

FileNames = cell(1,NumConditions+1);

FileNames{1} = ...
    'Paper3_Property_NormalizedFiberDensity.mat';

for c = 1:NumConditions

    ConditionNames{c} = sprintf('%s_%s_%g', ...
        KernelNames{c}, ...
        SparsificationNames{c}, ...
        DensityLevels(c));

    FileNames{c+1} = sprintf( ...
        'Paper3_Aff_%s_%s_%02d.mat', ...
        KernelNames{c}, ...
        SparsificationNames{c}, ...
        round(100*DensityLevels(c)));
end

CurveNames = [{'Raw'},ConditionNames];

AffinityColors = CM([1,2,7,8,3,4,5,6,9,10],:);


%% 4.2. Structural and functional similarities

A = load(fullfile(DataDirLoad, ...
    'Paper3_Layer4_StructureFunction.mat'), ...
    'Out','Metadata');

Out = A.Out;

Out.KValues = A.Metadata.KValues;

[Found,Indices] = ismember( ...
    ConditionNames,Out.ConditionNames);

assert(all(Found), ...
    'Missing affinity configuration.');

Out.ProjectorLow = ...
    Out.ProjectorLow(:,:,Indices);

Out.ProjectorHigh = ...
    Out.ProjectorHigh(:,:,Indices);

Out.FCSimilarity = ...
    Out.FCSimilarity(:,:,:,:,Indices);

Out.HungarianPerHarmonic = ...
    Out.HungarianPerHarmonic(:,:,Indices);

Out.ConditionNames = ConditionNames;

Opts = struct();

Opts.ConditionNames = ConditionNames;

Opts.Colors = AffinityColors;

Opts.Band = 'sd';

Opts.Alpha = 0.1;

Opts.LineWidth = 2;

Opts.StructureYLim = [0,1];

Opts.FunctionYLim = [-0.3,1];

Opts.TitlePrefix = 'Layer 4';

Figures = GSPTB_PlotStructureFunction(Out,Opts);

exportgraphics(Figures.Structure, ...
    fullfile(FigureDir,'Figure4_Structure.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Function, ...
    fullfile(FigureDir,'Figure4_Function.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Hungarian, ...
    fullfile(FigureDir,'Figure4_Hungarian.pdf'), ...
    'ContentType','vector');


%% 4.3. Load behavioral prediction results

RES = cell(1,NumConditions+1);

DRES = cell(1,NumConditions);

for c = 1:numel(FileNames)

    A = load(fullfile(DataDirLoad, ...
        FileNames{c}),'Results');

    RES{c}.R2 = A.Results.R2;

    if c == 1

        KValues = A.Results.KValues;

        Factor_Cognition = find(strcmpi( ...
            A.Results.FactorNames,'Cognition'));

        assert(isscalar(Factor_Cognition), ...
            'Cognition factor not uniquely identified.');
    end
end


%% 4.4. Absolute prediction performance

Colors = [CM(12,:);AffinityColors];

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L4', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure4_Prediction.pdf'), ...
    'ContentType','vector');


%% 4.5. Prediction differences relative to raw SC

for c = 1:NumConditions

    DRES{c}.R2 = RES{c+1}.R2 - RES{1}.R2;
end

Colors = AffinityColors;

YL = [-0.15,0.15];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L4', ...
    CurveNames(2:end),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure4_PredictionDifferences.pdf'), ...
    'ContentType','vector');

clear A Out Opts Figures RES DRES Fig


%% 5. Graph shift operators


%% 5.1. Structural and functional similarities

A = load(fullfile(DataDirLoad, ...
    'Paper3_Layer5_StructureFunction.mat'), ...
    'Out','Metadata');

Out = A.Out;

Out.KValues = A.Metadata.KValues;

ConditionNames = { ...
    'Laplacian', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion_05', ...
    'Diffusion_1'};

[Found,Indices] = ismember( ...
    ConditionNames,Out.ConditionNames);

assert(all(Found), ...
    'Missing graph shift operator configuration.');

Out.ProjectorLow = ...
    Out.ProjectorLow(:,:,Indices);

Out.ProjectorHigh = ...
    Out.ProjectorHigh(:,:,Indices);

Out.FCSimilarity = ...
    Out.FCSimilarity(:,:,:,:,Indices);

Out.HungarianPerHarmonic = ...
    Out.HungarianPerHarmonic(:,:,Indices);

Out.ConditionNames = ConditionNames;

Opts = struct();

Opts.ConditionNames = ConditionNames;

Opts.Colors = CM([11,1,7,5,9],:);

Opts.Band = 'sd';

Opts.Alpha = 0.1;

Opts.LineWidth = 2;

Opts.StructureYLim = [0.15,1];

Opts.FunctionYLim = [-0.05,1];

Opts.TitlePrefix = 'Layer 5';

Figures = GSPTB_PlotStructureFunction(Out,Opts);

exportgraphics(Figures.Structure, ...
    fullfile(FigureDir,'Figure5_Structure.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Function, ...
    fullfile(FigureDir,'Figure5_Function.pdf'), ...
    'ContentType','vector');

exportgraphics(Figures.Hungarian, ...
    fullfile(FigureDir,'Figure5_Hungarian.pdf'), ...
    'ContentType','vector');


%% 5.2. Load behavioral prediction results

OperatorNames = { ...
    'Laplacian', ...
    'Normalized', ...
    'Adjacency', ...
    'Modularity', ...
    'Diffusion_05', ...
    'Diffusion_1'};

CurveNames = { ...
    'UnnormL','NormL','Adj','Mod','Diff05','Diff1'};

RES = cell(1,6);

DRES = cell(1,5);

ReferenceIndex = 2;

AlternativeIndices = [1,3,4,5,6];

for c = 1:6

    A = load(fullfile(DataDirLoad, ...
        sprintf('Paper3_GSO_%s.mat', ...
        OperatorNames{c})),'Results');

    RES{c}.R2 = A.Results.R2;

    if c == ReferenceIndex

        KValues = A.Results.KValues;

        Factor_Cognition = find(strcmpi( ...
            A.Results.FactorNames,'Cognition'));

        assert(isscalar(Factor_Cognition), ...
            'Cognition factor not uniquely identified.');
    end
end


%% 5.3. Absolute prediction performance

Colors = CM([12,4,2,8,6,10],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L5', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure5_Prediction.pdf'), ...
    'ContentType','vector');


%% 5.4. Prediction differences relative to NormL

for c = 1:numel(AlternativeIndices)

    idx = AlternativeIndices(c);

    DRES{c}.R2 = RES{idx}.R2 - ...
        RES{ReferenceIndex}.R2;
end

Colors = CM([11,1,7,5,9],:);

YL = [-0.14,0.11];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L5', ...
    CurveNames(AlternativeIndices),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure5_PredictionDifferences.pdf'), ...
    'ContentType','vector');

clear A Out Opts Figures RES DRES Fig


%% 6. Spectral filtering


%% 6.1. Load behavioral prediction results

A = load(fullfile(DataDirLoad, ...
    'Paper3_Property_NormalizedFiberDensity.mat'), ...
    'Results');

Reference = A.Results;

A = load(fullfile(DataDirLoad, ...
    'Paper3_Filter_Layer6A.mat'),'Results');

Filters = A.Results;

KValues = Reference.KValues;

Factor_Cognition = find(strcmpi( ...
    Reference.FactorNames,'Cognition'));

assert(isscalar(Factor_Cognition), ...
    'Cognition factor not uniquely identified.');

FilterNames = { ...
    'Heat_Indices', ...
    'Heat_Power', ...
    'Regularized_Indices', ...
    'Regularized_Power'};

[Found,Indices] = ismember( ...
    FilterNames,Filters.FilterLabels);

assert(all(Found), ...
    'Missing spectral filter configuration.');

CurveNames = [{'Rectangular'},FilterNames];

RES = cell(1,5);

DRES = cell(1,4);

RES{1}.R2 = Reference.R2;

for c = 1:4

    RES{c+1}.R2 = ...
        Filters.R2(:,:,:,:,:,Indices(c));
end


%% 6.2. Absolute prediction performance

Colors = CM([11,1,2,5,6],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L6', ...
    CurveNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure6_Prediction.pdf'), ...
    'ContentType','vector');


%% 6.3. Prediction differences relative to
% rectangular filtering

for c = 1:4

    DRES{c}.R2 = RES{c+1}.R2 - RES{1}.R2;
end

Colors = CM([1,2,5,6],:);

YL = [-0.06,0.23];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L6', ...
    CurveNames(2:end),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure6_PredictionDifferences.pdf'), ...
    'ContentType','vector');

clear A Reference Filters RES DRES Fig


%% 7. Output feature representation


%% 7.1. Load behavioral prediction results

A = load(fullfile(DataDirLoad, ...
    'Paper3_Layer7.mat'),'Results');

Results = A.Results;

KValues = Results.KValues;

Factor_Cognition = find(strcmpi( ...
    Results.FactorNames,'Cognition'));

assert(isscalar(Factor_Cognition), ...
    'Cognition factor not uniquely identified.');

FeatureNames = { ...
    'FC', ...
    'Cov_off', ...
    'Cov_full', ...
    'Energy_Pearson', ...
    'Energy_Cosine'};

[Found,Indices] = ismember( ...
    FeatureNames,Results.FeatureLabels);

assert(all(Found), ...
    'Missing direction-specific feature.');

RES = cell(1,5);

DRES = cell(1,4);

for c = 1:5

    RES{c}.R2 = ...
        Results.R2(:,:,:,:,:,Indices(c));
end


%% 7.2. Direction-specific prediction performance

Colors = CM([11,3,4,5,6],:);

YL = [-0.05,0.225];

GSPTB_PlotPaper3Curves( ...
    RES,KValues,'R2', ...
    Factor_Cognition,'none','L7', ...
    FeatureNames,Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure7_Prediction.pdf'), ...
    'ContentType','vector');


%% 7.3. Prediction differences relative to FC

for c = 1:4

    DRES{c}.R2 = RES{c+1}.R2 - RES{1}.R2;
end

Colors = CM([3,4,5,6],:);

YL = [-0.25,0.07];

GSPTB_PlotPaper3Curves( ...
    DRES,KValues,'R2', ...
    Factor_Cognition,'IQR','L7', ...
    FeatureNames(2:end),Colors,YL);

Fig = gcf;

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure7_PredictionDifferences.pdf'), ...
    'ContentType','vector');


%% 7.4. Joint feature prediction performance

JointNames = { ...
    'LogSDI_Pearson', ...
    'LogSDI_Cosine', ...
    'CrossRegional_Pearson', ...
    'CrossRegional_Cosine', ...
    'CrossOff', ...
    'CrossFull'};

[Found,Indices] = ismember( ...
    JointNames,Results.FeatureLabels);

assert(all(Found), ...
    'Missing joint feature.');

Colors = CM([9,10,1,2,7,8],:);

YL = [-0.05,0.225];

% Joint features are defined only when both
% spectral subspaces are nonempty.

ValidK = KValues < max(KValues);

KPlot = KValues(ValidK);

Fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1150 400]);

T = tiledlayout(Fig,1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for session = 1:2

    ax = nexttile(T,session);

    hold(ax,'on');

    yline(ax,0,'k--','LineWidth',1);

    for c = 1:numel(JointNames)

        Y = Results.R2( ...
            ValidK,:,Factor_Cognition, ...
            session,1,Indices(c));

        Y = reshape(Y,numel(KPlot),[]);

        mu = mean(Y,2,'omitnan');

        plot(ax,KPlot,mu, ...
            'Color',Colors(c,:), ...
            'LineWidth',2, ...
            'DisplayName',JointNames{c});
    end

    xlim(ax,[KValues(1),KValues(end)]);

    ylim(ax,YL);

    grid(ax,'on');

    box(ax,'off');

    set(ax, ...
        'FontName','Arial', ...
        'FontSize',11, ...
        'LineWidth',0.8, ...
        'GridAlpha',0.12, ...
        'Layer','top');
end

exportgraphics(Fig,fullfile(FigureDir, ...
    'Figure7_JointFeatures.pdf'), ...
    'ContentType','vector');

clear A Results RES DRES Fig T


%% 8. Cross-layer prediction curve embeddings

Methods = {'MAD','Spearman'};

DirectionNames = {'Low','High'};

for m = 1:numel(Methods)

    A = load(fullfile(StatisticsDir, ...
        sprintf( ...
        'Paper3_PredictionCurveEmbedding_%s.mat', ...
        Methods{m})),'Out');

    Figures = Paper3_PlotPredictionCurveEmbedding( ...
        A.Out);

    for d = 1:2

        exportgraphics(Figures(d), ...
            fullfile(FigureDir,sprintf( ...
            'CrossLayer_MDS_%s_%s.pdf', ...
            Methods{m},DirectionNames{d})), ...
            'ContentType','vector');
    end
end

clear A Figures


%% 9. Integrated and extended forest plots

A = load(fullfile(StatisticsDir, ...
    'Paper3_Integrated_Statistics.mat'),'Stats');

Stats = A.Stats;


%% 9.1. Integrated forest plot

Fig = Paper3_PlotIntegratedForest_IQR( ...
    Stats.ForestSummary);

exportgraphics(Fig,fullfile(FigureDir, ...
    'CrossLayer_IntegratedForest.pdf'), ...
    'ContentType','vector');


%% 9.2. Extended behavioral forest plot

Fig = Paper3_PlotExtendedBehaviorForest( ...
    Stats.ExtendedBehaviorForest);

exportgraphics(Fig,fullfile(FigureDir, ...
    'CrossLayer_ExtendedBehaviorForest.pdf'), ...
    'ContentType','vector');

clear A Stats Fig