% Validate_CrossLayerConsistency
%
% Description:
%   Cross-layer integration validation of the migrated
%   Paper 3 methodological analysis workflows.
%
%   Evaluates numerical consistency across equivalent
%   methodological configurations implemented in
%   distinct production scripts.
%
%   Layer 2 with normalized fiber density provides the
%   individualized rectangular filtering reference.
%
%   An independent full-spectrum reference is obtained
%   directly from scrubbed and concatenated functional
%   time courses, without harmonic decomposition.
%
% Notes:
%   - Uses 60 empirical participants.
%   - Uses identical family-aware prediction partitions
%     across all methodological layers.
%   - Distinguishes exact historical-path agreement
%     from tolerance-based mathematical equivalence.
%   - Executes terminal-only configurations whenever
%     intermediate spectral cutoffs are unnecessary.
%   - Does not modify production scientific results.
%   - Does not establish full-cohort reproducibility.
%
% Dependencies:
%   Script_Layer1 through Script_Layer7
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_KernelRidgeRegression_MultiTarget
%
% See also:
%   Validate_Layer1
%   Validate_Layer2
%   Validate_Layer3
%   Validate_Layer4
%   Validate_Layer5
%   Validate_Layer6
%   Validate_Layer7



%% 1. Validation initialization

clear;
clc;

Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

RepositoryRoot = fileparts( ...
    fileparts(mfilename('fullpath')));

ValidationTimer = tic;

rng(42,'twister');


TestsPassed = 0;

NumTests = 10;


Tolerance.Projector = 1e-9;

Tolerance.Feature = 1e-6;

Tolerance.Kernel = 1e-6;

Tolerance.Prediction = 1e-5;

Tolerance.Filter = 1e-12;


TemporaryDirectory = tempname;

mkdir(TemporaryDirectory);

Cleanup = onCleanup(@() ...
    RemoveTemporaryDirectory(TemporaryDirectory));


fprintf('\nCross-layer consistency validation\n');

fprintf('==================================\n\n');



%% 2. Shared empirical configuration


%% 2.1. Dataset and prediction settings

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];


Cfg.Data.ToLoad = round(linspace(1,875,60));

Cfg.Prediction.NumOuterSplits = 5;

Cfg.Prediction.NumInnerFolds = 3;

Cfg.Prediction.Lambda = logspace(-4,4,25);


[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

Data = GSPTB_LoadPaper3Data(Cfg,Root);


S = Data.NumSubjects;

R = Data.NumRegions;

NumOuter = Cfg.Prediction.NumOuterSplits;

NumInner = Cfg.Prediction.NumInnerFolds;


assert(S == 60);

assert(R == 216);


KValues = [5,54,108,162,R];

NumK = numel(KValues);

NumEdges = R*(R-1)/2;


Splits = CreateReducedSplits( ...
    Data.FamilyKernel,NumOuter,NumInner);


ExecutionOpts.Root = Root;

ExecutionOpts.ValidationMode = true;

ExecutionOpts.Resume = false;

ExecutionOpts.ToLoad = Cfg.Data.ToLoad;

ExecutionOpts.NumOuterSplits = NumOuter;

ExecutionOpts.NumInnerFolds = NumInner;

ExecutionOpts.Lambda = Cfg.Prediction.Lambda;

ExecutionOpts.Splits = Splits;

ExecutionOpts.KValues = KValues;

ExecutionOpts.SpectralFractions = ...
    [0.025,0.25,0.50,0.75,1];



%% 2.2. Layer 2 reference execution

[Trace2,Directory2] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    2,ExecutionOpts,'Reference');


Reference = Trace2.Properties.NormalizedFiberDensity;


Saved = load(fullfile(Directory2, ...
    'Paper3_Property_NormalizedFiberDensity.mat'), ...
    'Results','PredOpts','Cfg');

ReferenceResults = Saved.Results;

ReferencePredOpts = Saved.PredOpts;


assert(all(ReferenceResults.Completed(:)));

assert(isequal(ReferenceResults.KValues,KValues));


SharedFields = { ...
    'SubjectIndices', ...
    'RegionIndices', ...
    'B', ...
    'FamilyKernel', ...
    'Covariate_REST1', ...
    'Covariate_REST2', ...
    'Splits'};


for f = 1:numel(SharedFields)

    Field = SharedFields{f};

    Shared.(Field) = Trace2.(Field);
end



%% 3. Test 1 - Shared input configuration

assert(isequal( ...
    Shared.SubjectIndices,Data.SubjectIndices));

assert(isequal( ...
    Shared.RegionIndices,Data.RegionIndices));

assert(isequal( ...
    Shared.FamilyKernel,Data.FamilyKernel));

assert(isequal(Shared.Splits,Splits));

assert(isequal( ...
    ReferencePredOpts.Lambda, ...
    ExecutionOpts.Lambda));

assert(~ReferencePredOpts.IncludeIntercept);


TestsPassed = TestsPassed+1;

fprintf('\nTest 1 passed: shared configuration.\n');



%% 4. Test 2 - Independent unfiltered FC reference


%% 4.1. Direct FC computation

Mask = triu(true(R),1);

Threshold = Cfg.Data.ScrubbingThreshold;

DirectFeatures = cell(2,1);

DirectKernels = cell(2,1);

DirectPredictions = cell(2,1);


for session = 1:2

    Features = zeros(S,NumEdges,'single');


    for s = 1:S

        if session == 1

            X = Data.X_REST1{s};

        else

            X = Data.X_REST2{s};
        end


        FD = Data.FramewiseDisplacement( ...
            :,s,(session-1)*2+(1:2));


        XClean = [];

        for run = 1:2

            CurrentFD = FD(:,1,run);

            Keep = isfinite(CurrentFD) & ...
                CurrentFD < Threshold;

            XClean = [XClean;X{run}(Keep,:)];
        end


        assert(size(XClean,1) >= 3);


        % Independent unfiltered Pearson FC.
        XDouble = double(XClean);

        F = corr(XDouble);

        ZeroVar = std(XDouble,0,1) < eps;

        F(ZeroVar,:) = 0;

        F(:,ZeroVar) = 0;


        assert(all(isfinite(F(:))));

        Features(s,:) = single(F(Mask));
    end


    DirectFeatures{session} = Features;


    % Independent Pearson subject similarity kernel.
    Ker = corr(double(Features)');

    assert(all(isfinite(Ker(:))));

    DirectKernels{session} = Ker;


    PredOptsSession = ReferencePredOpts;

    if session == 1

        PredOptsSession.Covariate = ...
            Shared.Covariate_REST1;

    else

        PredOptsSession.Covariate = ...
            Shared.Covariate_REST2;
    end


    DirectPredictions{session} = ...
        GSPTB_KernelRidgeRegression_MultiTarget( ...
        Ker,Shared.B,PredOptsSession);
end


clear Data X FD XClean XDouble F Features;



%% 4.2. Comparison against Layer 2

TerminalComparisons = 0;


TerminalComparisons = TerminalComparisons + ...
    CompareTerminal( ...
    Reference,ReferenceResults,NumK, ...
    DirectFeatures,DirectKernels, ...
    DirectPredictions,Tolerance, ...
    'Layer 2 reference');


TestsPassed = TestsPassed+1;

fprintf(['\nTest 2 passed: independent ', ...
    'unfiltered FC reference.\n']);



%% 5. Test 3 - Layer 1 versus Layer 2

[Trace1,Directory1] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    1,ExecutionOpts,'AllScales');


Current = Trace1.Scales.Scale3;


CheckShared(Current,Shared);

assert(isequal(Current.KValues,KValues));


assert(isequaln(Current.Adj,Reference.Adj));

assert(isequaln(Current.L,Reference.L));

assert(isequaln(Current.U,Reference.U));

assert(isequaln(Current.Lambda,Reference.Lambda));


Saved = load(fullfile(Directory1, ...
    'Paper3_Scale3.mat'),'Results');


CompareRectangular( ...
    Current,Saved.Results, ...
    Reference,ReferenceResults, ...
    NumK,Tolerance,true, ...
    'Layer 1 Scale 3');


TestsPassed = TestsPassed+1;

fprintf('\nTest 3 passed: Layer 1 versus Layer 2.\n');


clear Trace1 Current Saved;

RemoveTemporaryDirectory(Directory1);



%% 6. Test 4 - Normalized Laplacian consistency

CurrentOpts = ExecutionOpts;

CurrentOpts.GSOIndices = [2,5];


[Trace5,Directory5] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    5,CurrentOpts,'EquivalentOperators');


CheckShared(Trace5,Shared);

assert(isequaln(Trace5.Adj,Reference.Adj));


Current = Trace5.Operators.Normalized;


Saved = load(fullfile(Directory5, ...
    'Paper3_GSO_Normalized.mat'),'Results');


CompareProjectors( ...
    Reference.U,Current.U, ...
    KValues,Tolerance.Projector, ...
    'Normalized Laplacian');


CompareRectangular( ...
    Current,Saved.Results, ...
    Reference,ReferenceResults, ...
    NumK,Tolerance,false, ...
    'Layer 5 normalized Laplacian');


TestsPassed = TestsPassed+1;

fprintf(['\nTest 4 passed: normalized ', ...
    'Laplacian consistency.\n']);



%% 7. Test 5 - Diffusion alpha = 0 consistency

Current = Trace5.Operators.Diffusion_0;


Saved = load(fullfile(Directory5, ...
    'Paper3_GSO_Diffusion_0.mat'),'Results');


CompareProjectors( ...
    Reference.U,Current.U, ...
    KValues,Tolerance.Projector, ...
    'Diffusion alpha = 0');


CompareRectangular( ...
    Current,Saved.Results, ...
    Reference,ReferenceResults, ...
    NumK,Tolerance,false, ...
    'Layer 5 diffusion alpha = 0');


TestsPassed = TestsPassed+1;

fprintf('\nTest 5 passed: diffusion consistency.\n');


clear Trace5 Current Saved;

RemoveTemporaryDirectory(Directory5);



%% 8. Test 6 - Layer 7 rectangular FC consistency

[Trace7,Directory7] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    7,ExecutionOpts,'FeatureRepresentations');


CheckShared(Trace7,Shared);

assert(isequaln(Trace7.Adj,Reference.Adj));


Saved = load(fullfile(Directory7, ...
    'Paper3_Layer7.mat'),'Results');


assert(strcmp(Saved.Results.FeatureLabels{1},'FC'));


% Extract the FC feature configuration.
Current = ExtractFeatureConfiguration( ...
    Trace7,NumK,1);


CurrentResults = ExtractPredictionConfiguration( ...
    Saved.Results,1);


CompareProjectors( ...
    Reference.U,Trace7.U, ...
    KValues,Tolerance.Projector, ...
    'Layer 7 harmonic basis');


CompareRectangular( ...
    Current,CurrentResults, ...
    Reference,ReferenceResults, ...
    NumK,Tolerance,false, ...
    'Layer 7 rectangular FC');


TerminalComparisons = TerminalComparisons + ...
    CompareTerminal( ...
    Current,CurrentResults,NumK, ...
    DirectFeatures,DirectKernels, ...
    DirectPredictions,Tolerance, ...
    'Layer 7 rectangular FC');


TestsPassed = TestsPassed+1;

fprintf('\nTest 6 passed: Layer 7 versus Layer 2.\n');


clear Trace7 Current CurrentResults Saved;

RemoveTemporaryDirectory(Directory7);



%% 9. Test 7 - Structural and operator equivalence


%% 9.1. Structural connectivity properties

PropertyNames = fieldnames(Trace2.Properties);

assert(numel(PropertyNames) == 5);


for p = 1:numel(PropertyNames)

    Name = PropertyNames{p};

    Current = Trace2.Properties.(Name);


    Saved = load(fullfile(Directory2, ...
        sprintf('Paper3_Property_%s.mat',Name)), ...
        'Results');


    TerminalComparisons = TerminalComparisons + ...
        CompareTerminal( ...
        Current,Saved.Results,NumK, ...
        DirectFeatures,DirectKernels, ...
        DirectPredictions,Tolerance, ...
        ['Layer 2 ',Name]);
end


clear Trace2 Current Saved;

RemoveTemporaryDirectory(Directory2);



%% 9.2. All graph shift operators

TerminalOpts = ExecutionOpts;

TerminalOpts.KValues = R;


CurrentOpts = TerminalOpts;

CurrentOpts.GSOIndices = 1:7;


[Trace5,Directory5] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    5,CurrentOpts,'TerminalOperators');


CheckShared(Trace5,Shared);


OperatorNames = fieldnames(Trace5.Operators);

assert(numel(OperatorNames) == 7);


for g = 1:numel(OperatorNames)

    Name = OperatorNames{g};

    Current = Trace5.Operators.(Name);


    Saved = load(fullfile(Directory5, ...
        sprintf('Paper3_GSO_%s.mat',Name)), ...
        'Results');


    TerminalComparisons = TerminalComparisons + ...
        CompareTerminal( ...
        Current,Saved.Results,1, ...
        DirectFeatures,DirectKernels, ...
        DirectPredictions,Tolerance, ...
        ['Layer 5 ',Name]);
end


TestsPassed = TestsPassed+1;

fprintf(['\nTest 7 passed: structural property ', ...
    'and graph operator equivalence.\n']);


clear Trace5 Current Saved;

RemoveTemporaryDirectory(Directory5);



%% 10. Test 8 - Harmonic basis equivalence

CurrentOpts = TerminalOpts;

CurrentOpts.PopulationMethods = 1:4;

CurrentOpts.ShuffledRealizations = 1;


[Trace3,Directory3] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    3,CurrentOpts,'TerminalHarmonicBases');


CheckShared(Trace3,Shared);


assert(numel(Trace3.Configurations) == 5);


for c = 1:numel(Trace3.Configurations)

    Configuration = Trace3.Configurations(c);

    Name = Configuration.Name;

    Current = Trace3.Bases.(Name);


    Saved = load(fullfile(Directory3, ...
        Configuration.OutputFilename),'Results');


    assert(all(Saved.Results.Completed(:)));


    for no = 1:NumOuter

        Label = sprintf( ...
            'Layer 3 %s outer %d',Name,no);


        Features = Current.Features{1,no};


        for session = 1:2

            for direction = 1:2

                CompareNumeric( ...
                    Features{session,direction}, ...
                    DirectFeatures{session}, ...
                    Tolerance.Feature, ...
                    [Label,' FC']);


                CompareNumeric( ...
                    Current.Kernels{ ...
                    1,no,session,direction}, ...
                    DirectKernels{session}, ...
                    Tolerance.Kernel, ...
                    [Label,' kernel']);


                ComparePredictionSlice( ...
                    Saved.Results,1,no, ...
                    session,direction, ...
                    DirectPredictions{session},no, ...
                    Tolerance,Label);


                TerminalComparisons = ...
                    TerminalComparisons+1;
            end
        end
    end
end


TestsPassed = TestsPassed+1;

fprintf('\nTest 8 passed: harmonic basis equivalence.\n');


clear Trace3 Current Saved Features;

RemoveTemporaryDirectory(Directory3);



%% 11. Test 9 - Affinity and smooth filter equivalence


%% 11.1. Affinity graph configurations

CurrentOpts = TerminalOpts;

CurrentOpts.AffinityIndices = 1:24;


[Trace4,Directory4] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    4,CurrentOpts,'TerminalAffinityGraphs');


CheckShared(Trace4,Shared);


assert(numel(Trace4.Configurations) == 24);


for c = 1:numel(Trace4.Configurations)

    Configuration = Trace4.Configurations(c);

    Name = Configuration.Label;

    Current = Trace4.AffinityGraphs.(Name);


    Saved = load(fullfile(Directory4, ...
        Configuration.OutputFilename),'Results');


    TerminalComparisons = TerminalComparisons + ...
        CompareTerminal( ...
        Current,Saved.Results,1, ...
        DirectFeatures,DirectKernels, ...
        DirectPredictions,Tolerance, ...
        ['Layer 4 ',Name]);
end


clear Trace4 Current Saved;

RemoveTemporaryDirectory(Directory4);



%% 11.2. Smooth spectral filters

[Trace6,Directory6] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    6,TerminalOpts,'TerminalSmoothFilters');


CheckShared(Trace6,Shared);


Saved = load(fullfile(Directory6, ...
    'Paper3_Filter_Layer6A.mat'),'Results');


assert(numel(Saved.Results.FilterLabels) == 4);


% All full-spectrum filter weights must equal one.
Weights = Trace6.Filters{1};

CompareNumeric( ...
    Weights,ones(size(Weights)), ...
    Tolerance.Filter, ...
    'Layer 6 full-spectrum filter weights');


for f = 1:4

    Name = Saved.Results.FilterLabels{f};


    Current = ExtractFeatureConfiguration( ...
        Trace6,1,f);


    CurrentResults = ExtractPredictionConfiguration( ...
        Saved.Results,f);


    TerminalComparisons = TerminalComparisons + ...
        CompareTerminal( ...
        Current,CurrentResults,1, ...
        DirectFeatures,DirectKernels, ...
        DirectPredictions,Tolerance, ...
        ['Layer 6 ',Name]);
end


TestsPassed = TestsPassed+1;

fprintf(['\nTest 9 passed: affinity graph and ', ...
    'smooth filter equivalence.\n']);


clear Trace6 Current CurrentResults Saved Weights;

RemoveTemporaryDirectory(Directory6);



%% 12. Test 10 - Global terminal consistency

% One initial Layer 2 reference comparison.
ExpectedComparisons = 2*2;

% Layer 7 rectangular FC.
ExpectedComparisons = ExpectedComparisons+2*2;

% Five structural connectivity properties.
ExpectedComparisons = ExpectedComparisons+5*2*2;

% Seven graph shift operators.
ExpectedComparisons = ExpectedComparisons+7*2*2;

% Five outer-dependent harmonic configurations.
ExpectedComparisons = ExpectedComparisons+ ...
    5*NumOuter*2*2;

% Twenty-four affinity configurations.
ExpectedComparisons = ExpectedComparisons+24*2*2;

% Four smooth filter configurations.
ExpectedComparisons = ExpectedComparisons+4*2*2;


assert(TerminalComparisons == ExpectedComparisons, ...
    'Unexpected terminal comparison count.');


TestsPassed = TestsPassed+1;

fprintf('\nTest 10 passed: global terminal consistency.\n');



%% 13. Validation summary

assert(TestsPassed == NumTests);


fprintf('\n==================================\n');

fprintf('Cross-layer validation summary\n');

fprintf('==================================\n\n');


fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Shared spectral cutoffs: %d\n',NumK);

fprintf('Outer prediction splits: %d\n',NumOuter);

fprintf('Terminal comparisons: %d\n', ...
    TerminalComparisons);

fprintf('Tests passed: %d/%d\n', ...
    TestsPassed,NumTests);

fprintf('Total validation time: %.2f seconds\n', ...
    toc(ValidationTimer));


clear Cleanup;

assert(~isfolder(TemporaryDirectory));

fprintf('Temporary validation outputs removed.\n');

fprintf('\nCross-layer consistency validation PASSED.\n');



%% Local function - Execute production layer

function [Trace,Directory] = ExecuteLayer( ...
    RepositoryRoot,TemporaryDirectory, ...
    Layer,ExecutionOpts,Label)

    Directory = fullfile(TemporaryDirectory, ...
        sprintf('Layer%d_%s',Layer,Label));

    mkdir(Directory);


    ExecutionOpts.DataDirSave = Directory;


    ScriptFile = fullfile(RepositoryRoot, ...
        'scripts',sprintf('Script_Layer%d.m',Layer));


    assert(isfile(ScriptFile));


    RunProductionScript(ScriptFile,ExecutionOpts);


    TraceFile = fullfile(Directory, ...
        sprintf('Layer%d_ValidationTrace.mat',Layer));


    assert(isfile(TraceFile));


    Saved = load(TraceFile,'ValidationTrace');

    Trace = Saved.ValidationTrace;
end



%% Local function - Isolated production execution

function RunProductionScript(ScriptFile,ExecutionOpts)

    run(ScriptFile);
end



%% Local function - Shared input consistency

function CheckShared(Current,Reference)

    Fields = fieldnames(Reference);


    for f = 1:numel(Fields)

        Name = Fields{f};

        assert(isfield(Current,Name), ...
            'Missing shared field: %s.',Name);

        assert(isequaln( ...
            Current.(Name),Reference.(Name)), ...
            'Shared input mismatch: %s.',Name);
    end
end



%% Local function - Numerical comparison

function Error = CompareNumeric(A,B,Tolerance,Label)

    assert(isequal(size(A),size(B)), ...
        '%s: incompatible dimensions.',Label);


    assert(isequal(isnan(A),isnan(B)), ...
        '%s: incompatible NaN patterns.',Label);


    assert(~any(isinf(A(:))) && ...
        ~any(isinf(B(:))), ...
        '%s: infinite values encountered.',Label);


    Valid = isfinite(A) & isfinite(B);


    if any(Valid(:))

        Error = max(abs( ...
            double(A(Valid))-double(B(Valid))));

    else

        Error = 0;
    end


    assert(Error <= Tolerance, ...
        '%s: error %.12g exceeds tolerance %.12g.', ...
        Label,Error,Tolerance);
end



%% Local function - Spectral projector consistency

function CompareProjectors( ...
    UReference,UCurrent,KValues,Tolerance,Label)

    assert(numel(UReference) == numel(UCurrent));


    MaxError = 0;


    for s = 1:numel(UReference)

        A = double(UReference{s});

        B = double(UCurrent{s});


        R = size(A,2);

        assert(isequal(size(A),size(B)));


        for k = 1:numel(KValues)

            K = KValues(k);


            Indices = {1:K,R-K+1:R};


            for direction = 1:2

                I = Indices{direction};

                PA = A(:,I)*A(:,I)';

                PB = B(:,I)*B(:,I)';


                Error = CompareNumeric( ...
                    PA,PB,Tolerance,Label);


                MaxError = max(MaxError,Error);
            end
        end
    end


    fprintf('%s: maximum projector error %.12g\n', ...
        Label,MaxError);
end



%% Local function - Rectangular workflow consistency

function CompareRectangular( ...
    Current,CurrentResults, ...
    Reference,ReferenceResults, ...
    NumK,Tolerance,RequireExact,Label)

    assert(all(CurrentResults.Completed(:)));

    assert(isequal( ...
        CurrentResults.KValues, ...
        ReferenceResults.KValues));


    if RequireExact

        FeatureTolerance = 0;

        KernelTolerance = 0;

        PredictionTolerance = 0;

    else

        FeatureTolerance = Tolerance.Feature;

        KernelTolerance = Tolerance.Kernel;

        PredictionTolerance = Tolerance.Prediction;
    end


    MaxFeature = 0;

    MaxKernel = 0;


    for k = 1:NumK

        A = Current.Features{k};

        B = Reference.Features{k};


        for session = 1:2

            for direction = 1:2

                CurrentFeatures = A{session,direction};

                ReferenceFeatures = B{session,direction};


                if RequireExact

                    assert(isequaln( ...
                        CurrentFeatures, ...
                        ReferenceFeatures));
                end


                Error = CompareNumeric( ...
                    CurrentFeatures,ReferenceFeatures, ...
                    FeatureTolerance,[Label,' FC']);


                MaxFeature = max(MaxFeature,Error);


                Error = CompareNumeric( ...
                    Current.Kernels{k,session,direction}, ...
                    Reference.Kernels{k,session,direction}, ...
                    KernelTolerance,[Label,' kernel']);


                MaxKernel = max(MaxKernel,Error);
            end
        end
    end


    MaxR2 = CompareNumeric( ...
        CurrentResults.R2,ReferenceResults.R2, ...
        PredictionTolerance,[Label,' R2']);


    MaxAdjusted = CompareNumeric( ...
        CurrentResults.R2_Cova, ...
        ReferenceResults.R2_Cova, ...
        PredictionTolerance,[Label,' adjusted R2']);


    assert(isequaln( ...
        CurrentResults.LambdaOpt, ...
        ReferenceResults.LambdaOpt), ...
        '%s: selected lambda mismatch.',Label);


    fprintf('\n%s\n',Label);

    fprintf('  Maximum feature error: %.12g\n', ...
        MaxFeature);

    fprintf('  Maximum kernel error: %.12g\n', ...
        MaxKernel);

    fprintf('  Maximum R2 error: %.12g\n',MaxR2);

    fprintf('  Maximum adjusted R2 error: %.12g\n', ...
        MaxAdjusted);

    fprintf('  Selected lambdas: exact\n');
end



%% Local function - Terminal workflow consistency

function NumComparisons = CompareTerminal( ...
    Current,Results,k, ...
    DirectFeatures,DirectKernels, ...
    DirectPredictions,Tolerance,Label)

    assert(all(Results.Completed(:)));


    Features = Current.Features{k};

    NumOuter = size(Results.R2,2);


    MaxFeature = 0;

    MaxKernel = 0;

    MaxR2 = 0;

    MaxAdjusted = 0;


    NumComparisons = 0;


    for session = 1:2

        for direction = 1:2

            Error = CompareNumeric( ...
                Features{session,direction}, ...
                DirectFeatures{session}, ...
                Tolerance.Feature,[Label,' FC']);


            MaxFeature = max(MaxFeature,Error);


            Error = CompareNumeric( ...
                Current.Kernels{k,session,direction}, ...
                DirectKernels{session}, ...
                Tolerance.Kernel,[Label,' kernel']);


            MaxKernel = max(MaxKernel,Error);


            for no = 1:NumOuter

                [ErrorR2,ErrorAdjusted] = ...
                    ComparePredictionSlice( ...
                    Results,k,no,session,direction, ...
                    DirectPredictions{session},no, ...
                    Tolerance,Label);


                MaxR2 = max(MaxR2,ErrorR2);

                MaxAdjusted = max( ...
                    MaxAdjusted,ErrorAdjusted);
            end


            NumComparisons = NumComparisons+1;
        end
    end


    fprintf('\n%s: terminal consistency\n',Label);

    fprintf('  Maximum feature error: %.12g\n', ...
        MaxFeature);

    fprintf('  Maximum kernel error: %.12g\n', ...
        MaxKernel);

    fprintf('  Maximum R2 error: %.12g\n',MaxR2);

    fprintf('  Maximum adjusted R2 error: %.12g\n', ...
        MaxAdjusted);

    fprintf('  Selected lambdas: exact\n');
end



%% Local function - Prediction slice comparison

function [ErrorR2,ErrorAdjusted] = ...
    ComparePredictionSlice( ...
    Results,k,no,session,direction, ...
    Reference,ReferenceOuter,Tolerance,Label)

    CurrentR2 = reshape( ...
        Results.R2(k,no,:,session,direction),1,[]);

    CurrentAdjusted = reshape( ...
        Results.R2_Cova(k,no,:,session,direction),1,[]);

    CurrentLambda = reshape( ...
        Results.LambdaOpt(k,no,:,session,direction),1,[]);


    ErrorR2 = CompareNumeric( ...
        CurrentR2,Reference.R2(ReferenceOuter,:), ...
        Tolerance.Prediction,[Label,' R2']);


    ErrorAdjusted = CompareNumeric( ...
        CurrentAdjusted, ...
        Reference.R2_Cova(ReferenceOuter,:), ...
        Tolerance.Prediction,[Label,' adjusted R2']);


    assert(isequaln( ...
        CurrentLambda, ...
        Reference.LambdaOpt(ReferenceOuter,:)), ...
        '%s: selected lambda mismatch.',Label);
end



%% Local function - Extract feature configuration

function Current = ExtractFeatureConfiguration( ...
    Trace,NumK,Index)

    Current.Features = cell(NumK,1);

    Current.Kernels = cell(NumK,2,2);


    for k = 1:NumK

        Features = Trace.Features{k};

        Current.Features{k} = Features(:,:,Index);


        for session = 1:2

            for direction = 1:2

                Current.Kernels{k,session,direction} = ...
                    Trace.Kernels{ ...
                    k,session,direction,Index};
            end
        end
    end
end



%% Local function - Extract prediction configuration

function Current = ExtractPredictionConfiguration( ...
    Results,Index)

    Current.KValues = Results.KValues;

    Current.Completed = Results.Completed;


    Current.R2 = Results.R2(:,:,:,:,:,Index);

    Current.R2_Cova = Results.R2_Cova(:,:,:,:,:,Index);

    Current.LambdaOpt = Results.LambdaOpt(:,:,:,:,:,Index);
end



%% Local function - Reduced family-aware partitions

function Splits = CreateReducedSplits( ...
    FamilyKernel,NumOuter,NumInner)

    S = size(FamilyKernel,1);


    assert(isequal(size(FamilyKernel),[S,S]));

    assert(isequal(FamilyKernel,FamilyKernel'));

    assert(all(diag(FamilyKernel) == 1));


    FamilyGraph = graph(logical(FamilyKernel-eye(S)));

    FamilyID = conncomp(FamilyGraph);

    Families = unique(FamilyID);

    NumFamilies = numel(Families);


    Members = cell(NumFamilies,1);


    for f = 1:NumFamilies

        Members{f} = find(FamilyID == Families(f));
    end


    Splits.leftout = cell(1,NumOuter);

    Splits.tt = cell(1,NumOuter);

    Splits.test = cell(1,NumOuter);

    Splits.train = cell(1,NumOuter);


    TargetTestSize = round(0.2*S);


    for no = 1:NumOuter

        FamilyOrder = randperm(NumFamilies);

        TestFamilies = [];

        TestSubjects = [];


        for f = FamilyOrder

            TestFamilies = [TestFamilies,f];

            TestSubjects = [TestSubjects,Members{f}];


            if numel(TestSubjects) >= TargetTestSize

                break;
            end
        end


        TestSubjects = sort(TestSubjects);

        TrainSubjects = setdiff(1:S,TestSubjects);


        Splits.leftout{no} = TestSubjects;

        Splits.tt{no} = TrainSubjects;


        assert(isempty(intersect( ...
            TrainSubjects,TestSubjects)));

        assert(isequal( ...
            sort([TrainSubjects,TestSubjects]),1:S));

        assert(~any(FamilyKernel( ...
            TrainSubjects,TestSubjects),'all'));


        TrainFamilies = setdiff( ...
            FamilyOrder,TestFamilies,'stable');


        FoldMembers = cell(1,NumInner);

        FoldSizes = zeros(1,NumInner);


        for f = TrainFamilies

            [~,Fold] = min(FoldSizes);

            FoldMembers{Fold} = [ ...
                FoldMembers{Fold},Members{f}];

            FoldSizes(Fold) = numel(FoldMembers{Fold});
        end


        Splits.test{no} = cell(1,NumInner);

        Splits.train{no} = cell(1,NumInner);


        AllValidationSubjects = [];


        for ni = 1:NumInner

            ValidationSubjects = sort(FoldMembers{ni});

            InnerTrainSubjects = setdiff( ...
                TrainSubjects,ValidationSubjects);


            Splits.test{no}{ni} = ValidationSubjects;

            Splits.train{no}{ni} = InnerTrainSubjects;


            assert(~isempty(ValidationSubjects));

            assert(~isempty(InnerTrainSubjects));

            assert(isempty(intersect( ...
                ValidationSubjects,InnerTrainSubjects)));

            assert(isequal( ...
                sort([ValidationSubjects, ...
                InnerTrainSubjects]),TrainSubjects));

            assert(~any(FamilyKernel( ...
                ValidationSubjects, ...
                InnerTrainSubjects),'all'));


            AllValidationSubjects = [ ...
                AllValidationSubjects,ValidationSubjects];
        end


        assert(isequal( ...
            sort(AllValidationSubjects),TrainSubjects));
    end
end



%% Local function - Temporary output removal

function RemoveTemporaryDirectory(Directory)

    if isfolder(Directory)

        rmdir(Directory,'s');
    end
end
