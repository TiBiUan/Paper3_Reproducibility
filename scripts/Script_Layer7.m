% Script_Layer7
%
% Description:
%   Paper 3 - Layer 7: Feature representations.
%
%   Investigates how alternative regional and
%   interregional feature representations influence
%   behavioral prediction following graph spectral
%   filtering.
%
%   Individualized connectome harmonics are computed
%   from normalized fiber density structural
%   connectivity matrices.
%
%   Rectangular low- and high-pass filters are applied
%   across a range of spectral cutoffs. Direction-
%   specific and joint feature representations are
%   subsequently used to construct subject similarity
%   kernels for nested kernel ridge regression.
%
% Feature representations:
%   1.  Functional connectivity
%   2.  Covariance (off-diagonal)
%   3.  Covariance (including diagonal)
%   4.  Regional variance (Pearson)
%   5.  Regional variance (cosine)
%   6.  Regional energy (Pearson)
%   7.  Regional energy (cosine)
%   8.  Log-SDI (Pearson)
%   9.  Log-SDI (cosine)
%   10. Regional cross-frequency moments (Pearson)
%   11. Regional cross-frequency moments (cosine)
%   12. Cross-frequency matrix (off-diagonal)
%   13. Cross-frequency matrix (full)
%
% Notes:
%   - The historical numerical and methodological
%     conventions are retained.
%   - The structural adjacency diagonal is retained.
%   - Fourier coefficients and feature matrices are
%     stored in single precision.
%   - Filtered signal reconstruction and subject
%     similarity kernels use double precision.
%   - Joint features are stored at direction index 1.
%   - Joint features are excluded at the terminal
%     full-spectrum cutoff.
%   - Archived family-aware prediction partitions
%     are used without regeneration.
%   - Historical FD adjustment without an intercept
%     is retained.
%   - Results are saved after each completed cutoff.
%
% Outputs:
%   Paper3_Layer7.mat
%
%   Contains Results, PredOpts and Cfg.
%
%   Prediction result dimensions:
%       Cutoff x outer split x behavioral factor x
%       session x filter direction x feature
%
% Dependencies:
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_LoadPredictionSplits
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ComputeSpectralFilter
%   GSPTB_ReconstructFilteredSignal
%   GSPTB_ComputeRegionalFeatures
%   GSPTB_ComputeJointRegionalFeatures
%   GSPTB_ComputeSubjectSimilarityKernel
%   GSPTB_KernelRidgeRegression_MultiTarget



%% 1. User-defined execution settings

% Optional execution settings can be supplied by
% a calling validation script.
if ~exist('ExecutionOpts','var')

    clear;
    clc;

    ExecutionOpts = struct();
end

if ~isfield(ExecutionOpts,'Root')

    ExecutionOpts.Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';
end

if ~isfield(ExecutionOpts,'DataDirSave')

    ExecutionOpts.DataDirSave = '/Users/bolton/Desktop/Paper3_Reproducibility/Results';
end

if ~isfield(ExecutionOpts,'ValidationMode')

    ExecutionOpts.ValidationMode = false;
end

% Optional selective recomputation of joint features.
if ~isfield(ExecutionOpts,'JointOnly')

    ExecutionOpts.JointOnly = false;
end

assert(islogical(ExecutionOpts.JointOnly) && ...
    isscalar(ExecutionOpts.JointOnly));

assert(~(ExecutionOpts.ValidationMode && ...
    ExecutionOpts.JointOnly), ...
    'Joint-only execution is not supported in validation mode.');

Root = ExecutionOpts.Root;

DataDirSave = ExecutionOpts.DataDirSave;

ExecutionTimer = tic;

% Create the output directory if necessary.
if ~exist(DataDirSave,'dir')

    mkdir(DataDirSave);
end

OutputFile = fullfile( ...
    DataDirSave,'Paper3_Layer7.mat');

% Selective recomputation uses a separate output archive.
% The existing production archive remains untouched.
if ExecutionOpts.JointOnly

    OutputFile = fullfile( ...
        DataDirSave,'Paper3_Layer7_JointOnly.mat');

    fprintf('Selective execution: joint features only.\n');
end

% Validation intermediates are stored separately
% from the production result file.
if ExecutionOpts.ValidationMode

    ValidationTrace = struct();
end



%% 2. Configuration and data initialization


%% 2.1. Analysis configuration

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

% Reduced-cohort settings are permitted only during
% explicit integration validation.
if ExecutionOpts.ValidationMode

    Cfg.Data.ToLoad = ExecutionOpts.ToLoad;

    Cfg.Prediction.NumOuterSplits = ...
        ExecutionOpts.NumOuterSplits;

    Cfg.Prediction.NumInnerFolds = ...
        ExecutionOpts.NumInnerFolds;

    Cfg.Prediction.Lambda = ExecutionOpts.Lambda;
end

% Load geometry and derive atlas-dependent settings.
[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

if ExecutionOpts.ValidationMode

    Cfg.Filtering.KValues = ExecutionOpts.KValues;
end

% Load functional, behavioral and family data.
Data = GSPTB_LoadPaper3Data(Cfg,Root);


%% 2.2. Dataset dimensions and spectral cutoffs

S = Data.NumSubjects;

R = Data.NumRegions;

NumSessions = numel(Cfg.Tasks.Names);

KValues = Cfg.Filtering.KValues;

NumK = numel(KValues);

assert(NumSessions == 2, ...
    'Layer 7 requires two resting-state sessions.');

assert(isequal(Cfg.Tasks.Names,{'REST1','REST2'}), ...
    'Unexpected resting-state session configuration.');

assert(all(Cfg.Tasks.NumRuns == 2), ...
    'Layer 7 requires two acquisitions per session.');


%% 2.3. Structural connectivity

% Load normalized fiber density adjacency matrices.
% The original adjacency diagonal is retained.
Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,Root,'NormalizedFiberDensity');

if ExecutionOpts.ValidationMode

    ValidationTrace.Adj = Adj;

    ValidationTrace.SubjectIndices = ...
        Data.SubjectIndices;

    ValidationTrace.RegionIndices = ...
        Data.RegionIndices;
end


%% 2.4. Initialization summary

fprintf('Paper 3 - Layer 7: Feature representations\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Resting-state sessions: %d\n',NumSessions);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Structural property: NormalizedFiberDensity\n');



%% 3. Behavioral prediction initialization


%% 3.1. Shared prediction settings

PredOpts = struct();

PredOpts.NumOuterSplits = ...
    Cfg.Prediction.NumOuterSplits;

PredOpts.NumInnerFolds = ...
    Cfg.Prediction.NumInnerFolds;

PredOpts.LeftOutFraction = ...
    Cfg.Prediction.LeftOutFraction;

PredOpts.Lambda = Cfg.Prediction.Lambda;

PredOpts.FamilyKernel = Data.FamilyKernel;

% Explicitly retain the historical FD adjustment.
PredOpts.IncludeIntercept = false;


%% 3.2. Session-specific motion covariates

FDAll = Data.FramewiseDisplacement;

% Preserve the historical mean FD computation,
% including frames subsequently removed by scrubbing.
PredOpts.Covariate_REST1 = reshape( ...
    mean(FDAll(:,:,1:2),[1 3],'omitnan'),[],1);

PredOpts.Covariate_REST2 = reshape( ...
    mean(FDAll(:,:,3:4),[1 3],'omitnan'),[],1);

assert(all(isfinite(PredOpts.Covariate_REST1)), ...
    'REST1 motion covariates contain nonfinite values.');

assert(all(isfinite(PredOpts.Covariate_REST2)), ...
    'REST2 motion covariates contain nonfinite values.');


%% 3.3. Prediction partitions

if ExecutionOpts.ValidationMode

    % Reduced-cohort partitions are generated and
    % independently checked by the validation script.
    PredOpts.Splits = ExecutionOpts.Splits;

    SplitInfo = [];

else

    % Production execution always uses the archived
    % full-cohort prediction partitions.
    [PredOpts.Splits,SplitInfo] = ...
        GSPTB_LoadPredictionSplits(Cfg,Data,Root);
end

NumOuter = PredOpts.NumOuterSplits;


%% 3.4. Behavioral targets

FactorNames = Cfg.Behavior.Names;

NumFactors = numel(FactorNames);

B = zeros(S,NumFactors);

for t = 1:NumFactors

    B(:,t) = double( ...
        Data.FactorScores.(FactorNames{t})(:));
end

assert(all(isfinite(B(:))), ...
    'Behavioral targets contain nonfinite values.');

fprintf('Behavioral targets: %d\n',NumFactors);

fprintf('Outer prediction splits: %d\n',NumOuter);

fprintf('Inner folds: %d\n',PredOpts.NumInnerFolds);

fprintf('Regularization values: %d\n', ...
    numel(PredOpts.Lambda));

if ExecutionOpts.ValidationMode

    ValidationTrace.B = B;

    ValidationTrace.Covariate_REST1 = ...
        PredOpts.Covariate_REST1;

    ValidationTrace.Covariate_REST2 = ...
        PredOpts.Covariate_REST2;

    ValidationTrace.FamilyKernel = ...
        PredOpts.FamilyKernel;

    ValidationTrace.Splits = PredOpts.Splits;
end



%% 4. Individualized connectome harmonics

HarmonicsTimer = tic;

U = cell(S,1);

for s = 1:S

    % Preserve the original double-precision graph
    % operator computation.
    A = double(Adj{s});

    [G,Info] = GSPTB_ComputeGraphOperator( ...
        A,'normalized',0);

    U{s} = GSPTB_ComputeSortedHarmonics( ...
        G,Info.Order);

    if mod(s,100) == 0 || s == S

        fprintf('Harmonics: %d/%d participants\n',s,S);
    end
end

% Structural matrices are no longer required.
clear Adj A G Info;

fprintf('Harmonic computation: %.2f seconds\n', ...
    toc(HarmonicsTimer));



%% 5. Graph Fourier coefficient caching

PreprocessingTimer = tic;

% Each entry contains a Tclean-by-R single-precision
% matrix of graph Fourier coefficients.
XHatCache = cell(S,NumSessions);

for s = 1:S

    for session = 1:NumSessions

        VariableName = ['X_',Cfg.Tasks.Names{session}];

        X = Data.(VariableName){s};

        RunIndices = (session-1)*2+(1:2);

        FD = FDAll(:,s,RunIndices);

        % Scrub and concatenate both acquisitions,
        % then project onto individualized harmonics.
        XHat = GSPTB_ComputeGraphFourierCoefficients( ...
            U{s},X,FD,Cfg.Data.ScrubbingThreshold);

        % Retain the historical cache precision.
        XHatCache{s,session} = single(XHat);
    end

    if mod(s,100) == 0 || s == S

        fprintf(['Spectral preprocessing: ' ...
            '%d/%d participants\n'],s,S);
    end
end

% Preserve participant identifiers for result metadata
% before releasing the original functional data.
SubjectIndices = Data.SubjectIndices;

clear Data FDAll FD X XHat;

fprintf('Spectral preprocessing: %.2f seconds\n', ...
    toc(PreprocessingTimer));

if ExecutionOpts.ValidationMode

    ValidationTrace.U = U;

    ValidationTrace.XHatCache = XHatCache;
end



%% 6. Feature representation configuration


%% 6.1. Matrix vectorization masks

% Upper triangle excluding the diagonal.
MaskOff = triu(true(R),1);

% Upper triangle including the diagonal.
MaskFull = triu(true(R),0);

% All off-diagonal elements of an asymmetric matrix.
OffCrossMask = ~eye(R);

NumEdges = nnz(MaskOff);



%% 6.2. Feature labels and dimensions

FeatureLabels = { ...
    'FC', ...
    'Cov_off', ...
    'Cov_full', ...
    'Variance_Pearson', ...
    'Variance_Cosine', ...
    'Energy_Pearson', ...
    'Energy_Cosine', ...
    'LogSDI_Pearson', ...
    'LogSDI_Cosine', ...
    'CrossRegional_Pearson', ...
    'CrossRegional_Cosine', ...
    'CrossOff', ...
    'CrossFull'};

NumFeatures = numel(FeatureLabels);

FeatureDimension = [ ...
    NumEdges,NumEdges,NumEdges+R, ...
    R,R,R,R,R,R,R,R,R*(R-1),R*R];


%% 6.3. Feature-specific conventions

% Direction-specific features are evaluated separately
% for low- and high-pass filtering.
%
% Joint features combine both filtering directions
% and are stored at direction index 1.
FeatureIsJoint = [false(1,7),true(1,6)];

% Regional representations are evaluated with both
% Pearson correlation and cosine similarity.
FeatureIsCosine = ismember(FeatureLabels,{ ...
    'Variance_Cosine', ...
    'Energy_Cosine', ...
    'LogSDI_Cosine', ...
    'CrossRegional_Cosine'});

DirectionLabels = {'low','high'};

NumDirections = numel(DirectionLabels);

JointDirectionIndex = 1;

% Select the feature configurations to evaluate.
if ExecutionOpts.JointOnly

    ActiveFeatures = find(FeatureIsJoint);

else

    ActiveFeatures = 1:NumFeatures;
end

ComputeDirectionalFeatures = ...
    any(~FeatureIsJoint(ActiveFeatures));

ComputeJointFeatures = ...
    any(FeatureIsJoint(ActiveFeatures));



%% 6.4. Rectangular spectral filters

% Filter coefficients depend only on the number of
% retained harmonics and the filtering direction.
FilterCache = cell(NumK,NumDirections);

for k = 1:NumK

    for direction = 1:NumDirections

        [h,~] = GSPTB_ComputeSpectralFilter( ...
            zeros(R,1),'rectangular', ...
            DirectionLabels{direction}, ...
            'indices',KValues(k));

        assert(all(isfinite(h)) && ...
            all(h >= 0) && all(h <= 1), ...
            'Invalid rectangular filter coefficients.');

        FilterCache{k,direction} = double(h(:));
    end
end

% Construct complementary spectral masks for joint
% feature representations.
JointFilterCache = cell(NumK,2);

for k = 1:NumK

    K = KValues(k);

    hLow = zeros(R,1);
    hLow(1:K) = 1;

    hHigh = 1-hLow;

    % Validate the complementary spectral partition.
    assert(nnz(hLow)==K, ...
        'Incorrect low-frequency harmonic count.');

    assert(nnz(hHigh)==R-K, ...
        'Incorrect high-frequency harmonic count.');

    assert(~any(hLow & hHigh), ...
        'Joint spectral subspaces overlap.');

    assert(all(hLow+hHigh==1), ...
        'Joint spectral subspaces are not exhaustive.');

    JointFilterCache{k,1} = hLow;
    JointFilterCache{k,2} = hHigh;
end

if ExecutionOpts.ValidationMode

    ValidationTrace.FilterCache = FilterCache;

    ValidationTrace.JointFilterCache = JointFilterCache;
end



%% 7. Result initialization

Results = struct();

Results.Layer = '7';

Results.Description = 'Feature types';

% Dataset and spectral metadata.
Results.KValues = KValues;

Results.FactorNames = FactorNames;

Results.SubjectIndices = SubjectIndices;

% Feature representation metadata.
Results.FeatureLabels = FeatureLabels;

Results.FeatureDimension = FeatureDimension;

Results.FeatureIsJoint = FeatureIsJoint;

Results.FeatureIsCosine = FeatureIsCosine;

Results.DirectionLabels = DirectionLabels;

Results.JointDirectionIndex = JointDirectionIndex;

% Historical feature definitions.
Results.CrossFrequencyDefinition = ...
    'Uncentered second moment XLow''*XHigh/T';

Results.EnergyDefinition = ...
    'Temporal mean of squared filtered regional signal';

Results.LogSDIDefinition = ...
    'log(RMS_high/RMS_low)';

Results.JointSpectralDefinition = ...
    'Complementary subspaces: 1:K and K+1:R';

% Prediction result dimensions:
% K x outer split x factor x session x direction
% x feature.
ResultDimensions = [ ...
    NumK,NumOuter,NumFactors,NumSessions, ...
    NumDirections,NumFeatures];

Results.R2 = nan(ResultDimensions);

Results.R2_Cova = nan(ResultDimensions);

Results.LambdaOpt = nan(ResultDimensions);

% Track execution time and completed cutoffs.
Results.Runtime = nan(NumK,1);

Results.Completed = false(NumK,1);



%% 8. Spectral filtering and behavioral prediction

NumValidKernels = 0;

NumInvalidKernels = 0;

NumTerminalExclusions = 0;

if ExecutionOpts.ValidationMode

    ValidationTrace.Features = cell(NumK,1);

    ValidationTrace.Kernels = cell( ...
        NumK,NumSessions,NumDirections,NumFeatures);
end

for k = 1:NumK

    K = KValues(k);

    CutoffTimer = tic;

    fprintf('\nProcessing K = %d (%d/%d)\n', ...
        K,k,NumK);


    %% 8.1. Feature matrix allocation

    Features = cell( ...
        NumSessions,NumDirections,NumFeatures);

    for f = ActiveFeatures

        DirectionsToAllocate = 1:NumDirections;

        if FeatureIsJoint(f)

            DirectionsToAllocate = JointDirectionIndex;
        end

        for session = 1:NumSessions

            for direction = DirectionsToAllocate

                Features{session,direction,f} = ...
                    zeros(S,FeatureDimension(f),'single');
            end
        end
    end


    %% 8.2. Direction-specific and joint features

    % Filtered signals are retained only for the
    % current participant and resting-state session.
    for s = 1:S

        CurrentU = double(U{s});

        for session = 1:NumSessions

            XHat = double(XHatCache{s,session});

            XBoth = cell(1,NumDirections);

            EBoth = cell(1,NumDirections);


            %% 8.2.1. Direction-specific features

            if ComputeDirectionalFeatures

                for direction = 1:NumDirections
    
                    h = FilterCache{k,direction};
    
                    % Reconstruct the graph-filtered
                    % signal in the regional domain.
                    XFiltered = ...
                        GSPTB_ReconstructFilteredSignal( ...
                        CurrentU,XHat,h);
    
                    XBoth{direction} = XFiltered;
    
                    % Compute regional and interregional
                    % feature representations.
                    [F,C,RegionalVariance,RegionalEnergy] = ...
                        GSPTB_ComputeRegionalFeatures( ...
                        XFiltered);
    
                    EBoth{direction} = RegionalEnergy;
    
                    % Feature 1: functional connectivity.
                    Features{session,direction,1}(s,:) = ...
                        single(F(MaskOff));
    
                    % Features 2 and 3: covariance.
                    Features{session,direction,2}(s,:) = ...
                        single(C(MaskOff));
    
                    Features{session,direction,3}(s,:) = ...
                        single(C(MaskFull));
    
                    % Features 4 and 5: regional variance.
                    Features{session,direction,4}(s,:) = ...
                        single(RegionalVariance);
    
                    Features{session,direction,5}(s,:) = ...
                        single(RegionalVariance);
    
                    % Features 6 and 7: regional energy.
                    Features{session,direction,6}(s,:) = ...
                        single(RegionalEnergy);
    
                    Features{session,direction,7}(s,:) = ...
                        single(RegionalEnergy);
                end
            end


            %% 8.2.2. Joint feature representations

            if ComputeJointFeatures

                if K < R
    
                    % Joint features require complementary spectral
                    % subspaces rather than equally sized low- and
                    % high-frequency subspaces.
                    %
                    % Preserve the historical reconstruction using
                    % the first K and remaining R-K harmonics.
                    XLow = XHat(:,1:K)*CurrentU(:,1:K)';
                
                    XHigh = XHat(:,K+1:R)*CurrentU(:,K+1:R)';
    
                    % Independently validate complementary reconstruction
                    % during integration testing.
                    if ExecutionOpts.ValidationMode
                    
                        hLow = JointFilterCache{k,1};
                        hHigh = JointFilterCache{k,2};
                    
                        XLowRef = (XHat.*hLow')*CurrentU';
                    
                        XHighRef = (XHat.*hHigh')*CurrentU';
                    
                        XFull = XHat*CurrentU';
                    
                        Scale = max(1,norm(XFull,'fro'));
                    
                        assert(norm(XLow-XLowRef,'fro')/Scale < 1e-10, ...
                            'Incorrect complementary low-pass reconstruction.');
                    
                        assert(norm(XHigh-XHighRef,'fro')/Scale < 1e-10, ...
                            'Incorrect complementary high-pass reconstruction.');
                    
                        assert(norm(XLow+XHigh-XFull,'fro')/Scale < 1e-10, ...
                            'Complementary reconstruction is incomplete.');
                    end 
                                
                    % Compute energies from the complementary
                    % low- and high-frequency signals.
                    JointOpts.ELow = mean(XLow.^2,1);
                
                    JointOpts.EHigh = mean(XHigh.^2,1);
                
                    JointOpts.InvalidSDIPolicy = 'all';
                
                    [LogSDI,RegionalCross,Cross] = ...
                        GSPTB_ComputeJointRegionalFeatures( ...
                        XLow,XHigh,JointOpts);
    
                    % Complementary orthogonal spectral projections
                    % imply a vanishing trace of the cross moment.
                    TraceTolerance = 1e-9*max(1,norm(Cross,'fro'));
                    
                    assert(abs(trace(Cross)) < TraceTolerance, ...
                        'Cross-moment trace check failed: K=%d, s=%d, session=%d', ...
                        K,s,session);
    
                    % Features 8 and 9: regional log-SDI.
                    Features{session,1,8}(s,:) = ...
                        single(LogSDI);
    
                    Features{session,1,9}(s,:) = ...
                        single(LogSDI);
    
                    % Features 10 and 11: regional
                    % cross-frequency second moments.
                    Features{session,1,10}(s,:) = ...
                        single(RegionalCross);
    
                    Features{session,1,11}(s,:) = ...
                        single(RegionalCross);
    
                    % Features 12 and 13: ordered
                    % cross-frequency matrix elements.
                    %
                    % The matrix is asymmetric, so both
                    % triangles must be retained.
                    Features{session,1,12}(s,:) = ...
                        single(Cross(OffCrossMask));
    
                    Features{session,1,13}(s,:) = ...
                        single(Cross(:));
    
                else
    
                    % At K = R, both rectangular filters
                    % retain the complete spectrum.
                    %
                    % Joint features are excluded at this
                    % cutoff by historical convention.
                    for f = 8:NumFeatures
    
                        Features{session,1,f}(s,:) = NaN;
                    end
                end
            end
        end
    end

    if ExecutionOpts.ValidationMode

        ValidationTrace.Features{k} = Features;
    end


    %% 8.3. Subject similarity kernels and prediction

    CutoffValidKernels = 0;

    CutoffInvalidKernels = 0;

    CutoffTerminalExclusions = 0;

    for session = 1:NumSessions

        PredOptsSession = PredOpts;

        % Select the corresponding session-specific
        % motion covariate.
        if session == 1

            PredOptsSession.Covariate = ...
                PredOpts.Covariate_REST1;

        else

            PredOptsSession.Covariate = ...
                PredOpts.Covariate_REST2;
        end

        for f = ActiveFeatures

            DirectionsToPredict = 1:NumDirections;

            % Joint representations are evaluated
            % once per cutoff and session.
            if FeatureIsJoint(f)

                DirectionsToPredict = JointDirectionIndex;
            end

            % Select the historical similarity measure.
            if FeatureIsCosine(f)

                Method = 'cosine';

            else

                Method = 'pearson';
            end

            for direction = DirectionsToPredict

                % Expected terminal exclusions are
                % distinguished from invalid features.
                if K == R && FeatureIsJoint(f)

                    CutoffTerminalExclusions = ...
                        CutoffTerminalExclusions+1;

                    continue;
                end

                % Compute the subject similarity kernel.
                [Ker,IsValid,Reason] = ...
                    GSPTB_ComputeSubjectSimilarityKernel( ...
                    Features{session,direction,f},Method);

                % Preserve the historical exclusion of
                % invalid feature configurations.
                if ~IsValid

                    warning(['Skipping invalid kernel: ' ...
                        'K=%d, session=%d, feature=%s, ' ...
                        'direction=%d. %s'], ...
                        K,session,FeatureLabels{f}, ...
                        direction,Reason);

                    CutoffInvalidKernels = ...
                        CutoffInvalidKernels+1;

                    continue;
                end

                if ExecutionOpts.ValidationMode

                    ValidationTrace.Kernels{ ...
                        k,session,direction,f} = Ker;
                end

                % Nested multi-target behavioral
                % prediction.
                Pred = ...
                    GSPTB_KernelRidgeRegression_MultiTarget( ...
                    Ker,B,PredOptsSession);

                % Preserve the historical result
                % dimensions and indexing conventions.
                Results.R2(k,:,:,session,direction,f) = ...
                    reshape(Pred.R2,1,NumOuter,NumFactors);

                Results.R2_Cova(k,:,:,session,direction,f) = ...
                    reshape(Pred.R2_Cova, ...
                    1,NumOuter,NumFactors);

                Results.LambdaOpt(k,:,:,session,direction,f) = ...
                    reshape(Pred.LambdaOpt, ...
                    1,NumOuter,NumFactors);

                CutoffValidKernels = CutoffValidKernels+1;
            end
        end
    end


    %% 8.4. Result storage and progress reporting

    NumValidKernels = ...
        NumValidKernels+CutoffValidKernels;

    NumInvalidKernels = ...
        NumInvalidKernels+CutoffInvalidKernels;

    NumTerminalExclusions = ...
        NumTerminalExclusions+CutoffTerminalExclusions;

    Results.Runtime(k) = toc(CutoffTimer);

    Results.Completed(k) = true;

    fprintf('Valid kernels: %d\n',CutoffValidKernels);

    fprintf('Invalid kernels: %d\n',CutoffInvalidKernels);

    fprintf('Terminal exclusions: %d\n', ...
        CutoffTerminalExclusions);

    fprintf('K = %d completed in %.2f seconds\n', ...
        K,Results.Runtime(k));

    % Preserve the historical output variables and
    % incremental saving convention.
    save(OutputFile,'Results','PredOpts','Cfg','-v7.3');

    % Release the feature matrices before allocating
    % those corresponding to the next cutoff.
    clear Features;
end



%% 9. Execution summary

ExpectedConfigurations = NumK*NumSessions*( ...
    NumDirections*sum(~FeatureIsJoint(ActiveFeatures))+ ...
    sum(FeatureIsJoint(ActiveFeatures)));

assert(NumValidKernels+NumInvalidKernels+ ...
    NumTerminalExclusions == ExpectedConfigurations, ...
    'Unexpected number of feature configurations.');

if ExecutionOpts.JointOnly

    ExpectedValidKernels = ...
        nnz(KValues < R)*NumSessions* ...
        nnz(FeatureIsJoint);

    ExpectedTerminalExclusions = ...
        nnz(KValues == R)*NumSessions* ...
        nnz(FeatureIsJoint);

    assert(NumInvalidKernels == 0, ...
        'Unexpected invalid joint-feature kernels.');

    assert(NumValidKernels == ExpectedValidKernels, ...
        'Unexpected number of valid joint-feature kernels.');

    assert(NumTerminalExclusions == ...
        ExpectedTerminalExclusions, ...
        'Unexpected number of terminal exclusions.');

    % Verify that direction-specific results were
    % not populated during selective execution.
    ResultFields = {'R2','R2_Cova','LambdaOpt'};

    for i = 1:numel(ResultFields)

        V = Results.(ResultFields{i});

        assert(all(isnan( ...
            V(:,:,:,:,:,~FeatureIsJoint)),'all'), ...
            'Unexpected direction-specific results.');

        assert(all(isnan( ...
            V(:,:,:,:,2,FeatureIsJoint)),'all'), ...
            'Unexpected second-direction joint results.');

        assert(all(isnan( ...
            V(KValues == R,:,:,:,:,FeatureIsJoint)), ...
            'all'), ...
            'Unexpected terminal joint results.');

        assert(all(isfinite( ...
            V(KValues < R,:,:,:,1,FeatureIsJoint)), ...
            'all'), ...
            'Missing nonterminal joint results.');
    end
end

assert(all(Results.Completed), ...
    'Not all spectral cutoffs were completed.');

fprintf('\nLayer 7 execution summary\n');

fprintf('Completed cutoffs: %d/%d\n', ...
    nnz(Results.Completed),NumK);

fprintf('Valid kernels: %d\n',NumValidKernels);

fprintf('Invalid kernels: %d\n',NumInvalidKernels);

fprintf('Terminal exclusions: %d\n', ...
    NumTerminalExclusions);

fprintf('Total execution time: %.2f seconds\n', ...
    toc(ExecutionTimer));

fprintf('Results saved to:\n%s\n',OutputFile);

fprintf('\nLayer 7 completed successfully.\n');

% Validation traces are not included in the
% production result archive.
if ExecutionOpts.ValidationMode

    ValidationFile = fullfile( ...
        DataDirSave,'Layer7_ValidationTrace.mat');

    save(ValidationFile,'ValidationTrace','-v7.3');
end

% Prevent validation settings from persisting
% into a subsequent interactive execution.
clear ExecutionOpts;