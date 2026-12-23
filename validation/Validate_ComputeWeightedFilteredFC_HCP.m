%% Empirical validation of GSPTB_ComputeWeightedFilteredFC
%
% Purpose:
%   Validate weighted spectral filtering and FC computation
%   using empirical HCP structural and functional data.
%
%   Additionally, characterize the numerical consequences
%   of single-precision caching of harmonic time courses
%   and spectral power in the Layer 6 manuscript pipeline.
%
% Required inputs:
%   Consolidated Paper 3 structural and functional inputs.
%
% Generated outputs:
%   Numerical validation summaries and MAT-file containing
%   configuration-level validation results.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.
%
% Computational pathways:
%   A - Double XHat, double PSD.
%   B - Quantized XHat, double PSD.
%   C - Double XHat, quantized PSD.
%   D - Quantized XHat, quantized PSD.
%
%   Pathway A is the full-precision reference.
%   Pathway D reproduces the Layer 6 caching strategy
%   for the four smooth filtering configurations.



%% 1. Initialization

Root = '/Users/bolton/Desktop/Paper3_Reproducibility';

addpath(fullfile(Root,'config'));
addpath(genpath(fullfile(Root,'src')));

Cfg = GSPTB_Paper3Config();

InputRoot = fullfile(Root,'Inputs');

OutputRoot = fullfile(Root,'validation');

% Number of participants to evaluate.
NumSubjects = 10;

% Select participants distributed across the cohort.
Cfg.Data.ToLoad = unique(round(linspace( ...
    1,numel(Cfg.Data.ToLoad),NumSubjects)));

% Representative spectral cutoffs.
KValues = [5,25,55,105,155,195,215,216];

% For full spectral coverage, use:
% KValues = Cfg.Filtering.KValues;

Threshold = Cfg.Data.ScrubbingThreshold;

% Numerical tolerance for analytical equivalence tests.
Tolerance = 1e-10;

% Reproduce the precision of the historical regional
% functional inputs.
UseHistoricalInputPrecision = true;



%% 2. Load structural and functional data

Data = GSPTB_LoadPaper3Data(Cfg,InputRoot);

A = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,InputRoot);

S = Data.NumSubjects;

R = Data.NumRegions;

assert(R == 216, ...
    'Expected reference parcellation resolution.');

assert(all(KValues >= 1 & KValues <= R));

NumK = numel(KValues);

SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};

FilterMethods = {
    'rectangular'
    'heat'
    'heat'
    'regularized'
    'regularized'
    };

FilterCriteria = {
    'indices'
    'indices'
    'power'
    'indices'
    'power'
    };

FilterNames = {
    'Rectangular_Indices'
    'Heat_Indices'
    'Heat_Power'
    'Regularized_Indices'
    'Regularized_Power'
    };

PathwayNames = {
    'SignalCacheOnly'
    'PSDCacheOnly'
    'CombinedCache'
    };

NumFilters = numel(FilterNames);

NumPathways = numel(PathwayNames);

NumConfigurations = S*2*2*NumK*NumFilters;

Mask = triu(true(R),1);

fprintf('Empirical weighted FC validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Caching comparisons: %d\n\n', ...
    NumConfigurations*NumPathways);



%% 3. Initialize validation outputs

% Dimensions:
% Subject x session x direction x cutoff x filter.

Dims = [S,2,2,NumK,NumFilters];

% Additional dimension for caching pathway.
CacheDims = [Dims,NumPathways];

Results = struct();

Results.SubjectIndices = Data.SubjectIndices;
Results.KValues = KValues;
Results.SessionNames = SessionNames;
Results.DirectionNames = DirectionNames;
Results.FilterNames = FilterNames;
Results.PathwayNames = PathwayNames;

Results.UseHistoricalInputPrecision = ...
    UseHistoricalInputPrecision;

% Historical implementation agreement.
Results.ExactFC = false(Dims);
Results.ExactPSD = false(Dims);

Results.OriginalFCError = NaN(Dims);
Results.OriginalPSDError = NaN(Dims);

% Analytical equivalence.
Results.ReferenceFCError = NaN(Dims);
Results.ReferencePSDError = NaN(Dims);
Results.RetainedPowerIdentityError = NaN(Dims);

% Spectral preprocessing.
Results.HarmonicResidual = NaN(S,1);
Results.NumRetainedFrames = NaN(S,2);
Results.ParsevalError = NaN(S,2);

Results.XHatCacheRelativeError = NaN(S,2);
Results.PSDCacheRelativeError = NaN(S,2);
Results.PSDCacheMaxAbsoluteError = NaN(S,2);

% Reference filtering quantities.
Results.ReferenceEffectiveK = NaN(Dims);
Results.ReferenceRetainedPower = NaN(Dims);

% Caching-related discrepancies.
Results.FilterMaxError = NaN(CacheDims);
Results.FilterRelativeError = NaN(CacheDims);

Results.SignalRelativeError = NaN(CacheDims);

Results.RetainedPowerError = NaN(CacheDims);
Results.EffectiveKError = NaN(CacheDims);

Results.FCMaxError = NaN(CacheDims);
Results.FCRMSE = NaN(CacheDims);
Results.FCRelativeError = NaN(CacheDims);
Results.FCPatternCorrelation = NaN(CacheDims);

% Errors after conversion of FC features to single.
Results.StoredFCMaxError = NaN(CacheDims);
Results.StoredFCRMSE = NaN(CacheDims);
Results.StoredFCExactFraction = NaN(CacheDims);

Results.Runtime = NaN(S,1);



%% 4. Main empirical validation loop

GlobalTimer = tic;

for s = 1:S

    SubjectTimer = tic;


    %% 4A. Construct reference harmonics

    % Follow the exact Layer 6A operator pathway.
    [G,Info] = GSPTB_ComputeGraphOperator( ...
        double(A{s}),'normalized',0);

    U = GSPTB_ComputeSortedHarmonics(G,Info.Order);

    U = double(U);

    % Rayleigh-quotient eigenvalues, as in Layer 6A.
    Lambda = real(sum(U.*(G*U),1))';

    Residual = norm(G*U-U.*Lambda','fro') / ...
        max(1,norm(G,'fro'));

    Results.HarmonicResidual(s) = Residual;

    assert(Residual < 1e-6);

    assert(all(diff(Lambda) >= -1e-8));

    assert(min(Lambda) > -1e-8);

    Lambda = max(Lambda,0);


    %% 4B. Loop over resting-state sessions

    for session = 1:2

        if session == 1

            X = Data.X_REST1{s};

        else

            X = Data.X_REST2{s};
        end

        if UseHistoricalInputPrecision

            X = cellfun(@single,X, ...
                'UniformOutput',false);
        end

        FD = reshape( ...
            Data.FramewiseDisplacement(:,s, ...
                (session-1)*2+(1:2)),[],2);


        %% 4C. Independent spectral preprocessing

        XClean = [];

        for run = 1:2

            Keep = isfinite(FD(:,run)) & ...
                FD(:,run) < Threshold;

            XClean = [XClean;X{run}(Keep,:)];
        end

        assert(size(XClean,1) >= 3);

        assert(all(isfinite(XClean),'all'));

        Results.NumRetainedFrames(s,session) = ...
            size(XClean,1);

        XCleanDouble = double(XClean);

        XCentered = XCleanDouble-mean(XCleanDouble,1);

        RegionalEnergy = norm(XCentered,'fro')^2;

        assert(isfinite(RegionalEnergy) && ...
            RegionalEnergy > 0);

        % Full-precision spectral time courses.
        XHat = XCleanDouble*U;

        XHatCentered = XHat-mean(XHat,1);

        % Full-precision spectral energy.
        PSD = sum(XHatCentered.^2,1)';

        TotalPower = sum(PSD);

        assert(isfinite(TotalPower) && TotalPower > 0);

        Results.ParsevalError(s,session) = ...
            abs(TotalPower-RegionalEnergy)/RegionalEnergy;

        assert(Results.ParsevalError(s,session) < ...
            Tolerance);

        % Reproduce the two single-precision caches.
        XHatCached = double(single(XHat));

        PSDCached = double(single(PSD));

        assert(all(isfinite(XHatCached),'all'));

        assert(all(isfinite(PSDCached)));

        assert(sum(PSDCached) > 0);

        Results.XHatCacheRelativeError(s,session) = ...
            norm(XHatCached-XHat,'fro') / ...
            norm(XHat,'fro');

        Results.PSDCacheRelativeError(s,session) = ...
            norm(PSDCached-PSD)/norm(PSD);

        Results.PSDCacheMaxAbsoluteError(s,session) = ...
            max(abs(PSDCached-PSD));


        %% 4D. Loop over filtering configurations

        for direction = 1:2

            Direction = DirectionNames{direction};

            for k = 1:NumK

                K = KValues(k);

                if direction == 1

                    Indices = 1:K;

                else

                    Indices = R-K+1:R;
                end

                % Rectangular reference power computed
                % independently under each PSD precision.
                TargetPower = ...
                    sum(PSD(Indices))/sum(PSD);

                TargetPowerCached = ...
                    sum(PSDCached(Indices))/sum(PSDCached);

                for f = 1:NumFilters

                    Method = FilterMethods{f};

                    Criterion = FilterCriteria{f};

                    Idx = {s,session,direction,k,f};


                    %% 4E. Spectral response calibration

                    if strcmp(Criterion,'indices')

                        Target = K;

                        TargetCached = K;

                    else

                        Target = TargetPower;

                        TargetCached = TargetPowerCached;
                    end

                    % Full-precision calibration.
                    [h,FilterInfo] = ...
                        GSPTB_ComputeSpectralFilter( ...
                            Lambda,Method,Direction, ...
                            Criterion,Target,PSD);

                    % Calibration with cached PSD.
                    [hCached,~] = ...
                        GSPTB_ComputeSpectralFilter( ...
                            Lambda,Method,Direction, ...
                            Criterion,TargetCached,PSDCached);

                    % Index matching must not depend
                    % on the supplied PSD.
                    if strcmp(Criterion,'indices')

                        assert(isequal(h,hCached), ...
                            'Index response depends on PSD.');
                    end


                    %% 4F. Historical implementation agreement

                    [FCOriginal,PSDOriginal] = ...
                        localOriginalWeightedFC( ...
                            U,X,FD,h,Threshold);

                    [FCRevised,PSDRevised] = ...
                        GSPTB_ComputeWeightedFilteredFC( ...
                            U,X,FD,h,Threshold);

                    Results.ExactFC(Idx{:}) = ...
                        isequaln(FCOriginal,FCRevised);

                    Results.ExactPSD(Idx{:}) = ...
                        isequaln(PSDOriginal,PSDRevised);

                    Results.OriginalFCError(Idx{:}) = ...
                        max(abs(FCOriginal-FCRevised), ...
                            [],'all');

                    Results.OriginalPSDError(Idx{:}) = ...
                        max(abs(PSDOriginal-PSDRevised));

                    assert(Results.ExactFC(Idx{:}), ...
                        'Original and revised FC differ.');

                    assert(Results.ExactPSD(Idx{:}), ...
                        'Original and revised PSD differ.');

                    assert(all(isfinite(FCRevised),'all'));

                    assert(all(isfinite(PSDRevised)));


                    %% 4G. Full-precision reference pathway

                    % Pathway A.
                    XFilteredReference = ...
                        (XHat.*h.')*U';

                    FCReference = ...
                        localComputeFC(XFilteredReference);

                    Results.ReferenceFCError(Idx{:}) = ...
                        max(abs(FCReference-FCRevised), ...
                            [],'all');

                    Results.ReferencePSDError(Idx{:}) = ...
                        max(abs(PSD-PSDRevised));

                    assert(isequal(FCReference,FCRevised));

                    assert(isequal(PSD,PSDRevised));

                    % Predicted retained power.
                    PowerPredicted = ...
                        sum(PSD.*h.^2)/TotalPower;

                    % Independently measured retained power.
                    PowerReference = localRetainedPower( ...
                        XFilteredReference,RegionalEnergy);

                    Results.RetainedPowerIdentityError( ...
                        Idx{:}) = abs( ...
                            PowerPredicted-PowerReference);

                    assert(Results.RetainedPowerIdentityError( ...
                        Idx{:}) < Tolerance);

                    Results.ReferenceEffectiveK(Idx{:}) = ...
                        FilterInfo.EffectiveK;

                    Results.ReferenceRetainedPower(Idx{:}) = ...
                        PowerReference;

                    FCReferenceVector = FCReference(Mask);

                    FCReferenceStored = ...
                        single(FCReferenceVector);


                    %% 4H. Compare caching pathways

                    for p = 1:NumPathways

                        CacheIdx = [Idx,{p}];

                        switch p

                            case 1

                                % Pathway B:
                                % Quantized signal only.
                                XHatCurrent = XHatCached;

                                hCurrent = h;

                            case 2

                                % Pathway C:
                                % Quantized PSD only.
                                XHatCurrent = XHat;

                                hCurrent = hCached;

                            case 3

                                % Pathway D:
                                % Both caches quantized.
                                XHatCurrent = XHatCached;

                                hCurrent = hCached;
                        end

                        % Reconstruct regional signals.
                        XFilteredCurrent = ...
                            (XHatCurrent.*hCurrent.')*U';

                        FCCurrent = ...
                            localComputeFC(XFilteredCurrent);

                        assert(all(isfinite(FCCurrent),'all'));

                        FCCurrentVector = FCCurrent(Mask);

                        % Actual retained energy, always
                        % evaluated relative to the original
                        % full-precision regional energy.
                        PowerCurrent = localRetainedPower( ...
                            XFilteredCurrent,RegionalEnergy);


                        %% Spectral response errors

                        Results.FilterMaxError(CacheIdx{:}) = ...
                            max(abs(hCurrent-h));

                        Results.FilterRelativeError(CacheIdx{:}) = ...
                            norm(hCurrent-h)/max(norm(h),eps);

                        Results.EffectiveKError(CacheIdx{:}) = ...
                            abs(sum(hCurrent.^2)-sum(h.^2));


                        %% Reconstructed signal errors

                        Results.SignalRelativeError(CacheIdx{:}) = ...
                            norm(XFilteredCurrent- ...
                                XFilteredReference,'fro') / ...
                            max(norm(XFilteredReference,'fro'),eps);

                        Results.RetainedPowerError(CacheIdx{:}) = ...
                            abs(PowerCurrent-PowerReference);


                        %% FC errors

                        DeltaFC = ...
                            FCCurrentVector-FCReferenceVector;

                        Results.FCMaxError(CacheIdx{:}) = ...
                            max(abs(DeltaFC));

                        Results.FCRMSE(CacheIdx{:}) = ...
                            sqrt(mean(DeltaFC.^2));

                        Results.FCRelativeError(CacheIdx{:}) = ...
                            norm(DeltaFC) / ...
                            max(norm(FCReferenceVector),eps);

                        % Pattern correlation is undefined
                        % for constant FC feature vectors.
                        if std(FCReferenceVector) > 0 && ...
                                std(FCCurrentVector) > 0

                            Results.FCPatternCorrelation( ...
                                CacheIdx{:}) = corr( ...
                                    FCReferenceVector, ...
                                    FCCurrentVector);
                        end


                        %% Stored single-precision features

                        FCCurrentStored = ...
                            single(FCCurrentVector);

                        DeltaStored = ...
                            double(FCCurrentStored)- ...
                            double(FCReferenceStored);

                        Results.StoredFCMaxError(CacheIdx{:}) = ...
                            max(abs(DeltaStored));

                        Results.StoredFCRMSE(CacheIdx{:}) = ...
                            sqrt(mean(DeltaStored.^2));

                        Results.StoredFCExactFraction( ...
                            CacheIdx{:}) = mean( ...
                                FCCurrentStored == ...
                                FCReferenceStored);


                        %% Expected exact equivalences

                        % Signal quantization cannot change
                        % the supplied spectral coefficients.
                        if p == 1

                            assert(isequal(hCurrent,h));
                        end

                        % PSD-only quantization must have
                        % no effect under index matching.
                        if p == 2 && ...
                                strcmp(Criterion,'indices')

                            assert(isequal( ...
                                XFilteredCurrent, ...
                                XFilteredReference));

                            assert(isequal( ...
                                FCCurrent,FCReference));
                        end

                        % All terminal responses must
                        % be the identity.
                        if K == R

                            assert(isequal(h,ones(R,1)));

                            assert(isequal(hCached,ones(R,1)));
                        end
                    end
                end
            end
        end
    end

    Results.Runtime(s) = toc(SubjectTimer);

    fprintf('Subject %d/%d (HCP %d): %.2f seconds\n', ...
        s,S,Data.SubjectIndices(s),Results.Runtime(s));
end

Results.TotalRuntime = toc(GlobalTimer);



%% 5. Global validation summary

fprintf('\nGlobal validation summary:\n');

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Exact FC matches: %d/%d\n', ...
    nnz(Results.ExactFC),NumConfigurations);

fprintf('Exact PSD matches: %d/%d\n', ...
    nnz(Results.ExactPSD),NumConfigurations);

fprintf('Maximum original FC difference: %.16g\n', ...
    max(Results.OriginalFCError,[],'all'));

fprintf('Maximum original PSD difference: %.16g\n', ...
    max(Results.OriginalPSDError,[],'all'));

fprintf('Maximum harmonic residual: %.16g\n', ...
    max(Results.HarmonicResidual));

fprintf('Maximum Parseval error: %.16g\n', ...
    max(Results.ParsevalError,[],'all'));

fprintf('Maximum retained energy identity error: %.16g\n', ...
    max(Results.RetainedPowerIdentityError,[],'all'));

fprintf('Mean runtime per participant: %.2f seconds\n', ...
    mean(Results.Runtime));

fprintf('Total validation runtime: %.2f seconds\n', ...
    Results.TotalRuntime);

fprintf('Estimated full-cohort runtime: %.2f minutes\n', ...
    mean(Results.Runtime)*875/60);



%% 6. Spectral cache quantization summary

Metric = [
    "Harmonic time course relative error"
    "PSD relative error"
    "PSD maximum absolute error"
    ];

Values = {
    Results.XHatCacheRelativeError
    Results.PSDCacheRelativeError
    Results.PSDCacheMaxAbsoluteError
    };

Minimum = NaN(3,1);
Median = NaN(3,1);
Mean = NaN(3,1);
Maximum = NaN(3,1);

for i = 1:3

    v = Values{i}(:);

    Minimum(i) = min(v);
    Median(i) = median(v);
    Mean(i) = mean(v);
    Maximum(i) = max(v);
end

CacheQuantizationSummary = table( ...
    Metric,Minimum,Median,Mean,Maximum);

fprintf('\nSpectral cache quantization:\n');

disp(CacheQuantizationSummary);



%% 7. Configuration-specific caching summary

% One row per filter configuration and caching pathway.
NumRows = NumFilters*NumPathways;

Configuration = strings(NumRows,1);
Pathway = strings(NumRows,1);

NumEvaluated = zeros(NumRows,1);

MaxFilterError = NaN(NumRows,1);
MaxEffectiveKError = NaN(NumRows,1);

MedianSignalError = NaN(NumRows,1);
MaxSignalError = NaN(NumRows,1);

MedianPowerError = NaN(NumRows,1);
MaxPowerError = NaN(NumRows,1);

MedianFCMaxError = NaN(NumRows,1);
MaxFCError = NaN(NumRows,1);

MedianFCRMSE = NaN(NumRows,1);
MaxFCRMSE = NaN(NumRows,1);

MinPatternCorrelation = NaN(NumRows,1);

MaxStoredFCError = NaN(NumRows,1);
MedianStoredExactFraction = NaN(NumRows,1);

Row = 0;

for f = 1:NumFilters

    for p = 1:NumPathways

        Row = Row+1;

        Configuration(Row) = string(FilterNames{f});

        Pathway(Row) = string(PathwayNames{p});

        NumEvaluated(Row) = S*2*2*NumK;

        v = Results.FilterMaxError(:,:,:,:,f,p);
        MaxFilterError(Row) = max(v,[],'all');

        v = Results.EffectiveKError(:,:,:,:,f,p);
        MaxEffectiveKError(Row) = max(v,[],'all');

        v = Results.SignalRelativeError(:,:,:,:,f,p);
        MedianSignalError(Row) = median(v(:));
        MaxSignalError(Row) = max(v,[],'all');

        v = Results.RetainedPowerError(:,:,:,:,f,p);
        MedianPowerError(Row) = median(v(:));
        MaxPowerError(Row) = max(v,[],'all');

        v = Results.FCMaxError(:,:,:,:,f,p);
        MedianFCMaxError(Row) = median(v(:));
        MaxFCError(Row) = max(v,[],'all');

        v = Results.FCRMSE(:,:,:,:,f,p);
        MedianFCRMSE(Row) = median(v(:));
        MaxFCRMSE(Row) = max(v,[],'all');

        v = Results.FCPatternCorrelation(:,:,:,:,f,p);
        MinPatternCorrelation(Row) = ...
            min(v,[],'all','omitnan');

        v = Results.StoredFCMaxError(:,:,:,:,f,p);
        MaxStoredFCError(Row) = max(v,[],'all');

        v = Results.StoredFCExactFraction(:,:,:,:,f,p);
        MedianStoredExactFraction(Row) = median(v(:));
    end
end

CachingSummary = table( ...
    Configuration,Pathway,NumEvaluated, ...
    MaxFilterError,MaxEffectiveKError, ...
    MedianSignalError,MaxSignalError, ...
    MedianPowerError,MaxPowerError, ...
    MedianFCMaxError,MaxFCError, ...
    MedianFCRMSE,MaxFCRMSE, ...
    MinPatternCorrelation,MaxStoredFCError, ...
    MedianStoredExactFraction);

fprintf('\nConfiguration-specific caching summary:\n');

disp(CachingSummary);



%% 8. Cutoff- and direction-specific summary

% Combined caching pathway.
p = 3;

NumRows = NumFilters*2*NumK;

Configuration = strings(NumRows,1);
Direction = strings(NumRows,1);
K = NaN(NumRows,1);

MedianFCError = NaN(NumRows,1);
MaximumFCError = NaN(NumRows,1);

MedianSignalError = NaN(NumRows,1);
MaximumSignalError = NaN(NumRows,1);

MedianPowerError = NaN(NumRows,1);
MaximumPowerError = NaN(NumRows,1);

MaximumFilterError = NaN(NumRows,1);

Row = 0;

for f = 1:NumFilters

    for direction = 1:2

        for k = 1:NumK

            Row = Row+1;

            Configuration(Row) = string(FilterNames{f});

            Direction(Row) = string( ...
                DirectionNames{direction});

            K(Row) = KValues(k);

            v = Results.FCMaxError( ...
                :,:,direction,k,f,p);

            MedianFCError(Row) = median(v(:));

            MaximumFCError(Row) = max(v,[],'all');

            v = Results.SignalRelativeError( ...
                :,:,direction,k,f,p);

            MedianSignalError(Row) = median(v(:));

            MaximumSignalError(Row) = max(v,[],'all');

            v = Results.RetainedPowerError( ...
                :,:,direction,k,f,p);

            MedianPowerError(Row) = median(v(:));

            MaximumPowerError(Row) = max(v,[],'all');

            v = Results.FilterMaxError( ...
                :,:,direction,k,f,p);

            MaximumFilterError(Row) = max(v,[],'all');
        end
    end
end

CutoffSummary = table( ...
    Configuration,Direction,K, ...
    MedianFCError,MaximumFCError, ...
    MedianSignalError,MaximumSignalError, ...
    MedianPowerError,MaximumPowerError, ...
    MaximumFilterError);



%% 9. Identify the worst combined-cache FC discrepancy

CombinedFCError = Results.FCMaxError(:,:,:,:,:,3);

[WorstFCError,LinearIndex] = ...
    max(CombinedFCError(:));

[sWorst,sessionWorst,directionWorst,kWorst,fWorst] = ...
    ind2sub(Dims,LinearIndex);

WorstCase = table( ...
    Data.SubjectIndices(sWorst), ...
    string(SessionNames{sessionWorst}), ...
    string(DirectionNames{directionWorst}), ...
    KValues(kWorst), ...
    string(FilterNames{fWorst}), ...
    WorstFCError, ...
    Results.FCRMSE( ...
        sWorst,sessionWorst,directionWorst,kWorst,fWorst,3), ...
    Results.SignalRelativeError( ...
        sWorst,sessionWorst,directionWorst,kWorst,fWorst,3), ...
    Results.RetainedPowerError( ...
        sWorst,sessionWorst,directionWorst,kWorst,fWorst,3), ...
    'VariableNames',{ ...
        'SubjectID','Session','Direction','K', ...
        'Configuration','MaximumFCError','FCRMSE', ...
        'RelativeSignalError','RetainedPowerError'});

fprintf('\nWorst combined-cache FC discrepancy:\n');

disp(WorstCase);



%% 10. Save validation results

Results.CacheQuantizationSummary = ...
    CacheQuantizationSummary;

Results.CachingSummary = CachingSummary;

Results.CutoffSummary = CutoffSummary;

Results.WorstCase = WorstCase;

OutputFile = fullfile(OutputRoot,sprintf( ...
    'Validation_WeightedFilteredFC_HCP_%dSubjects_%dCutoffs.mat', ...
    S,NumK));

save(OutputFile,'Results','-v7.3');

fprintf('\nValidation results saved to:\n%s\n',OutputFile);

fprintf('\nAll empirical validation assertions passed.\n');


%% Local function - FC computation

function FC = localComputeFC(X)

    FC = corr(X);

    ZeroVar = std(X,0,1) < eps;

    FC(ZeroVar,:) = 0;
    FC(:,ZeroVar) = 0;

end


%% Local function - Measured retained energy

function Power = localRetainedPower(X,ReferenceEnergy)

    XCentered = X-mean(X,1);

    Power = norm(XCentered,'fro')^2/ReferenceEnergy;

end


%% Local function - Original implementation

function [FC,PSD] = localOriginalWeightedFC( ...
    U,X,FD,h,Threshold)

    R = size(U,1);

    assert(size(U,2) == R);
    assert(numel(X) == 2);
    assert(numel(h) == R);

    h = double(h(:));

    assert(all(isfinite(h)) && all(h >= 0) && all(h <= 1), ...
        'Invalid spectral filter coefficients.');

    XClean = [];

    for run = 1:2

        assert(size(X{run},2) == R);
        assert(size(X{run},1) == size(FD,1));

        Keep = isfinite(FD(:,run)) & FD(:,run) < Threshold;

        XClean = [XClean; X{run}(Keep,:)];

    end

    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');

    XHat = double(XClean) * double(U);

    XHatCentered = XHat - mean(XHat,1);

    PSD = sum(XHatCentered.^2,1)';

    assert(all(isfinite(PSD)) && all(PSD >= 0) && sum(PSD) > 0, ...
        'Invalid spectral power.');

    XFiltered = (XHat .* h.') * double(U)';

    FC = corr(XFiltered);

    ZeroVar = std(XFiltered,0,1) < eps;

    FC(ZeroVar,:) = 0;
    FC(:,ZeroVar) = 0;
end
