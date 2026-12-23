%% Empirical validation of GSPTB_ComputeSpectralFilter
%
% Purpose:
%   Validate spectral filter construction using
%   empirical HCP eigenspectra and spectral power
%   distributions.
%
%   Verify exact agreement with the original
%   implementation, quantify bandwidth matching
%   accuracy, and characterize the relationships
%   between effective harmonic count and retained
%   spectral power.
%
% Required inputs:
%   - Reference structural connectivity matrices.
%   - REST1 and REST2 regional time courses.
%   - Framewise displacement time courses.
%   - Original spectral filtering function.
%
% Generated outputs:
%   - Subject-level filter characterization.
%   - Numerical validation summary.
%   - Original/revised implementation comparison.
%   - Optional saved validation results.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.
%
% Notes:
%   Rectangular power matching is additionally
%   evaluated for methodological characterization,
%   although it was not used in the manuscript
%   prediction analyses.



%% 1. Initialization

% Set the root of the reproducibility package.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility';

addpath(genpath(fullfile(Root,'src')));
addpath(fullfile(Root,'config'));

Cfg = GSPTB_Paper3Config();

% Number of participants to evaluate.
% Set to 875 for exhaustive empirical validation.
NumSubjectsToValidate = 875;

assert(NumSubjectsToValidate >= 1 && ...
    NumSubjectsToValidate <= numel(Cfg.Data.ToLoad));

% Deterministic sampling across the cohort.
AllSubjectLocations = Cfg.Data.ToLoad;

SelectedLocations = round(linspace( ...
    1,numel(AllSubjectLocations), ...
    NumSubjectsToValidate));

Cfg.Data.ToLoad = ...
    AllSubjectLocations(SelectedLocations);

% Family information is not needed for this validation.
Cfg.Data.UseFamilyStructure = false;

% Numerical tolerances.
ToleranceIndices = 1e-9;

TolerancePower = 1e-9;

ToleranceResponse = 1e-12;

% Save subject-level characterization results.
SaveResults = true;

OutputFile = fullfile(Root,'validation', ...
    sprintf('SpectralFilter_HCP_%dSubjects.mat', ...
    NumSubjectsToValidate));



%% 2. Load empirical data

Data = GSPTB_LoadPaper3Data(Cfg,fullfile(Root,'Inputs'));

A = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,fullfile(Root,'Inputs'),Cfg.Structural.ReferencePropertyIndex);

S = Data.NumSubjects;

R = Data.NumRegions;

assert(Cfg.Atlas.Scale == 3);

assert(Cfg.Atlas.IsCortexOnly);

assert(R == 216);

assert(S == NumSubjectsToValidate);

KValues = unique([5:2:R,R]);

NumK = numel(KValues);

SessionNames = {'REST1','REST2'};

DirectionNames = {'low','high'};

FilterMethods = {
    'rectangular'
    'heat'
    'heat'
    'regularized'
    'regularized'
    'rectangular'
    };

FilterCriteria = {
    'indices'
    'indices'
    'power'
    'indices'
    'power'
    'power'
    };

FilterLabels = {
    'Rectangular_Indices'
    'Heat_Indices'
    'Heat_Power'
    'Regularized_Indices'
    'Regularized_Power'
    'Rectangular_Power'
    };

NumFilters = numel(FilterLabels);

NumExpectedConfigurations = ...
    S*NumK*2*2*NumFilters;

fprintf('\nEmpirical spectral filter validation\n');

fprintf('Participants: %d\n',S);

fprintf('Regions: %d\n',R);

fprintf('Spectral cutoffs: %d\n',NumK);

fprintf('Expected comparisons: %d\n', ...
    NumExpectedConfigurations);



%% 3. Initialize characterization arrays

% Dimensions:
%   Subject x cutoff x session x direction x filter

Dimensions = [S,NumK,2,2,NumFilters];

Results = struct();

Results.SubjectIndices = Data.SubjectIndices;

Results.KValues = KValues;

Results.SessionNames = SessionNames;

Results.DirectionNames = DirectionNames;

Results.FilterMethods = FilterMethods;

Results.FilterCriteria = FilterCriteria;

Results.FilterLabels = FilterLabels;

Results.EffectiveK = nan(Dimensions);

Results.RetainedPower = nan(Dimensions);

Results.Parameter = nan(Dimensions);

Results.Target = nan(Dimensions);

Results.BandwidthError = nan(Dimensions);

Results.FilterDifference = nan(Dimensions);

Results.ExactMatch = false(Dimensions);

Results.Fallback = false(Dimensions);

Results.IdentityResponse = false(Dimensions);

Results.LimitingResponse = false(Dimensions);

Results.Completed = false(S,1);

Results.Runtime = nan(S,1);

% Reference rectangular power:
%   Subject x cutoff x session x direction
Results.ReferencePower = nan(S,NumK,2,2);

% Retain empirical spectral inputs for further
% characterization without loading fMRI again.
Results.Lambda = nan(R,S);

Results.PSD = nan(R,S,2,'single');

Results.NumRetainedFrames = nan(S,2);

Results.HarmonicResidual = nan(S,1);



%% 4. Empirical validation

TotalTimer = tic;

for s = 1:S

    SubjectTimer = tic;


    %% 4A. Reference harmonic representation

    % Preserve the original NFD adjacency diagonal.
    A_Current = double(A{s});

    [G,OperatorInfo] = GSPTB_ComputeGraphOperator( ...
        A_Current,'normalized',0);

    U = GSPTB_ComputeSortedHarmonics( ...
        G,OperatorInfo.Order);

    % Recompute eigenvalues through Rayleigh
    % quotients, as in the original Layer 6 script.
    Lambda = real(sum(U.*(G*U),1))';

    Residual = norm(G*U-U.*Lambda','fro') / ...
        max(1,norm(G,'fro'));

    assert(Residual < 1e-6, ...
        'Harmonic/operator mismatch.');

    assert(all(diff(Lambda) >= -1e-8), ...
        'Unsorted eigenvalues.');

    assert(min(Lambda) > -1e-8, ...
        'Unexpected negative eigenvalues.');

    Lambda = max(Lambda,0);

    U = double(U);

    Results.Lambda(:,s) = Lambda;

    Results.HarmonicResidual(s) = Residual;


    %% 4B. Session-specific spectral power

    for session = 1:2

        if session == 1

            X = Data.X_REST1{s};

        else

            X = Data.X_REST2{s};
        end

        FD = Data.FramewiseDisplacement(:,s, ...
            (session-1)*2+(1:2));

        XClean = [];

        for run = 1:2

            assert(size(X{run},2) == R);

            assert(size(X{run},1) == size(FD,1));

            % Reproduce the numerical precision of
            % the original cortical fMRI inputs.
            XRun = single(X{run});

            Keep = isfinite(FD(:,run)) & ...
                FD(:,run) < Cfg.Data.ScrubbingThreshold;

            XClean = [XClean;XRun(Keep,:)];
        end

        assert(size(XClean,1) >= 3, ...
            'Insufficient retained functional frames.');

        Results.NumRetainedFrames(s,session) = ...
            size(XClean,1);

        % Reproduce the original spectral
        % preprocessing sequence.
        XHat = double(XClean)*U;

        XHatCentered = XHat-mean(XHat,1);

        PSD = sum(XHatCentered.^2,1)';

        assert(all(isfinite(PSD)) && ...
            all(PSD >= 0) && sum(PSD) > 0, ...
            'Invalid spectral power distribution.');

        % Original Layer 6A PSD cache used single
        % precision before subsequent conversion
        % back to double precision.
        PSD = single(PSD);

        Results.PSD(:,s,session) = PSD;

        PSD = double(PSD);

        TotalPower = sum(PSD);


        %% 4C. Spectral cutoffs

        for k = 1:NumK

            K = KValues(k);

            % Preserve the original summation order.
            TargetPowerLow = ...
                sum(PSD(1:K))/TotalPower;

            TargetPowerHigh = ...
                sum(PSD(R-K+1:R))/TotalPower;


            %% 4D. Filtering directions

            for direction = 1:2

                Direction = DirectionNames{direction};

                if direction == 1

                    TargetPower = TargetPowerLow;

                    Order = (1:R).';

                else

                    TargetPower = TargetPowerHigh;

                    Order = (R:-1:1).';
                end

                Results.ReferencePower( ...
                    s,k,session,direction) = TargetPower;


                %% 4E. Filter configurations

                for f = 1:NumFilters

                    Method = FilterMethods{f};

                    Criterion = FilterCriteria{f};

                    if strcmp(Criterion,'indices')

                        Target = K;

                    else

                        Target = TargetPower;
                    end

                    % Revised implementation.
                    [h,Info] = GSPTB_ComputeSpectralFilter( ...
                        Lambda,Method,Direction, ...
                        Criterion,Target,PSD);

                    % Original implementation.
                    [h_Original,Info_Original] = ...
                        GSPTB_ComputeSpectralFilter_Original( ...
                            Lambda,Method,Direction, ...
                            Criterion,Target,PSD);


                    %% 4F. Output validity

                    assert(isequal(size(h),[R,1]));

                    assert(isa(h,'double'));

                    assert(isreal(h));

                    assert(all(isfinite(h)));

                    assert(all(h >= 0 & h <= 1));

                    assert(isequal(fieldnames(Info), ...
                        fieldnames(Info_Original)));

                    % Response must decrease away
                    % from the retained spectral edge.
                    assert(all(diff(h(Order)) ...
                        <= ToleranceResponse));

                    % Independently verify reported
                    % bandwidth and retained power.
                    EffectiveK = sum(h.^2);

                    RetainedPower = ...
                        sum(h.^2.*PSD)/TotalPower;

                    assert(Info.EffectiveK == EffectiveK);

                    assert(Info.RetainedPower == ...
                        RetainedPower);


                    %% 4G. Original/revised comparison

                    IsFallback = false;

                    if strcmp(Method,'rectangular') && ...
                            strcmp(Criterion,'power')

                        CumPower = cumsum( ...
                            PSD(Order)/TotalPower);

                        IsFallback = ...
                            isempty(find(CumPower >= ...
                            Target,1,'first'));
                    end

                    FilterDifference = ...
                        max(abs(h-h_Original));

                    IsExact = isequal(h,h_Original) && ...
                        isequaln(Info,Info_Original);

                    if IsFallback

                        % Intended correction of the
                        % original numerical boundary.
                        assert(isequal(h,ones(R,1)));

                        assert(isequal(h_Original, ...
                            zeros(R,1)));

                        assert(abs(Target-1) ...
                            < TolerancePower);

                        assert(~IsExact);

                    else

                        assert(IsExact, ...
                            ['Unexpected discrepancy: ' ...
                             'subject %d, K %d, ' ...
                             'session %d, direction %d, ' ...
                             'filter %d.'], ...
                            s,K,session,direction,f);
                    end


                    %% 4H. Bandwidth calibration

                    if strcmp(Criterion,'indices')

                        BandwidthError = ...
                            abs(EffectiveK-Target);

                        assert(BandwidthError ...
                            < ToleranceIndices);

                    elseif strcmp(Method,'rectangular')

                        % Signed overshoot is expected
                        % for discrete harmonic selection.
                        BandwidthError = ...
                            RetainedPower-Target;

                        assert(BandwidthError ...
                            >= -TolerancePower);

                        N = nnz(h);

                        assert(N >= 1);

                        % Overshoot cannot exceed the
                        % contribution of the last
                        % included harmonic, apart
                        % from numerical precision.
                        LastPower = ...
                            PSD(Order(N))/TotalPower;

                        assert(BandwidthError ...
                            <= LastPower+TolerancePower);

                        if N > 1

                            PreviousPower = sum( ...
                                PSD(Order(1:N-1))) / ...
                                TotalPower;

                            assert(PreviousPower ...
                                < Target+TolerancePower);
                        end

                    else

                        BandwidthError = ...
                            abs(RetainedPower-Target);

                        assert(BandwidthError ...
                            < TolerancePower);
                    end


                    %% 4I. Terminal cutoff

                    if K == R

                        % Every manuscript configuration
                        % must return the identity.
                        if f <= 5

                            assert(isequal(h,ones(R,1)));

                            assert(EffectiveK == R);

                            assert(abs(RetainedPower-1) ...
                                < TolerancePower);
                        end

                        if ~strcmp(Method,'rectangular')

                            assert(Info.Parameter == 0);
                        end
                    end


                    %% 4J. Store characterization

                    Results.EffectiveK( ...
                        s,k,session,direction,f) = ...
                        EffectiveK;

                    Results.RetainedPower( ...
                        s,k,session,direction,f) = ...
                        RetainedPower;

                    Results.Parameter( ...
                        s,k,session,direction,f) = ...
                        Info.Parameter;

                    Results.Target( ...
                        s,k,session,direction,f) = ...
                        Target;

                    Results.BandwidthError( ...
                        s,k,session,direction,f) = ...
                        BandwidthError;

                    Results.FilterDifference( ...
                        s,k,session,direction,f) = ...
                        FilterDifference;

                    Results.ExactMatch( ...
                        s,k,session,direction,f) = ...
                        IsExact;

                    Results.Fallback( ...
                        s,k,session,direction,f) = ...
                        IsFallback;

                    Results.IdentityResponse( ...
                        s,k,session,direction,f) = ...
                        all(h == 1);

                    Results.LimitingResponse( ...
                        s,k,session,direction,f) = ...
                        isinf(Info.Parameter);
                end
            end
        end
    end


    %% 4K. Participant-level completion

    Results.Completed(s) = true;

    Results.Runtime(s) = toc(SubjectTimer);

    fprintf(['Subject %d/%d (HCP %d): ' ...
        '%.2f seconds\n'], ...
        s,S,Data.SubjectIndices(s), ...
        Results.Runtime(s));
end

Results.TotalRuntime = toc(TotalTimer);



%% 5. Global validation summary

assert(all(Results.Completed));

NumConfigurations = numel(Results.ExactMatch);

NumExactMatches = nnz(Results.ExactMatch);

NumFallbackCases = nnz(Results.Fallback);

assert(NumConfigurations == ...
    NumExpectedConfigurations);

assert(NumExactMatches+NumFallbackCases == ...
    NumConfigurations);

% All five manuscript-relevant configurations
% must agree exactly with the original function.
assert(all(Results.ExactMatch(:,:,:,:,1:5),'all'));

assert(~any(Results.Fallback(:,:,:,:,1:5),'all'));

fprintf('\nGlobal validation summary:\n');

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Exact matches: %d/%d\n', ...
    NumExactMatches,NumConfigurations);

fprintf('Rectangular fallback cases: %d\n', ...
    NumFallbackCases);

fprintf('Manuscript configurations: %d/%d exact\n', ...
    nnz(Results.ExactMatch(:,:,:,:,1:5)), ...
    numel(Results.ExactMatch(:,:,:,:,1:5)));

fprintf('Maximum harmonic residual: %.16g\n', ...
    max(Results.HarmonicResidual));

fprintf('Mean runtime per participant: %.2f seconds\n', ...
    mean(Results.Runtime));

fprintf('Total validation runtime: %.2f seconds\n', ...
    Results.TotalRuntime);

fprintf('Estimated full-cohort validation runtime: %.2f minutes\n', ...
    mean(Results.Runtime)*875/60);



%% 6. Configuration-specific numerical summary

NumEvaluated = zeros(NumFilters,1);

ExactMatches = zeros(NumFilters,1);

FallbackCases = zeros(NumFilters,1);

MaxFilterDifference = zeros(NumFilters,1);

MaxBandwidthError = zeros(NumFilters,1);

MedianBandwidthError = zeros(NumFilters,1);

IdentityResponses = zeros(NumFilters,1);

LimitingResponses = zeros(NumFilters,1);

for f = 1:NumFilters

    NumEvaluated(f) = ...
        numel(Results.ExactMatch(:,:,:,:,f));

    ExactMatches(f) = ...
        nnz(Results.ExactMatch(:,:,:,:,f));

    FallbackCases(f) = ...
        nnz(Results.Fallback(:,:,:,:,f));

    MaxFilterDifference(f) = ...
        max(Results.FilterDifference(:,:,:,:,f),[],'all');

    Errors = Results.BandwidthError(:,:,:,:,f);

    MaxBandwidthError(f) = max(abs(Errors),[],'all');

    MedianBandwidthError(f) = median(abs(Errors),'all');

    IdentityResponses(f) = ...
        nnz(Results.IdentityResponse(:,:,:,:,f));

    LimitingResponses(f) = ...
        nnz(Results.LimitingResponse(:,:,:,:,f));
end

NumericalSummary = table( ...
    string(FilterLabels), ...
    NumEvaluated, ...
    ExactMatches, ...
    FallbackCases, ...
    MaxFilterDifference, ...
    MaxBandwidthError, ...
    MedianBandwidthError, ...
    IdentityResponses, ...
    LimitingResponses, ...
    'VariableNames',{ ...
        'Configuration', ...
        'NumEvaluated', ...
        'ExactMatches', ...
        'FallbackCases', ...
        'MaxFilterDifference', ...
        'MaxBandwidthError', ...
        'MedianBandwidthError', ...
        'IdentityResponses', ...
        'LimitingResponses'});

disp(NumericalSummary);



%% 7. Characterization of smooth filtering parameters

% Summarize strictly positive finite parameters
% separately from identity and limiting responses.

ParameterSummary = table();

for f = 2:5

    for session = 1:2

        for direction = 1:2

            Values = Results.Parameter( ...
                :,:,session,direction,f);

            Values = Values( ...
                isfinite(Values) & Values > 0);

            if isempty(Values)

                Statistics = nan(1,5);

            else

                Statistics = [
                    min(Values), ...
                    prctile(Values,25), ...
                    median(Values), ...
                    prctile(Values,75), ...
                    max(Values)
                    ];
            end

            CurrentRow = table( ...
                string(FilterLabels{f}), ...
                string(SessionNames{session}), ...
                string(DirectionNames{direction}), ...
                numel(Values), ...
                Statistics(1), ...
                Statistics(2), ...
                Statistics(3), ...
                Statistics(4), ...
                Statistics(5), ...
                'VariableNames',{ ...
                    'Configuration', ...
                    'Session', ...
                    'Direction', ...
                    'NumFinitePositive', ...
                    'Minimum', ...
                    'Q25', ...
                    'Median', ...
                    'Q75', ...
                    'Maximum'});

            ParameterSummary = [
                ParameterSummary;CurrentRow
                ];
        end
    end
end

disp(ParameterSummary);



%% 8. Characterization of bandwidth differences

% Compare smooth power-matched effective harmonic
% counts with the original rectangular cutoffs.
%
% Compare smooth index-matched retained power with
% the original rectangular retained power.

ReferenceK = reshape(KValues,1,NumK,1,1);

Results.DeltaK_Heat_Power = ...
    Results.EffectiveK(:,:,:,:,3)-ReferenceK;

Results.DeltaK_Regularized_Power = ...
    Results.EffectiveK(:,:,:,:,5)-ReferenceK;

Results.DeltaPower_Heat_Indices = ...
    Results.RetainedPower(:,:,:,:,2) - ...
    Results.ReferencePower;

Results.DeltaPower_Regularized_Indices = ...
    Results.RetainedPower(:,:,:,:,4) - ...
    Results.ReferencePower;

% Exclude the trivial full-spectrum identity
% when summarizing bandwidth differences.
Nonterminal = 1:NumK-1;

CharacterizationSummary = table();

for session = 1:2

    for direction = 1:2

        Values = {
            Results.DeltaK_Heat_Power( ...
                :,Nonterminal,session,direction)
            Results.DeltaK_Regularized_Power( ...
                :,Nonterminal,session,direction)
            Results.DeltaPower_Heat_Indices( ...
                :,Nonterminal,session,direction)
            Results.DeltaPower_Regularized_Indices( ...
                :,Nonterminal,session,direction)
            };

        MetricNames = {
            'DeltaK_Heat_Power'
            'DeltaK_Regularized_Power'
            'DeltaPower_Heat_Indices'
            'DeltaPower_Regularized_Indices'
            };

        for c = 1:numel(Values)

            V = Values{c}(:);

            CurrentRow = table( ...
                string(MetricNames{c}), ...
                string(SessionNames{session}), ...
                string(DirectionNames{direction}), ...
                min(V), ...
                prctile(V,25), ...
                median(V), ...
                mean(V), ...
                prctile(V,75), ...
                max(V), ...
                'VariableNames',{ ...
                    'Metric', ...
                    'Session', ...
                    'Direction', ...
                    'Minimum', ...
                    'Q25', ...
                    'Median', ...
                    'Mean', ...
                    'Q75', ...
                    'Maximum'});

            CharacterizationSummary = [
                CharacterizationSummary;CurrentRow
                ];
        end
    end
end

disp(CharacterizationSummary);



%% 9. Characterize rectangular numerical fallback

% Identify exactly which participants, sessions,
% directions and cutoffs required the correction.

FallbackMask = Results.Fallback(:,:,:,:,6);

[s,k,session,direction] = ind2sub( ...
    size(FallbackMask),find(FallbackMask));

SubjectIDs = Data.SubjectIndices(:);

FallbackSummary = table( ...
    SubjectIDs(s), ...
    reshape(KValues(k),[],1), ...
    reshape(string(SessionNames(session)),[],1), ...
    reshape(string(DirectionNames(direction)),[],1), ...
    'VariableNames',{ ...
        'SubjectID', ...
        'K', ...
        'Session', ...
        'Direction'});

disp(FallbackSummary);



%% 10. Save validation outputs

Results.NumericalSummary = NumericalSummary;

Results.ParameterSummary = ParameterSummary;

Results.CharacterizationSummary = ...
    CharacterizationSummary;

Results.FallbackSummary = FallbackSummary;

if SaveResults

    save(OutputFile,'Results','Cfg','-v7.3');

    fprintf('\nValidation results saved to:\n%s\n', ...
        OutputFile);
end

disp('All empirical spectral filter validation tests passed.');
