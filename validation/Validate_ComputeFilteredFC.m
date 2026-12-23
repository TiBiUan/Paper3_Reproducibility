% Validate_ComputeFilteredFC - Validate low- and high-frequency
% rectangular graph spectral filtering.
%
% Description:
%   Validates the numerical implementation of
%   GSPTB_ComputeFilteredFC using synthetic functional time
%   courses and representative empirical HCP acquisitions.
%
%   The validation assesses the mathematical properties of
%   rectangular spectral filtering, frame censoring,
%   zero-variance handling, input validation, numerical
%   reproducibility relative to the original implementation,
%   and agreement with weighted spectral filtering.
%
%   Differences attributable to the numerical precision
%   conventions of the rectangular and weighted filtering
%   implementations are also characterized.
%
% Configuration:
%   Root         - Path to the Paper 3 Inputs directory.
%
%   RunEmpirical - Logical flag indicating whether empirical
%                  validation should be performed.
%                  Default: true.
%
% Validation tests:
%   Test 1 - Identity basis and zero-variance handling.
%   Test 2 - Agreement with independent spectral projectors.
%   Test 3 - Full spectral support.
%   Test 4 - Single-harmonic reconstruction.
%   Test 5 - Overlapping spectral supports.
%   Test 6 - Frame censoring and displacement array layout.
%   Test 7 - Rejection of invalid inputs.
%   Test 8 - Original implementation and weighted filtering
%            comparisons using synthetic data.
%   Test 9 - Empirical validation using HCP data.
%
% Notes:
%   - Synthetic data are generated using a fixed random seed.
%   - Comparisons with the original implementation require
%     exact numerical equality.
%   - Independent double-precision comparisons use an
%     absolute tolerance of 1e-10 to accommodate numerical
%     roundoff.
%   - Differences between native-precision rectangular
%     filtering and double-precision weighted filtering
%     are quantified rather than subjected to this tolerance.
%   - Empirical validation uses ten evenly spaced participant
%     positions, both resting-state sessions and eight
%     representative spectral cutoffs for the reference atlas.
%   - Empirical validation is not exhaustive across the
%     complete cohort or the complete spectral cutoff grid.
%   - Downstream behavioral prediction is not assessed.
%
% Dependencies:
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeFilteredFC_Original
%   GSPTB_ComputeWeightedFilteredFC
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%
%   Statistics and Machine Learning Toolbox (corr).



%% 0. Initialization

clear;

clc;

% Ensure reproducibility of the synthetic data.
rng(42,'twister');

% Path to the empirical input data.
Root = '/Users/bolton/Desktop/Paper3_Reproducibility/Inputs';

% Enable or disable empirical validation.
RunEmpirical = true;

% Record the total validation time.
Timer = tic;

% Synthetic data configuration.
R = 12;

T = 80;

Threshold = 0.5;

% Generate a random orthonormal harmonic basis.
[U,~] = qr(randn(R));

% Generate two independent functional acquisitions.
X = {randn(T,R),randn(T,R)};

% Initially retain all functional frames.
FD = zeros(T,2);

% Absolute tolerance for double-precision comparisons.
Tol = 1e-10;



%% 1. Identity basis and zero-variance handling

% With an identity harmonic basis, spectral filtering
% directly retains or suppresses individual regions.
[A,B] = GSPTB_ComputeFilteredFC( ...
    eye(R),X,FD,4,Threshold);

% Concatenate the two unfiltered acquisitions.
Y = vertcat(X{:});

% Construct the expected low-frequency FC matrix.
E = zeros(R);

E(1:4,1:4) = corr(Y(:,1:4));

% Construct the expected high-frequency FC matrix.
F = zeros(R);

F(end-3:end,end-3:end) = corr(Y(:,end-3:end));

% Suppressed regions must have zero-valued FC rows
% and columns.
Check(A,E,Tol);

Check(B,F,Tol);

fprintf('Test 1: Identity basis -- PASS\n');



%% 2. Agreement with independent spectral projectors

% Compute filtered FC using the random harmonic basis.
[A,B] = GSPTB_ComputeFilteredFC(U,X,FD,4,Threshold);

% Construct the low- and high-frequency reference
% time courses using explicit spectral projectors.
YLow = Y * (U(:,1:4)*U(:,1:4)');

YHigh = Y * (U(:,end-3:end)*U(:,end-3:end)');

% Compare against independently reconstructed signals.
Check(A,ReferenceFC(YLow),Tol);

Check(B,ReferenceFC(YHigh),Tol);

fprintf('Test 2: Spectral projectors -- PASS\n');



%% 3. Full spectral support

% Retaining all harmonics must recover the original
% functional time courses, up to numerical precision.
[A,B] = GSPTB_ComputeFilteredFC(U,X,FD,R,Threshold);

% Compute unfiltered functional connectivity.
ExpectedFC = corr(Y);

% Both spectral reconstructions must recover the
% unfiltered FC matrix.
Check(A,ExpectedFC,Tol);

Check(B,ExpectedFC,Tol);

fprintf('Test 3: Full spectral support -- PASS\n');



%% 4. Single-harmonic reconstruction

% Retain only the first and last harmonics.
[A,B] = GSPTB_ComputeFilteredFC(U,X,FD,1,Threshold);

% For nondegenerate rank-one reconstructions, regional
% correlations are determined by the relative signs of
% the retained harmonic coefficients.
ExpectedLow = sign(U(:,1))*sign(U(:,1))';

ExpectedHigh = sign(U(:,end))*sign(U(:,end))';

% Compare against the analytical reference matrices.
Check(A,ExpectedLow,Tol);

Check(B,ExpectedHigh,Tol);

fprintf('Test 4: Single harmonic -- PASS\n');



%% 5. Overlapping spectral supports

% Select a cutoff larger than half the spectrum.
K = 9;

[A,B] = GSPTB_ComputeFilteredFC(U,X,FD,K,Threshold);

% Both bands must retain K harmonics, even though
% their spectral supports overlap.
YLow = Y * (U(:,1:K)*U(:,1:K)');

YHigh = Y * (U(:,end-K+1:end)*U(:,end-K+1:end)');

% Compare against independent spectral projectors.
Check(A,ReferenceFC(YLow),Tol);

Check(B,ReferenceFC(YHigh),Tol);

fprintf('Test 5: Overlapping supports -- PASS\n');



%% 6. Frame censoring and displacement array layout

% Introduce frames at the scrubbing threshold, above
% the threshold, and with nonfinite displacement.
D = FD;

D(1:4,1) = [0.5;0.6;NaN;Inf];

D(5,2) = 0.5;

% Independently concatenate the frames expected to
% remain after censoring.
Yc = [X{1}(5:end,:);X{2}([1:4,6:T],:)];

% Retain the complete spectrum to isolate the effects
% of frame censoring.
[A,B] = GSPTB_ComputeFilteredFC(U,X,D,R,Threshold);

ExpectedFC = corr(Yc);

Check(A,ExpectedFC,Tol);

Check(B,ExpectedFC,Tol);


% Verify equivalence between T-by-2 displacement
% matrices and T-by-1-by-2 displacement arrays.
D3 = reshape(D,T,1,2);

[A3,B3] = GSPTB_ComputeFilteredFC( ...
    U,X,D3,R,Threshold);

assert(isequaln(A,A3) && isequaln(B,B3), ...
    'Displacement array layout mismatch.');


% Nonfinite functional values in censored frames
% must not influence the reconstructed FC matrices.
Z = X;

Z{1}(1,:) = NaN;

[AZ,BZ] = GSPTB_ComputeFilteredFC( ...
    U,Z,D,R,Threshold);

assert(isequaln(A,AZ) && isequaln(B,BZ), ...
    'Censored functional values influenced FC.');

fprintf('Test 6: Frame censoring and FD layout -- PASS\n');



%% 7. Rejection of invalid inputs

% Retain only two frames across both acquisitions.
D = ones(T,2);

D(1:2,1) = 0;

% Insufficient number of retained frames.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,D,4,Threshold), ...
    'Insufficient frames after scrubbing');

% Noninteger spectral cutoff.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,FD,1.5,Threshold),'');

% Zero spectral cutoff.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,FD,0,Threshold),'');

% Spectral cutoff exceeding the number of harmonics.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,FD,R+1,Threshold),'');

% Invalid number of displacement acquisitions.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,zeros(T,3),4,Threshold),'FD must');

% Nonfinite scrubbing threshold.
MustFail(@() GSPTB_ComputeFilteredFC( ...
    U,X,FD,4,NaN),'');

fprintf('Test 7: Invalid inputs -- PASS\n');



%% 8. Original implementation and weighted filtering

% Initialize the maximum observed differences.
MaxNative = 0;

MaxDouble = 0;

% Consider three numerical precision configurations:
%
%   Mode 1: Both acquisitions in double precision.
%   Mode 2: Both acquisitions in single precision.
%   Mode 3: Mixed single- and double-precision acquisitions.
for Mode = 1:3

    Z = X;

    if Mode >= 2

        Z{1} = single(Z{1});
    end

    if Mode == 2

        Z{2} = single(Z{2});
    end

    % Include single-harmonic, nonoverlapping,
    % complementary, overlapping and full-spectrum
    % filtering configurations.
    for K = [1,4,6,9,R]

        [d,dd] = Compare(U,Z,FD,K,Threshold,Tol);

        % Update the maximum native-precision difference.
        MaxNative = max(MaxNative,d);

        % Update the maximum double-precision difference.
        MaxDouble = max(MaxDouble,dd);
    end
end

fprintf(['Test 8: Original implementation and weighted ' ...
    'filtering -- PASS\n']);

fprintf('Synthetic max native vs weighted: %.9g\n', ...
    MaxNative);

fprintf('Synthetic max double vs weighted: %.9g\n', ...
    MaxDouble);



%% 9. Empirical validation

if RunEmpirical


    %% 9.1. Data loading and configuration

    Cfg = GSPTB_Paper3Config();

    % Select ten approximately evenly spaced participant
    % positions from the complete HCP cohort.
    Cfg.Data.ToLoad = round(linspace(1,875,10));

    % Initialize the reference atlas configuration.
    [~,Cfg] = GSPTB_LoadGeometry(Cfg,Root);

    % Load functional and structural data.
    Data = GSPTB_LoadPaper3Data(Cfg,Root);

    Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

    % Number of retained regions.
    R = Data.NumRegions;

    % Representative spectral cutoffs spanning the spectrum.
    KValues = unique([1,5, ...
        round(R*[0.1,0.25,0.5,0.75,0.9]),R]);

    Threshold = Cfg.Data.ScrubbingThreshold;

    % Total number of empirical filtering configurations.
    N = Data.NumSubjects * numel(Cfg.Tasks.Names) * ...
        numel(KValues);

    % Store maximum absolute FC differences for each
    % configuration:
    %
    %   Column 1: Native rectangular vs weighted filtering.
    %   Column 2: Double rectangular vs weighted filtering.
    Results = zeros(N,2);

    Row = 0;


    %% 9.2. Participant-wise validation

    for s = 1:Data.NumSubjects

        % Compute the participant-specific normalized
        % Laplacian and ordered harmonic basis.
        L = GSPTB_ComputeNormalizedLaplacian(Adj{s});

        [U,~] = GSPTB_ComputeSortedHarmonics(L);

        % Repeat the validation for both resting-state
        % sessions.
        for t = 1:numel(Cfg.Tasks.Names)

            % Retrieve the two functional acquisitions.
            Name = ['X_',Cfg.Tasks.Names{t}];

            Z = Data.(Name){s};

            % Retrieve the corresponding displacement
            % time courses in their original array layout.
            D = Data.FramewiseDisplacement( ...
                :,s,(t-1)*2+(1:2));

            % Evaluate each representative spectral cutoff.
            for K = KValues

                Row = Row+1;

                [Results(Row,1),Results(Row,2)] = ...
                    Compare(U,Z,D,K,Threshold,Tol);
            end
        end

        fprintf('Participant %d/%d (HCP %d) -- PASS\n', ...
            s,Data.NumSubjects,Data.SubjectIndices(s));
    end


    %% 9.3. Empirical validation summary

    fprintf('\nEmpirical validation summary:\n');

    fprintf('Empirical configurations: %d\n',Row);

    % Each configuration includes low- and high-frequency
    % FC comparisons with the original implementation.
    fprintf('Exact original FC matches: %d/%d\n', ...
        2*Row,2*Row);

    fprintf('Native vs weighted max: %.9g\n', ...
        max(Results(:,1)));

    fprintf('Native vs weighted median of maxima: %.9g\n', ...
        median(Results(:,1)));

    fprintf('Double vs weighted max: %.9g\n', ...
        max(Results(:,2)));
end



%% 10. Global validation summary

fprintf('\nGlobal validation summary:\n');

if RunEmpirical

    fprintf('Tests passed: 9/9\n');

else

    fprintf('Synthetic tests passed: 8/8\n');

    fprintf('Empirical validation was not performed.\n');
end

fprintf('Elapsed time: %.2f seconds\n',toc(Timer));



%% Local functions

function [d,dd] = Compare(U,X,FD,K,Threshold,Tol)
% Compare - Compare rectangular and weighted filtering.
%
% Description:
%   Requires exact agreement between the revised and original
%   rectangular filtering implementations.
%
%   Quantifies the differences between rectangular filtering
%   using its native numerical precision and weighted
%   filtering using double precision.
%
%   Also verifies agreement when both implementations receive
%   identical double-precision functional time courses and
%   harmonic bases.
%
% Outputs:
%   d  - Maximum absolute FC difference between native-
%        precision rectangular and weighted filtering.
%
%   dd - Maximum absolute FC difference between double-
%        precision rectangular and weighted filtering.



    %% 1. Comparison with the original implementation

    R = size(U,1);

    [A,B] = GSPTB_ComputeFilteredFC( ...
        U,X,FD,K,Threshold);

    [H,J] = GSPTB_ComputeFilteredFC_Original( ...
        U,X,FD,K,Threshold);

    % Both FC matrices must be reproduced exactly.
    assert(isequaln(A,H) && isequaln(B,J), ...
        'Original implementation mismatch.');



    %% 2. Native-precision comparison with weighted filtering

    % Construct the equivalent binary low-pass filter.
    hL = zeros(R,1);

    hL(1:K) = 1;

    % Construct the equivalent binary high-pass filter.
    hH = zeros(R,1);

    hH(end-K+1:end) = 1;

    % The weighted implementation requires a T-by-2
    % displacement matrix.
    FD = reshape(FD,size(FD,1),2);

    % Compute FC using the equivalent weighted filters.
    W = GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,hL,Threshold);

    V = GSPTB_ComputeWeightedFilteredFC( ...
        U,X,FD,hH,Threshold);



    %% 3. Double-precision comparison with weighted filtering

    % Reproduce the original concatenation convention
    % before converting the time courses to double.
    Y = [];

    for r = 1:2

        Keep = isfinite(FD(:,r)) & ...
            FD(:,r) < Threshold;

        Y = [Y; X{r}(Keep,:)];
    end

    % Supply identical double-precision retained frames
    % to both filtering implementations.
    %
    % The second acquisition is a dummy acquisition
    % whose frames are all censored.
    Z = {double(Y),zeros(size(Y))};

    D = [zeros(size(Y,1),1),inf(size(Y,1),1)];

    % Rectangular filtering in double precision.
    [C,E] = GSPTB_ComputeFilteredFC( ...
        double(U),Z,D,K,Threshold);

    % Weighted filtering in double precision.
    P = GSPTB_ComputeWeightedFilteredFC( ...
        double(U),Z,D,hL,Threshold);

    Q = GSPTB_ComputeWeightedFilteredFC( ...
        double(U),Z,D,hH,Threshold);

    % Equivalent double-precision filters must agree
    % within the specified numerical tolerance.
    Check(C,P,Tol);

    Check(E,Q,Tol);



    %% 4. Quantification of numerical differences

    % Ensure that all native-precision FC comparisons
    % involve finite values.
    assert(all(isfinite([A(:);B(:);W(:);V(:)])), ...
        'Nonfinite FC.');

    % Maximum difference across both spectral bands.
    d = max([abs(A(:)-W(:));abs(B(:)-V(:))]);

    dd = max([abs(C(:)-P(:));abs(E(:)-Q(:))]);
end



function F = ReferenceFC(Y)
% ReferenceFC - Compute reference functional connectivity.
%
% Description:
%   Computes Pearson functional connectivity in double
%   precision and applies the zero-variance convention
%   of the original rectangular filtering implementation.
%
% Inputs:
%   Y - Functional time courses in regional space.
%
% Outputs:
%   F - Reference functional connectivity matrix.

    % Compute Pearson functional connectivity.
    F = corr(double(Y));

    % Identify regions with negligible temporal variance.
    Bad = std(double(Y),0,1) < eps;

    % Set the corresponding rows and columns to zero.
    F(Bad,:) = 0;
    F(:,Bad) = 0;
end



function Check(A,B,Tol)
% Check - Verify numerical agreement between FC matrices.
%
% Description:
%   Requires identical matrix dimensions, finite values
%   and a maximum absolute difference no greater than Tol.
%
% Inputs:
%   A   - First functional connectivity matrix.
%
%   B   - Second functional connectivity matrix.
%
%   Tol - Absolute numerical tolerance.

    % Verify dimensional consistency.
    assert(isequal(size(A),size(B)), ...
        'FC dimensions differ.');

    % Verify that both matrices contain finite values.
    assert(all(isfinite(A(:))) && all(isfinite(B(:))), ...
        'Nonfinite FC values.');

    % Verify agreement within the numerical tolerance.
    assert(max(abs(A(:)-B(:))) <= Tol, ...
        'FC tolerance exceeded.');
end



function MustFail(f,Message)
% MustFail - Verify rejection of an invalid request.
%
% Description:
%   Executes a supplied function handle and requires
%   an error to be raised.
%
%   When a nonempty diagnostic substring is supplied,
%   the error message must contain that substring.
%
% Inputs:
%   f       - Function handle corresponding to an
%             invalid computational request.
%
%   Message - Expected diagnostic substring.
%             An empty string permits any error message.

    try

        f();

    catch ME

        % Verify the expected diagnostic, when supplied.
        assert(isempty(Message) || ...
            contains(ME.message,Message),ME.message);

        return
    end

    % Reaching this point indicates that the invalid
    % request was not rejected.
    error('Expected failure did not occur');
end