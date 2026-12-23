function [FC_Low,FC_High] = GSPTB_ComputeFilteredFC( ...
    U,X,FD,K,Threshold)
% GSPTB_ComputeFilteredFC - Compute functional connectivity
% after low- and high-frequency rectangular spectral filtering.
%
% Syntax:
%   [FC_Low,FC_High] = GSPTB_ComputeFilteredFC( ...
%       U,X,FD,K,Threshold)
%
% Description:
%   Computes regional functional connectivity after low-
%   and high-frequency graph spectral filtering of two
%   functional acquisitions.
%
%   Frames with nonfinite framewise displacement or framewise
%   displacement greater than or equal to Threshold are
%   excluded. The remaining frames are concatenated across
%   runs and projected onto an orthonormal harmonic basis.
%
%   Low- and high-frequency filtering are performed by
%   retaining the first and last K harmonics, respectively,
%   before reconstruction in regional space.
%
% Inputs:
%   U         - R-by-R real orthonormal harmonic matrix,
%               in single or double precision.
%               Columns are ordered from low to high
%               graph frequency.
%
%   X         - Two-element cell vector containing functional
%               time courses. Each element is a T-by-R matrix
%               in single or double precision.
%
%   FD        - T-by-2 framewise displacement matrix, or
%               T-by-1-by-2 array with a singleton participant
%               dimension.
%
%               Acquisitions follow the ordering in X.
%               Nonfinite values are treated as censored frames.
%
%   K         - Number of retained harmonics in each spectral
%               band. Integer scalar between 1 and R.
%
%   Threshold - Positive finite scalar scrubbing threshold.
%
% Outputs:
%   FC_Low    - R-by-R double-precision Pearson functional
%               connectivity matrix computed from the
%               low-frequency regional time courses.
%
%   FC_High   - R-by-R double-precision Pearson functional
%               connectivity matrix computed from the
%               high-frequency regional time courses.
%
% Notes:
%   - U is assumed to be orthonormal and appropriately ordered.
%     These properties are not explicitly checked to avoid
%     unnecessary computational overhead during repeated
%     filtering operations.
%   - At least three frames must remain after scrubbing.
%   - Functional values should be finite in retained frames.
%     Nonfinite values in censored frames do not enter the
%     computation.
%   - Both spectral bands retain K harmonics.
%   - Low- and high-frequency supports are complementary
%     when 2*K = R, overlap when 2*K > R, and leave a
%     spectral gap when 2*K < R.
%   - K = R retains the complete spectrum in both bands.
%   - Concatenation, spectral projection and reconstruction
%     preserve the numerical precision conventions of the
%     original implementation.
%   - Unlike GSPTB_ComputeWeightedFilteredFC, no explicit
%     conversion to double precision is performed before
%     spectral projection and reconstruction.
%   - Functional connectivity and temporal standard
%     deviations are computed in double precision.
%   - Regions with temporal standard deviation below eps
%     have their corresponding FC rows and columns set
%     to zero, preserving the original implementation.
%
% Dependencies:
%   Statistics and Machine Learning Toolbox (corr).
%
% See also:
%   GSPTB_ComputeWeightedFilteredFC
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeSpectralFilter



    %% 1. Input validation

    validateattributes(U,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'});

    validateattributes(K,{'numeric'}, ...
        {'scalar','real','finite','integer','positive', ...
         '<=',size(U,1)});

    validateattributes(Threshold,{'numeric'}, ...
        {'scalar','real','finite','positive'});

    validateattributes(X,{'cell'},{'vector','numel',2});

    % Accept both conventional displacement matrices and
    % singleton-participant slices of displacement arrays.
    assert(isnumeric(FD) && isreal(FD) && ...
        (ismatrix(FD) && size(FD,2) == 2 || ...
         ndims(FD) == 3 && size(FD,2) == 1 && ...
         size(FD,3) == 2), ...
        'FD must contain two acquisitions.');

    % Validate the numerical format of each acquisition.
    for run = 1:2

        validateattributes(X{run},{'single','double'}, ...
            {'2d','real'});
    end

    % Number of regions and harmonics.
    R = size(U,1);

    assert(size(U,2) == R);

    assert(K >= 1 && K <= R);

    assert(numel(X) == 2);



    %% 2. Frame censoring and concatenation

    % Initialize the concatenated functional time courses.
    XClean = [];

    for run = 1:2

        % Verify consistency of regional and temporal dimensions.
        assert(size(X{run},2) == R);

        assert(size(X{run},1) == size(FD,1));

        % Retain frames with finite displacement strictly
        % below the scrubbing threshold.
        Keep = isfinite(FD(:,run)) & ...
            FD(:,run) < Threshold;

        % Append the retained frames from the current run.
        XClean = [XClean; X{run}(Keep,:)];
    end

    % Ensure sufficient data for correlation estimation.
    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');



    %% 3. Graph Fourier transform

    % Project the concatenated regional time courses onto
    % the harmonic basis, preserving their native precision.
    XHat = XClean * U;



    %% 4. Spectral reconstruction

    % Reconstruct regional time courses using the first
    % K harmonics.
    XLow = XHat(:,1:K) * U(:,1:K)';

    % Reconstruct regional time courses using the last
    % K harmonics.
    XHigh = XHat(:,R-K+1:R) * U(:,R-K+1:R)';



    %% 5. Functional connectivity

    % Compute Pearson correlations in double precision.
    FC_Low = corr(double(XLow));

    FC_High = corr(double(XHigh));



    %% 6. Zero-variance handling

    % Identify regions with negligible temporal variance
    % in each spectral reconstruction.
    ZeroVarLow = std(double(XLow),0,1) < eps;

    ZeroVarHigh = std(double(XHigh),0,1) < eps;

    % Set the corresponding low-frequency FC rows and
    % columns to zero.
    FC_Low(ZeroVarLow,:) = 0;
    FC_Low(:,ZeroVarLow) = 0;

    % Apply the same convention to high-frequency FC.
    FC_High(ZeroVarHigh,:) = 0;
    FC_High(:,ZeroVarHigh) = 0;
end