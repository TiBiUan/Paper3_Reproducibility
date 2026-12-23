function XHat = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,Threshold)
% GSPTB_ComputeGraphFourierCoefficients - Compute graph
% Fourier coefficients from two functional acquisitions.
%
% Syntax:
%   XHat = GSPTB_ComputeGraphFourierCoefficients( ...
%       U,X,FD,Threshold)
%
% Description:
%   Computes graph Fourier coefficients after frame
%   censoring and concatenation of two functional
%   acquisitions.
%
%   Frames with nonfinite framewise displacement or
%   displacement greater than or equal to Threshold
%   are excluded from each acquisition.
%
%   The retained functional time courses are concatenated
%   and projected onto the supplied graph harmonic basis.
%
% Inputs:
%   U         - R-by-R real orthonormal harmonic matrix,
%               in single or double precision.
%               Columns correspond to graph harmonics.
%
%   X         - Two-element cell vector containing functional
%               time courses. Each element is a T-by-R matrix
%               in single or double precision.
%
%   FD        - T-by-2 framewise displacement matrix, or
%               T-by-1-by-2 array with a singleton
%               participant dimension.
%
%               Acquisitions follow the ordering in X.
%               Nonfinite values are treated as censored
%               frames.
%
%   Threshold - Positive finite scalar scrubbing threshold.
%
% Outputs:
%   XHat      - Tclean-by-R double-precision matrix of
%               graph Fourier coefficients, where Tclean
%               is the total number of retained frames
%               across both acquisitions.
%
% Notes:
%   - U is assumed to be orthonormal. This property is
%     not explicitly checked to avoid unnecessary
%     computational overhead.
%   - The ordering of the Fourier coefficients follows
%     the ordering of the columns of U.
%   - At least three frames must remain after scrubbing.
%   - Functional values in retained frames must be finite.
%     Nonfinite values in censored frames are permitted.
%   - Functional acquisitions are concatenated before
%     conversion to double precision, preserving the
%     original numerical precision convention.
%   - Spectral projection is performed in double precision.
%   - No temporal centering or normalization is performed.
%   - No spectral filtering is applied.
%   - Conversion of the Fourier coefficients to single
%     precision for memory-efficient caching, if desired,
%     is left to the calling script.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.
%
% See also:
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeWeightedFilteredFC



    %% 1. Input validation

    validateattributes(U,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'}, ...
        mfilename,'U');

    validateattributes(X,{'cell'}, ...
        {'vector','numel',2},mfilename,'X');

    validateattributes(Threshold,{'numeric'}, ...
        {'scalar','real','finite','positive'}, ...
        mfilename,'Threshold');

    % Accept both conventional displacement matrices and
    % singleton-participant slices of displacement arrays.
    assert(isnumeric(FD) && isreal(FD) && ...
        (ismatrix(FD) && size(FD,2) == 2 || ...
         ndims(FD) == 3 && size(FD,2) == 1 && ...
         size(FD,3) == 2), ...
        'FD must contain two acquisitions.');

    % Number of regions and harmonics.
    R = size(U,1);

    % Validate the format and dimensions of each acquisition.
    for run = 1:2

        validateattributes(X{run},{'single','double'}, ...
            {'2d','real','ncols',R,'nrows',size(FD,1)}, ...
            mfilename,sprintf('X{%d}',run));
    end



    %% 2. Frame censoring and concatenation

    % Initialize the concatenated functional time courses.
    XClean = [];

    for run = 1:2

        % Retain frames with finite displacement strictly
        % below the scrubbing threshold.
        Keep = isfinite(FD(:,run)) & ...
            FD(:,run) < Threshold;

        % Append retained frames without explicitly
        % modifying their numerical precision.
        XClean = [XClean; X{run}(Keep,:)];
    end

    % Ensure sufficient data remain after censoring.
    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');

    % Nonfinite values are permitted only in censored frames.
    assert(all(isfinite(XClean(:))), ...
        'Nonfinite functional values in retained frames.');



    %% 3. Graph Fourier transform

    % Convert the concatenated functional time courses
    % and harmonic basis to double precision before
    % spectral projection.
    XHat = double(XClean)*double(U);

    % Ensure that spectral projection produced valid
    % Fourier coefficients.
    assert(all(isfinite(XHat(:))), ...
        'Nonfinite graph Fourier coefficients.');
end