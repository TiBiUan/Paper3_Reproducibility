function XFiltered = GSPTB_ReconstructFilteredSignal(U,XHat,h)
% GSPTB_ReconstructFilteredSignal - Reconstruct regional
% time courses after weighted graph spectral filtering.
%
% Syntax:
%   XFiltered = GSPTB_ReconstructFilteredSignal(U,XHat,h)
%
% Description:
%   Applies a spectral weighting vector to graph Fourier
%   coefficients and reconstructs the resulting signal
%   in regional space.
%
%   For a harmonic matrix U and spectral weighting vector h,
%   the reconstruction is equivalent to:
%
%       XFiltered = XHat*diag(h)*U'
%
%   The diagonal weighting matrix is not explicitly formed.
%   Instead, the Fourier coefficients are multiplied
%   element-wise by the corresponding spectral weights.
%
% Inputs:
%   U         - R-by-R real orthonormal harmonic matrix,
%               in single or double precision.
%               Columns correspond to graph harmonics.
%
%   XHat      - T-by-R real matrix of graph Fourier
%               coefficients, in single or double precision.
%
%   h         - R-element real spectral weighting vector.
%               Row and column vectors are accepted.
%               All weights must lie within [0,1].
%
% Outputs:
%   XFiltered - T-by-R double-precision matrix of filtered
%               regional time courses.
%
% Notes:
%   - U is assumed to be orthonormal. This property is
%     not explicitly checked to avoid unnecessary
%     computational overhead.
%   - The columns of XHat and the elements of h must
%     follow the ordering of the columns of U.
%   - Reconstruction is performed in double precision,
%     regardless of the numerical precision of the inputs.
%   - Single-precision Fourier coefficients are converted
%     to double precision without recovering information
%     lost during previous cache quantization.
%   - Binary spectral weights implement rectangular
%     spectral filtering.
%   - An all-zero weighting vector produces a zero signal.
%   - An all-one weighting vector reconstructs the signal
%     represented by the supplied Fourier coefficients.
%   - No temporal centering or normalization is performed.
%   - No functional features are computed.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.
%
% See also:
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ComputeSpectralFilter
%   GSPTB_ComputeBandFilter
%   GSPTB_ComputeWeightedFilteredFC



    %% 1. Input validation

    validateattributes(U,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'}, ...
        mfilename,'U');

    % Number of regions and harmonics.
    R = size(U,1);

    validateattributes(XHat,{'single','double'}, ...
        {'2d','nonempty','real','finite','ncols',R}, ...
        mfilename,'XHat');

    validateattributes(h,{'numeric'}, ...
        {'vector','numel',R,'real','finite','>=',0,'<=',1}, ...
        mfilename,'h');



    %% 2. Numerical precision and weight orientation

    % Perform reconstruction in double precision,
    % including when Fourier coefficients originate
    % from a single-precision cache.
    U = double(U);

    XHat = double(XHat);

    % Standardize the spectral weights to a column vector.
    h = double(h(:));



    %% 3. Weighted spectral reconstruction

    % Apply the spectral weights and reconstruct the
    % filtered time courses in regional space.
    XFiltered = (XHat.*h')*U';

    % Ensure that reconstruction produced finite values.
    assert(all(isfinite(XFiltered(:))), ...
        'Nonfinite reconstructed functional values.');
end