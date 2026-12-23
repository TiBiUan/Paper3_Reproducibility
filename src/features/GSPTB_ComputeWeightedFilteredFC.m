function [FC,PSD] = GSPTB_ComputeWeightedFilteredFC( ...
    U,X,FD,h,Threshold)
% GSPTB_ComputeWeightedFilteredFC - Compute functional
% connectivity after weighted graph spectral filtering.
%
% Syntax:
%   [FC,PSD] = GSPTB_ComputeWeightedFilteredFC( ...
%       U,X,FD,h,Threshold)
%
% Description:
%   Computes regional functional connectivity after weighted
%   graph spectral filtering of two functional acquisitions.
%
%   Frames with nonfinite framewise displacement or framewise
%   displacement greater than or equal to Threshold are
%   excluded. The remaining frames are concatenated across
%   runs and projected onto an orthonormal harmonic basis.
%
%   Spectral filtering is performed by multiplying each
%   harmonic time course by its corresponding coefficient,
%   followed by reconstruction in regional space.
%
% Inputs:
%   U         - R x R real orthonormal harmonic matrix.
%               Harmonics are stored in columns.
%
%   X         - Two-element cell array containing functional
%               time courses. Each element is a T x R matrix.
%
%   FD        - T x 2 framewise displacement matrix.
%               Columns correspond to the two functional runs.
%               Nonfinite values are treated as censored frames.
%
%   h         - Vector of R spectral filter coefficients.
%               All coefficients must belong to [0,1].
%
%   Threshold - Positive scalar scrubbing threshold.
%
% Outputs:
%   FC        - R x R Pearson functional connectivity matrix
%               computed from the filtered regional time courses.
%
%   PSD       - R x 1 vector of centered, unfiltered harmonic
%               energies, computed as the sum of squared
%               temporally centered harmonic time courses.
%
% Notes:
%   - U is assumed to be orthonormal. Orthonormality is not
%     explicitly checked to avoid unnecessary computational
%     overhead during repeated filtering operations.
%
%   - At least three frames must remain after scrubbing.
%
%   - Functional values must be finite in retained frames.
%     Nonfinite values in censored frames are permitted.
%
%   - Spectral projection, filtering and reconstruction are
%     performed in double precision.
%
%   - PSD is proportional to harmonic-wise temporal variance,
%     with proportionality factor TClean-1. It is not divided
%     by the number of retained frames, as this common factor
%     cancels during relative spectral power matching.
%
%   - PSD is computed before filtering and is therefore
%     independent of the supplied filter coefficients.
%
%   - Total unfiltered spectral energy must be finite and
%     strictly positive.
%
%   - Regions with temporal standard deviation below eps
%     have their corresponding FC rows and columns set to
%     zero, preserving the original implementation.
%
%   - All-zero spectral filters are permitted and yield an
%     all-zero FC matrix.
%
%   - Unlike the cached implementation used in Layer 6 of
%     Paper 3, harmonic time courses are not converted to
%     single precision before spectral filtering.
%
% Dependencies:
%   MATLAB Statistics and Machine Learning Toolbox (corr).



    %% 1. Input validation

    validateattributes(U,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'}, ...
        mfilename,'U',1);

    R = size(U,1);

    assert(iscell(X) && numel(X) == 2, ...
        'X must be a two-element cell array.');

    validateattributes(FD,{'numeric'}, ...
        {'2d','real','nonempty','ncols',2}, ...
        mfilename,'FD',3);

    validateattributes(h,{'numeric'}, ...
        {'vector','real','finite','numel',R, ...
         '>=',0,'<=',1}, ...
        mfilename,'h',4);

    validateattributes(Threshold,{'numeric'}, ...
        {'scalar','real','finite','positive'}, ...
        mfilename,'Threshold',5);

    h = double(h(:));



    %% 2. Frame censoring and concatenation

    XClean = [];

    for run = 1:2

        validateattributes(X{run},{'single','double'}, ...
            {'2d','real','nrows',size(FD,1),'ncols',R}, ...
            mfilename,sprintf('X{%d}',run));

        Keep = isfinite(FD(:,run)) & ...
            FD(:,run) < Threshold;

        XClean = [XClean; X{run}(Keep,:)];
    end

    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');

    assert(all(isfinite(XClean),'all'), ...
        'Retained functional time courses must be finite.');



    %% 3. Graph Fourier transform

    XHat = double(XClean) * double(U);



    %% 4. Centered spectral energy

    XHatCentered = XHat - mean(XHat,1);

    PSD = sum(XHatCentered.^2,1)';

    TotalPower = sum(PSD);

    assert(all(isfinite(PSD)) && all(PSD >= 0) && ...
        isfinite(TotalPower) && TotalPower > 0, ...
        'Invalid spectral power.');



    %% 5. Weighted spectral reconstruction

    XFiltered = (XHat .* h.') * double(U)';



    %% 6. Functional connectivity

    FC = corr(XFiltered);



    %% 7. Zero-variance handling

    ZeroVar = std(XFiltered,0,1) < eps;

    FC(ZeroVar,:) = 0;
    FC(:,ZeroVar) = 0;
end
