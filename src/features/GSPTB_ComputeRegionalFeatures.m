function [F,C,RegionalVariance,RegionalEnergy] = ...
    GSPTB_ComputeRegionalFeatures(X,FeatureNames)
% GSPTB_ComputeRegionalFeatures - Compute regional and
% interregional features from functional time courses.
%
% Syntax:
%   [F,C,RegionalVariance,RegionalEnergy] = ...
%       GSPTB_ComputeRegionalFeatures(X)
%
%   [F,C,RegionalVariance,RegionalEnergy] = ...
%       GSPTB_ComputeRegionalFeatures(X,FeatureNames)
%
% Description:
%   Computes functional connectivity, covariance,
%   regional variance and regional uncentered energy
%   from regional functional time courses.
%
%   Functional connectivity is defined as the Pearson
%   correlation between regional time courses.
%
%   Covariance is computed after temporal centering,
%   using sample normalization by T-1.
%
%   Regional variance corresponds to the diagonal of
%   the covariance matrix.
%
%   Regional energy corresponds to the temporal mean
%   of the squared regional signal, without temporal
%   centering.
%
%   Regions with temporal standard deviation strictly
%   below double-precision machine epsilon are treated
%   as zero-variance regions. Their corresponding rows
%   and columns in the functional connectivity and
%   covariance matrices are set to zero, together with
%   their regional variance.
%
% Inputs:
%   X            - T-by-R real matrix of regional
%                  functional time courses, in single
%                  or double precision.
%                  At least three time points are required.
%                  All values must be finite.
%
%   FeatureNames - Optional cell vector of character
%                  vectors or string vector specifying
%                  the features to compute.
%
%                  Supported feature names:
%                    'fc'
%                    'covariance'
%                    'variance'
%                    'energy'
%
%                  Feature names are case-insensitive.
%                  Repeated feature names are permitted.
%
%                  Default:
%                    {'fc','covariance','variance','energy'}
%
% Outputs:
%   F                - R-by-R double-precision functional
%                      connectivity matrix.
%
%   C                - R-by-R double-precision covariance
%                      matrix.
%
%   RegionalVariance - 1-by-R double-precision vector of
%                      regional sample variances.
%
%   RegionalEnergy   - 1-by-R double-precision vector of
%                      regional uncentered energies.
%
%   Unrequested features are returned as empty arrays.
%
% Notes:
%   - All feature computations are performed in double
%     precision, regardless of the input precision.
%   - No frame censoring or spectral filtering is performed.
%   - The zero-variance threshold is absolute rather than
%     relative to the magnitude of the regional signal.
%   - Zero-variance correction also applies to the diagonal
%     of the functional connectivity matrix.
%   - Regional energy is not subject to zero-variance
%     correction. Constant nonzero signals therefore have
%     zero variance but nonzero energy.
%   - When covariance and variance are both requested,
%     regional variance is extracted from the corrected
%     covariance matrix.
%   - When variance alone is requested, it is computed
%     directly without constructing the covariance matrix.
%   - No feature vectorization, diagonal exclusion or
%     conversion to single precision is performed.
%
% Dependencies:
%   Statistics and Machine Learning Toolbox (corr).
%
% See also:
%   GSPTB_ComputeFilteredFC
%   GSPTB_ComputeWeightedFilteredFC
%   GSPTB_ReconstructFilteredSignal



    %% 1. Input validation

    validateattributes(X,{'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'X');

    assert(size(X,1) >= 3, ...
        'At least three time points are required.');

    % Define the supported feature representations.
    SupportedFeatures = {'fc','covariance','variance','energy'};

    % Compute all supported features by default.
    if nargin < 2

        FeatureNames = SupportedFeatures;
    end

    % Validate the requested feature names.
    assert((iscellstr(FeatureNames) || isstring(FeatureNames)) ...
        && isvector(FeatureNames) && ~isempty(FeatureNames), ...
        'FeatureNames must be a nonempty vector of feature names.');

    % Standardize feature names to lowercase character vectors.
    FeatureNames = cellstr(lower(string(FeatureNames)));

    assert(all(ismember(FeatureNames,SupportedFeatures)), ...
        'Unsupported feature name.');



    %% 2. Initialization

    % Perform all feature computations in double precision.
    X = double(X);

    % Determine which feature representations are requested.
    ComputeFC = any(strcmp(FeatureNames,'fc'));

    ComputeCovariance = any(strcmp(FeatureNames,'covariance'));

    ComputeVariance = any(strcmp(FeatureNames,'variance'));

    ComputeEnergy = any(strcmp(FeatureNames,'energy'));

    % Initialize unrequested outputs as empty arrays.
    F = [];

    C = [];

    RegionalVariance = [];

    RegionalEnergy = [];



    %% 3. Identification of zero-variance regions

    % Zero-variance correction is required for correlation,
    % covariance and variance, but not for uncentered energy.
    if ComputeFC || ComputeCovariance || ComputeVariance

        ZeroVar = std(X,0,1) < eps;
    end



    %% 4. Functional connectivity

    if ComputeFC

        % Compute Pearson correlation between regional
        % functional time courses.
        F = corr(X);

        % Set all entries involving zero-variance regions
        % to zero, including the corresponding diagonal.
        F(ZeroVar,:) = 0;
        F(:,ZeroVar) = 0;

        assert(all(isfinite(F(:))), ...
            'Nonfinite functional connectivity values.');
    end



    %% 5. Covariance

    if ComputeCovariance

        % Compute temporally centered sample covariance.
        C = cov(X);

        % Apply the same zero-variance convention as for
        % functional connectivity.
        C(ZeroVar,:) = 0;
        C(:,ZeroVar) = 0;

        assert(all(isfinite(C(:))), ...
            'Nonfinite covariance values.');
    end



    %% 6. Regional variance

    if ComputeVariance

        if ComputeCovariance

            % Extract regional variance from the corrected
            % covariance matrix, as in the original pipeline.
            RegionalVariance = diag(C)';

        else

            % Avoid constructing a covariance matrix when
            % only regional variance is requested.
            RegionalVariance = var(X,0,1);

            % Preserve the covariance zero-variance convention.
            RegionalVariance(ZeroVar) = 0;
        end

        assert(all(isfinite(RegionalVariance)), ...
            'Nonfinite regional variance values.');
    end



    %% 7. Regional uncentered energy

    if ComputeEnergy

        % Compute mean squared amplitude without removing
        % the temporal mean or correcting zero-variance regions.
        RegionalEnergy = mean(X.^2,1);

        assert(all(isfinite(RegionalEnergy)), ...
            'Nonfinite regional energy values.');
    end
end