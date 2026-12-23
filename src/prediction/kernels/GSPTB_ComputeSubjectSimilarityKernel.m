function [Ker,IsValid,Reason] = ...
    GSPTB_ComputeSubjectSimilarityKernel(Features,Method)
% GSPTB_ComputeSubjectSimilarityKernel - Compute a
% subject similarity kernel from imaging feature vectors.
%
% Syntax:
%   Ker = GSPTB_ComputeSubjectSimilarityKernel(Features)
%
%   Ker = GSPTB_ComputeSubjectSimilarityKernel( ...
%       Features,Method)
%
%   [Ker,IsValid,Reason] = ...
%       GSPTB_ComputeSubjectSimilarityKernel( ...
%       Features,Method)
%
% Description:
%   Computes pairwise similarities between participant
%   feature profiles using Pearson correlation or
%   cosine similarity.
%
%   The numerical expressions reproduce those used
%   in the historical Paper 3 prediction pipelines.
%
% Inputs:
%   Features - S-by-P real feature matrix, where S
%              is the number of participants and P
%              is the number of imaging features.
%
%              Single- or double-precision values
%              are accepted.
%
%   Method   - Similarity measure:
%
%                  'pearson'
%                  'cosine'
%
%              Case insensitive.
%
%              Default: 'pearson'.
%
% Outputs:
%   Ker      - S-by-S double-precision subject
%              similarity kernel.
%
%              Empty when the supplied feature
%              configuration is invalid.
%
%   IsValid  - Logical scalar indicating whether
%              a valid finite kernel was obtained.
%
%   Reason   - Character vector describing an
%              invalid feature configuration.
%
%              Empty for valid configurations.
%
% Notes:
%   - Participants are represented by rows and
%     imaging features by columns.
%   - Features are converted to double precision
%     before kernel computation.
%   - Pearson correlation centers and normalizes
%     individual participant feature profiles.
%   - Cosine similarity normalizes individual
%     profiles without centering.
%   - Nonfinite feature configurations are rejected
%     without removing participants or features.
%   - Constant Pearson profiles and zero-norm
%     cosine profiles are considered invalid.
%   - No tolerance-based variance or norm threshold
%     is introduced.
%   - No kernel symmetrization, diagonal correction,
%     eigenvalue clipping or additional normalization
%     is performed.
%   - Invalid feature configurations return an empty
%     kernel and a descriptive status. The caller
%     determines how such configurations are handled.
%
% Dependencies:
%   Statistics and Machine Learning Toolbox (corr)
%
% See also:
%   GSPTB_KernelRidgeRegression_MultiTarget,
%   GSPTB_ComputeRegionalFeatures,
%   GSPTB_ComputeJointRegionalFeatures



    %% 1. Input validation


    %% 1.1. Feature matrix

    validateattributes(Features,{'single','double'}, ...
        {'2d','nonempty','real'}, ...
        mfilename,'Features');

    [S,P] = size(Features);

    assert(S >= 2, ...
        'At least two participants are required.');



    %% 1.2. Similarity method

    if nargin < 2

        Method = 'pearson';
    end

    assert(ischar(Method) || ...
        (isstring(Method) && isscalar(Method)), ...
        'Method must be a character vector or scalar string.');

    Method = validatestring(Method, ...
        {'pearson','cosine'},mfilename,'Method');



    %% 2. Initialize outputs

    Ker = [];

    IsValid = false;

    Reason = '';



    %% 3. Feature preparation

    Features = double(Features);

    % Invalid feature configurations are returned
    % to the caller without modifying the data.
    if any(~isfinite(Features(:)))

        Reason = 'Nonfinite feature values.';

        return;
    end



    %% 4. Compute the subject similarity kernel

    switch Method


        %% 4.1. Pearson correlation

        case 'pearson'

            if P < 2

                Reason = ...
                    'Insufficient features for Pearson correlation.';

                return;
            end

            % Identify exactly constant participant
            % feature profiles.
            ConstantProfiles = all( ...
                Features == Features(:,1),2);

            if any(ConstantProfiles)

                Reason = ...
                    'Constant Pearson feature profiles.';

                return;
            end

            % Preserve the historical expression.
            Ker = corr(Features');



        %% 4.2. Cosine similarity

        case 'cosine'

            Norms = sqrt(sum(Features.^2,2));

            if any(~isfinite(Norms))

                Reason = ...
                    'Nonfinite cosine feature norms.';

                return;
            end

            if any(Norms <= 0)

                Reason = ...
                    'Zero-norm cosine feature profiles.';

                return;
            end

            % Preserve the historical normalization
            % and matrix multiplication.
            Features = Features./Norms;

            Ker = Features*Features';
    end



    %% 5. Validate the resulting kernel

    if any(~isfinite(Ker(:)))

        Ker = [];

        Reason = 'Nonfinite subject similarity kernel.';

        return;
    end


    IsValid = true;
end