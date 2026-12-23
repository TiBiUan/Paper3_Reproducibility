function Out = Paper3_EmbedPredictionCurves( ...
    Curves,Metadata,Method)
% Paper3_EmbedPredictionCurves
%
% Syntax
% ------
%   Out = Paper3_EmbedPredictionCurves( ...
%       Curves,Metadata)
%
%   Out = Paper3_EmbedPredictionCurves( ...
%       Curves,Metadata,Method)
%
% Description
% -----------
%   Perform joint-session classical multidimensional
%   scaling of harmonized behavioral prediction curves.
%
%   REST1 and REST2 are embedded jointly as separate
%   observations, independently for low-pass and
%   high-pass filtering.
%
%   Pairwise curve dissimilarities are computed using
%   either mean absolute difference or one minus
%   Spearman rank correlation.
%
%   The function returns the complete dissimilarity
%   matrices, two-dimensional embedding coordinates,
%   cross-session reproducibility measures and
%   embedding quality diagnostics.
%
%   No figures are generated.
%
% Inputs
% ------
%   Curves
%       K-by-C-by-2-by-2 real single- or double-
%       precision array of harmonized prediction
%       curves.
%
%       Dimensions:
%
%           1. Common spectral positions.
%           2. Methodological configurations.
%           3. REST session (REST1, REST2).
%           4. Direction (low-pass, high-pass).
%
%       All curves must have been evaluated on the
%       same spectral grid.
%
%       Joint features, if present, are excluded
%       before dissimilarity computation.
%
%   Metadata
%       Table with one row per configuration.
%
%       Required variables:
%
%           Layer
%               Methodological layer (1 to 7).
%
%           Label
%               Configuration label.
%
%           DirectionType
%               Filtering-direction designation.
%               Rows designated 'Joint' are excluded.
%
%           IsBaseline
%               Logical baseline indicator.
%
%       Additional metadata variables are preserved.
%
%   Method
%       Character vector or string scalar:
%
%           'mad'
%               Mean absolute difference.
%
%           'spearman'
%               One minus Spearman rank correlation.
%
%       Default: 'mad'.
%
% Outputs
% -------
%   Out
%       Structure containing analysis metadata and
%       direction-specific embedding results.
%
%       Out.Method
%           Dissimilarity measure.
%
%       Out.NumConfigurations
%           Number of retained configurations.
%
%       Out.NumObservations
%           Number of jointly embedded observations.
%
%       Out.NumSpectralPositions
%           Number of common spectral positions.
%
%       Out.SessionNames
%           REST1 and REST2.
%
%       Out.DirectionNames
%           Low-pass and high-pass.
%
%       Out.Direction
%           Two-element structure array containing
%           the results for each filtering direction.
%
%       Direction-specific fields:
%
%           Direction
%               Filtering direction.
%
%           OriginalIndices
%               Retained configuration indices in
%               the input array and metadata table.
%
%           Metadata
%               Retained configuration metadata.
%
%           DJoint
%               Joint dissimilarity matrix, with all
%               REST1 configurations followed by all
%               REST2 configurations.
%
%           DSession
%               C-by-C-by-2 within-session
%               dissimilarity matrices.
%
%           DMean
%               Mean within-session dissimilarity
%               matrix.
%
%           DCrossSession
%               C-by-C matrix of REST1-to-REST2
%               dissimilarities.
%
%           XYJoint
%               Joint 2C-by-2 embedding coordinates.
%
%           XYSession
%               C-by-2-by-2 session coordinates.
%
%           XY
%               C-by-2 configuration centroids.
%
%           SessionDisplacement
%               Euclidean distance between matching
%               REST1 and REST2 embedding coordinates.
%
%           CrossSessionMAD
%               Mean absolute difference between
%               matching harmonized prediction curves.
%
%           CrossSessionDissimilarity
%               Dissimilarity between matching REST1
%               and REST2 curves under the selected
%               metric.
%
%           CenteredGram
%               Double-centered squared dissimilarity
%               matrix used for classical MDS.
%
%           EmbeddedDistances
%               Euclidean distances between all
%               observations in the 2D embedding.
%
%           Eigenvalues
%               Complete eigenvalue spectrum in
%               descending order.
%
%           EigenvalueTolerance
%               Numerical eigenvalue threshold.
%
%           PositiveEigenvalueCount
%               Number of eigenvalues above the
%               positive numerical threshold.
%
%           NegativeEigenvalueCount
%               Number of eigenvalues below the
%               negative numerical threshold.
%
%           ZeroEigenvalueCount
%               Number of numerically negligible
%               eigenvalues.
%
%           NegativeEigenvalueFraction
%               Negative eigenvalue mass relative
%               to total absolute non-negligible
%               eigenvalue mass.
%
%           Stress1
%               Normalized raw stress of the
%               two-dimensional embedding.
%
%           PositiveVariance2D
%               Fraction of positive eigenvalue mass
%               captured by the first two dimensions.
%
% Notes
% -----
%   - Curves must already have been harmonized onto
%     common spectral positions.
%
%   - All retained configurations are embedded,
%     including methodologically distinct
%     configurations with identical curves.
%
%   - REST1 and REST2 are embedded together.
%
%   - Low-pass and high-pass embeddings are computed
%     independently and need not share an orientation.
%
%   - All computations use double precision.
%
%   - The historical classical MDS formulation,
%     eigenvalue tolerance and sign convention are
%     preserved.
%
%   - At least two numerically positive eigenvalues
%     are required.
%
%   - Neither supported dissimilarity is guaranteed
%     to be Euclidean.
%
%   - Eigenvector signs are standardized, but
%     rotational ambiguity remains possible for
%     repeated eigenvalues.
%
%   - PositiveVariance2D is an eigenvalue-mass
%     diagnostic, not conventional PCA explained
%     variance.
%
%   - The embedding is descriptive and does not
%     constitute a statistical test of clustering.
%
% Dependencies
% ------------
%   GSPTB_ComputeCurveDissimilarity
%
%   MATLAB built-in functions.
%
% See also
% --------
%   Paper3_ConsolidatePredictionCurves
%   GSPTB_ComputeCurveDissimilarity
%   eig
%   cmdscale



    %% 1. Input validation and defaults

    if nargin < 3 || isempty(Method)

        Method = 'mad';
    end

    assert((ischar(Method) && isrow(Method)) || ...
        (isstring(Method) && isscalar(Method)), ...
        'Method must be a character vector or string scalar.');

    Method = lower(string(Method));

    assert(~ismissing(Method) && ...
        ismember(Method,["mad","spearman"]), ...
        'Unsupported curve dissimilarity method.');


    %% 1.1. Prediction curves

    validateattributes(Curves,{'single','double'}, ...
        {'real','nonempty','nonsparse'});

    assert(ndims(Curves) == 4 && ...
        size(Curves,3) == 2 && ...
        size(Curves,4) == 2, ...
        ['Curves must have dimensions ', ...
        'K-by-C-by-2-by-2.']);

    NumSpectralPositions = size(Curves,1);

    NumInputConfigurations = size(Curves,2);

    assert(NumSpectralPositions >= 2, ...
        'At least two spectral positions are required.');


    %% 1.2. Configuration metadata

    assert(istable(Metadata), ...
        'Metadata must be a table.');

    assert(height(Metadata) == NumInputConfigurations, ...
        'Metadata and curve dimensions do not agree.');

    RequiredVariables = { ...
        'Layer', ...
        'Label', ...
        'DirectionType', ...
        'IsBaseline'};

    assert(all(ismember( ...
        RequiredVariables, ...
        Metadata.Properties.VariableNames)), ...
        'Required configuration metadata are missing.');

    validateattributes(Metadata.Layer,{'numeric'}, ...
        {'real','finite','integer','column', ...
        '>=',1,'<=',7});

    assert(islogical(Metadata.IsBaseline) && ...
        iscolumn(Metadata.IsBaseline), ...
        'IsBaseline must be a logical column vector.');

    Labels = string(Metadata.Label);

    assert(iscolumn(Labels) && ...
        numel(Labels) == NumInputConfigurations, ...
        'Label must contain one value per configuration.');

    assert(all(~ismissing(Labels)) && ...
        all(strlength(strtrim(Labels)) > 0), ...
        'Configuration labels must be nonempty.');

    DirectionType = string(Metadata.DirectionType);

    assert(iscolumn(DirectionType) && ...
        numel(DirectionType) == NumInputConfigurations, ...
        'Invalid DirectionType dimensions.');

    assert(all(~ismissing(DirectionType)) && ...
        all(strlength(strtrim(DirectionType)) > 0), ...
        'DirectionType values must be nonempty.');



    %% 2. Select direction-specific configurations

    IsJoint = strcmpi(DirectionType,"Joint");

    OriginalIndices = find(~IsJoint);

    NumConfigurations = numel(OriginalIndices);

    assert(NumConfigurations >= 2, ...
        'At least two configurations are required.');

    RetainedMetadata = Metadata(OriginalIndices,:);

    Curves = double(Curves(:,OriginalIndices,:,:));

    assert(all(isfinite(Curves(:))), ...
        'Retained prediction curves must be finite.');

    NumObservations = 2*NumConfigurations;

    SessionNames = {'REST1','REST2'};

    DirectionNames = {'Low-pass','High-pass'};

    REST1Indices = 1:NumConfigurations;

    REST2Indices = NumConfigurations+1:NumObservations;



    %% 3. Initialize analysis output

    Out = struct();

    Out.FormatVersion = 1;

    Out.Method = char(Method);

    Out.NumSpectralPositions = NumSpectralPositions;

    Out.NumInputConfigurations = NumInputConfigurations;

    Out.NumConfigurations = NumConfigurations;

    Out.NumObservations = NumObservations;

    Out.NumSessions = 2;

    Out.NumDirections = 2;

    Out.NumEmbeddingDimensions = 2;

    Out.SessionNames = SessionNames;

    Out.DirectionNames = DirectionNames;

    Out.OriginalIndices = OriginalIndices;

    Out.ExcludedIndices = find(IsJoint);

    Out.Metadata = RetainedMetadata;

    Out.Direction = repmat(struct(),2,1);



    %% 4. Direction-specific joint-session embeddings

    for d = 1:2


        %% 4.1. Stack session-specific prediction curves

        X = Curves(:,:,:,d);

        Y = reshape( ...
            X,NumSpectralPositions,NumObservations);


        %% 4.2. Compute pairwise dissimilarities

        DJoint = GSPTB_ComputeCurveDissimilarity( ...
            Y,Method);

        DSession = cat(3, ...
            DJoint(REST1Indices,REST1Indices), ...
            DJoint(REST2Indices,REST2Indices));

        DMean = mean(DSession,3);

        DCrossSession = DJoint( ...
            REST1Indices,REST2Indices);


        %% 4.3. Double-center squared dissimilarities

        N = NumObservations;

        J = eye(N)-ones(N)/N;

        B = -0.5*J*(DJoint.^2)*J;

        B = (B+B')/2;

        assert(all(isfinite(B(:))), ...
            'Nonfinite centered dissimilarity matrix.');


        %% 4.4. Eigendecomposition

        [V,E] = eig(B);

        [Eigenvalues,Order] = sort( ...
            diag(E),'descend');

        V = V(:,Order);

        assert(all(isfinite(Eigenvalues)), ...
            'Nonfinite MDS eigenvalues.');

        % Preserve the historical eigenvalue tolerance.

        EigenvalueTolerance = ...
            max(1,max(abs(Eigenvalues)))*1e-10;

        Positive = Eigenvalues > EigenvalueTolerance;

        Negative = Eigenvalues < -EigenvalueTolerance;

        NumericallyZero = ~(Positive | Negative);

        NumPositive = nnz(Positive);

        NumNegative = nnz(Negative);

        NumZero = nnz(NumericallyZero);

        assert(NumPositive >= 2, ...
            ['Fewer than two positive MDS ', ...
            'dimensions for %s filtering.'], ...
            DirectionNames{d});


        %% 4.5. Construct the two-dimensional embedding

        XYJoint = V(:,1:2).* ...
            sqrt(Eigenvalues(1:2)).';

        % Standardize eigenvector signs using the
        % historical largest-coordinate convention.

        for ax = 1:2

            [~,Index] = max(abs(XYJoint(:,ax)));

            if XYJoint(Index,ax) < 0

                XYJoint(:,ax) = -XYJoint(:,ax);
            end
        end

        XYSession = cat(3, ...
            XYJoint(REST1Indices,:), ...
            XYJoint(REST2Indices,:));

        XY = mean(XYSession,3);


        %% 4.6. Reconstruct embedded distances

        SquaredNorms = sum(XYJoint.^2,2);

        EmbeddedDistances = sqrt(max(0, ...
            SquaredNorms+SquaredNorms'- ...
            2*(XYJoint*XYJoint')));

        % Enforce exact zero self-distances.

        EmbeddedDistances(1:N+1:end) = 0;

        assert(all(isfinite(EmbeddedDistances(:))), ...
            'Nonfinite reconstructed embedding distances.');


        %% 4.7. Compute embedding quality diagnostics

        UpperMask = triu(true(N),1);

        DistanceResiduals = ...
            DJoint(UpperMask)- ...
            EmbeddedDistances(UpperMask);

        StressNumerator = sum(DistanceResiduals.^2);

        StressDenominator = max( ...
            eps,sum(DJoint(UpperMask).^2));

        Stress1 = sqrt( ...
            StressNumerator/StressDenominator);

        PositiveMass = sum(Eigenvalues(Positive));

        NegativeMass = sum(abs(Eigenvalues(Negative)));

        PositiveVariance2D = ...
            sum(Eigenvalues(1:2))/PositiveMass;

        NegativeEigenvalueFraction = ...
            NegativeMass/(PositiveMass+NegativeMass);

        assert(all(isfinite([ ...
            Stress1, ...
            PositiveVariance2D, ...
            NegativeEigenvalueFraction])), ...
            'Nonfinite embedding diagnostics.');


        %% 4.8. Compute cross-session reproducibility

        SessionDisplacement = sqrt(sum( ...
            (XYSession(:,:,1)-XYSession(:,:,2)).^2,2));

        CrossSessionMAD = mean(abs( ...
            X(:,:,1)-X(:,:,2)),1)';

        CrossSessionDissimilarity = ...
            diag(DCrossSession);


        %% 4.9. Store direction-specific results

        Out.Direction(d).Direction = ...
            DirectionNames{d};

        Out.Direction(d).OriginalIndices = ...
            OriginalIndices;

        Out.Direction(d).Metadata = ...
            RetainedMetadata;

        Out.Direction(d).DJoint = ...
            DJoint;

        Out.Direction(d).DSession = ...
            DSession;

        Out.Direction(d).DMean = ...
            DMean;

        Out.Direction(d).DCrossSession = ...
            DCrossSession;

        Out.Direction(d).XYJoint = ...
            XYJoint;

        Out.Direction(d).XYSession = ...
            XYSession;

        Out.Direction(d).XY = ...
            XY;

        Out.Direction(d).SessionDisplacement = ...
            SessionDisplacement;

        Out.Direction(d).CrossSessionMAD = ...
            CrossSessionMAD;

        Out.Direction(d).CrossSessionDissimilarity = ...
            CrossSessionDissimilarity;

        Out.Direction(d).CenteredGram = ...
            B;

        Out.Direction(d).EmbeddedDistances = ...
            EmbeddedDistances;

        Out.Direction(d).Eigenvalues = ...
            Eigenvalues;

        Out.Direction(d).EigenvalueTolerance = ...
            EigenvalueTolerance;

        Out.Direction(d).PositiveEigenvalueCount = ...
            NumPositive;

        Out.Direction(d).NegativeEigenvalueCount = ...
            NumNegative;

        Out.Direction(d).ZeroEigenvalueCount = ...
            NumZero;

        Out.Direction(d).NegativeEigenvalueFraction = ...
            NegativeEigenvalueFraction;

        Out.Direction(d).Stress1 = ...
            Stress1;

        Out.Direction(d).PositiveVariance2D = ...
            PositiveVariance2D;
    end
end