function Stats = Paper3_ComputeContrastStatistics( ...
    Contrasts,Info,Alpha)
% Paper3_ComputeContrastStatistics
%
% Evaluate a complete family of paired statistical
% contrasts and apply Holm multiplicity correction.
%
% SYNTAX
%
%   Stats = Paper3_ComputeContrastStatistics( ...
%       Contrasts,Info)
%
%   Stats = Paper3_ComputeContrastStatistics( ...
%       Contrasts,Info,Alpha)
%
% DESCRIPTION
%
%   Evaluates explicitly defined comparisons of
%   predictive performance curves using normalized
%   area under the curve and corrected resampled
%   t-tests.
%
%   All supplied contrasts constitute one complete
%   multiple-comparison correction family.
%
%   Holm correction is applied jointly across
%   the unadjusted probabilities of all contrasts.
%
% INPUTS
%
%   Contrasts
%       Nonempty structure vector containing one
%       element per statistical hypothesis.
%
%       Required fields:
%
%       Name
%           Unique hypothesis identifier.
%
%       Comparison
%           Scientific comparison identifier,
%           shared across acquisition sessions.
%
%       Session
%           Acquisition session name:
%           'REST1' or 'REST2'.
%
%       Direction
%           Filtering direction:
%           'low', 'high', or 'joint'.
%
%       X
%           Strictly increasing spectral
%           integration coordinates.
%
%       A
%           Reference performance curves.
%
%           Dimensions: K x M.
%
%       B
%           Alternative performance curves.
%
%           Dimensions: K x M.
%
%       K denotes the number of integration
%       coordinates, and M denotes the number
%       of outer prediction partitions.
%
%   Info
%       Statistical input metadata returned by
%       Paper3_ValidateStatisticalInputs.
%
%       Contains the realized training and test
%       sample sizes and resampling correction.
%
%   Alpha
%       Statistical significance threshold.
%
%       Default: 0.05.
%
% OUTPUTS
%
%   Stats
%       Scalar structure containing:
%
%       NumContrasts
%           Number of statistical hypotheses.
%
%       NumSplits
%           Number of outer prediction partitions.
%
%       NumTrain
%           Realized training sample sizes.
%
%       NumTest
%           Realized test sample sizes.
%
%       Correction
%           Realized resampling correction.
%
%       Alpha
%           Statistical significance threshold.
%
%       CorrectionMethod
%           Multiple-comparison correction method.
%
%       P
%           Unadjusted two-sided probabilities.
%
%       PHolm
%           Holm-adjusted probabilities.
%
%       Significant
%           Logical significance decisions.
%
%       Results
%           Structure vector containing individual
%           contrast identifiers, spectral metadata,
%           complete curve comparison statistics,
%           adjusted probabilities, and decisions.
%
% NOTES
%
%   - One function call corresponds to one complete
%     multiple-comparison correction family.
%
%   - All supplied hypotheses contribute to Holm
%     correction, irrespective of effect magnitude
%     or cross-session reproducibility.
%
%   - Paired differences are alternative minus
%     reference.
%
%   - The precision of the supplied performance
%     curves is preserved during AUC computation
%     by GSPTB_CompareCurves.
%
%   - No spectral interpolation, automatic interval
%     selection, or missing-value exclusion is
%     performed.
%
%   - Every contrast must use the same ordered
%     outer prediction partitions.
%
%   - The caller is responsible for constructing
%     contrasts from compatible prediction archives
%     and for defining the scientific hypothesis
%     family.
%
%   - Cross-session reproducibility and minimum
%     effect magnitude criteria are applied
%     separately, after Holm correction.
%
% DEPENDENCIES
%
%   GSPTB_CompareCurves
%   GSPTB_HolmCorrection
%
% SEE ALSO
%
%   Paper3_ValidateStatisticalInputs,
%   Paper3_ComputeCrossSessionFindings,
%   GSPTB_CorrectedResampledTTest.



    %% 1. Input initialization
    
    narginchk(2,3);
    
    if nargin < 3 || isempty(Alpha)
    
        Alpha = 0.05;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});
    
    Alpha = double(Alpha);
    
    
    
    %% 2. Validate contrast definitions
    
    assert(isstruct(Contrasts) && ...
        isvector(Contrasts) && ...
        ~isempty(Contrasts), ...
        'Contrasts must be a nonempty structure vector.');
    
    Contrasts = Contrasts(:);
    
    RequiredFields = { ...
        'Name','Comparison','Session', ...
        'Direction','X','A','B'};
    
    RequireFields(Contrasts, ...
        RequiredFields,'Contrasts');
    
    NumContrasts = numel(Contrasts);
    
    Names = cell(NumContrasts,1);
    
    
    
    %% 3. Validate statistical input metadata
    
    assert(isstruct(Info) && isscalar(Info), ...
        'Info must be a scalar structure.');
    
    RequiredFields = { ...
        'NumSplits','NumTrain','NumTest', ...
        'Correction','SessionNames','DirectionNames'};
    
    RequireFields(Info,RequiredFields,'Info');
    
    validateattributes(Info.NumSplits, ...
        {'numeric'}, ...
        {'real','finite','integer','scalar','>=',2});
    
    NumSplits = double(Info.NumSplits);
    
    validateattributes(Info.NumTrain, ...
        {'numeric'}, ...
        {'real','finite','integer', ...
         'positive','vector','nonempty'});
    
    validateattributes(Info.NumTest, ...
        {'numeric'}, ...
        {'real','finite','integer', ...
         'positive','vector','nonempty'});
    
    NumTrain = double(Info.NumTrain(:));
    
    NumTest = double(Info.NumTest(:));
    
    assert(numel(NumTrain) == NumSplits && ...
        numel(NumTest) == NumSplits, ...
        'Partition sizes must match the number of splits.');
    
    validateattributes(Info.Correction, ...
        {'numeric'}, ...
        {'real','finite','scalar','positive'});
    
    ExpectedCorrection = ...
        1/NumSplits + mean(NumTest./NumTrain);
    
    assert(isfinite(ExpectedCorrection), ...
        'Invalid realized resampling correction.');
    
    Tolerance = 1e-12*max(1,ExpectedCorrection);
    
    assert(abs(double(Info.Correction)- ...
        ExpectedCorrection) <= Tolerance, ...
        'Inconsistent statistical resampling correction.');
    
    assert(iscellstr(Info.SessionNames) && ...
        isequal(Info.SessionNames(:)', ...
            {'REST1','REST2'}), ...
        'Unexpected acquisition session definitions.');
    
    assert(iscellstr(Info.DirectionNames) && ...
        isequal(Info.DirectionNames(:)', ...
            {'low','high'}), ...
        'Unexpected filtering direction definitions.');
    
    AllowedSessions = Info.SessionNames(:)';
    
    AllowedDirections = ...
        [Info.DirectionNames(:)',{'joint'}];
    
    
    
    %% 4. Validate hypothesis identifiers
    
    for c = 1:NumContrasts
    
    
        %% 4.1. Contrast metadata
    
        Contrast = Contrasts(c);
    
        ValidateLabel(Contrast.Name,'Name');
    
        ValidateLabel(Contrast.Comparison,'Comparison');
    
        ValidateLabel(Contrast.Session,'Session');
    
        ValidateLabel(Contrast.Direction,'Direction');
    
        assert(ismember(Contrast.Session, ...
            AllowedSessions), ...
            'Invalid session for contrast %s.', ...
            Contrast.Name);
    
        assert(ismember(Contrast.Direction, ...
            AllowedDirections), ...
            'Invalid direction for contrast %s.', ...
            Contrast.Name);
    
        Names{c} = Contrast.Name;
    
    
        %% 4.2. Number of paired observations
    
        assert(size(Contrast.A,2) == NumSplits && ...
            size(Contrast.B,2) == NumSplits, ...
            'Incorrect number of splits for contrast %s.', ...
            Contrast.Name);
    end
    
    assert(numel(unique(Names)) == NumContrasts, ...
        'Contrast names must be unique.');
    
    
    
    %% 5. Initialize statistical results
    
    Template = struct();
    
    Template.Name = '';
    
    Template.Comparison = '';
    
    Template.Session = '';
    
    Template.Direction = '';
    
    Template.NumCutoffs = [];
    
    Template.X = [];
    
    Template.IntegrationBounds = [];
    
    Template.IntegrationRange = [];
    
    Template.PrecisionA = '';
    
    Template.PrecisionB = '';
    
    Template.Statistics = [];
    
    Template.P = NaN;
    
    Template.PHolm = NaN;
    
    Template.Significant = false;
    
    Results = repmat(Template,NumContrasts,1);
    
    P = nan(NumContrasts,1);
    
    
    
    %% 6. Evaluate statistical contrasts
    
    for c = 1:NumContrasts
    
    
        %% 6.1. Extract contrast definition
    
        Contrast = Contrasts(c);
    
    
        %% 6.2. Compute paired curve statistics
    
        ComparisonStats = GSPTB_CompareCurves( ...
            Contrast.X, ...
            Contrast.A, ...
            Contrast.B, ...
            NumTrain,NumTest,Alpha);
    
    
        %% 6.3. Verify statistical consistency
    
        validateattributes(ComparisonStats.P, ...
            {'single','double'}, ...
            {'real','finite','scalar','>=',0,'<=',1});
    
        assert(abs(ComparisonStats.Correction- ...
            ExpectedCorrection) <= Tolerance, ...
            'Incorrect resampling correction for %s.', ...
            Contrast.Name);
    
    
        %% 6.4. Store contrast identifiers
    
        Results(c).Name = Contrast.Name;
    
        Results(c).Comparison = Contrast.Comparison;
    
        Results(c).Session = Contrast.Session;
    
        Results(c).Direction = Contrast.Direction;
    
    
        %% 6.5. Store spectral metadata
    
        X = double(Contrast.X(:));
    
        Results(c).NumCutoffs = numel(X);
    
        Results(c).X = X;
    
        Results(c).IntegrationBounds = ...
            [X(1),X(end)];
    
        Results(c).IntegrationRange = ...
            X(end)-X(1);
    
        Results(c).PrecisionA = class(Contrast.A);
    
        Results(c).PrecisionB = class(Contrast.B);
    
    
        %% 6.6. Store statistical results
    
        Results(c).Statistics = ComparisonStats;
    
        P(c) = double(ComparisonStats.P);
    
        Results(c).P = P(c);
    end
    
    
    
    %% 7. Multiple-comparison correction
    
    PHolm = GSPTB_HolmCorrection(P);
    
    Significant = PHolm < Alpha;
    
    for c = 1:NumContrasts
    
        Results(c).PHolm = PHolm(c);
    
        Results(c).Significant = Significant(c);
    end
    
    
    
    %% 8. Assemble statistical family
    
    Stats = struct();
    
    Stats.NumContrasts = NumContrasts;
    
    Stats.NumSplits = NumSplits;
    
    Stats.NumTrain = NumTrain;
    
    Stats.NumTest = NumTest;
    
    Stats.Correction = ExpectedCorrection;
    
    Stats.Alpha = Alpha;
    
    Stats.CorrectionMethod = 'Holm'; 
    
    Stats.P = P;
    
    Stats.PHolm = PHolm;
    
    Stats.Significant = Significant;
    
    Stats.Results = Results;
end



%% Local functions

function RequireFields(Input,Fields,Description)
% Verify the presence of required structure fields.

    for f = 1:numel(Fields)

        assert(isfield(Input,Fields{f}), ...
            'Missing field: %s.%s.', ...
            Description,Fields{f});
    end
end



function ValidateLabel(Input,Description)
% Validate a nonempty character-vector identifier.

    assert(ischar(Input) && ...
        isrow(Input) && ...
        ~isempty(strtrim(Input)), ...
        '%s must be a nonempty character vector.', ...
        Description);
end