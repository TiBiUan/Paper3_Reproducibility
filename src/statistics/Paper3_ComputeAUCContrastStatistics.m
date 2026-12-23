function Stats = Paper3_ComputeAUCContrastStatistics( ...
    Contrasts,Info,Alpha)
% Paper3_ComputeAUCContrastStatistics
%
% Compute paired statistical contrasts from
% previously integrated normalized AUC values.
%
% SYNTAX
%
%   Stats = Paper3_ComputeAUCContrastStatistics( ...
%       Contrasts,Info)
%
%   Stats = Paper3_ComputeAUCContrastStatistics( ...
%       Contrasts,Info,Alpha)
%
% DESCRIPTION
%
%   Computes corrected resampled t-tests for a
%   family of paired normalized AUC contrasts,
%   followed by Holm multiple-comparison correction.
%
%   Unlike Paper3_ComputeContrastStatistics,
%   this function operates directly on integrated
%   AUC values rather than prediction curves.
%
%   This preserves the historical computational
%   order when contrasts involve aggregating
%   normalized AUC values across methodological
%   configurations.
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
%           Scientific comparison identifier.
%
%       Session
%           'REST1' or 'REST2'.
%
%       Direction
%           'low', 'high' or 'joint'.
%
%       X
%           Strictly increasing spectral support
%           used to obtain the integrated values.
%
%       A
%           Reference AUC vector containing one
%           value per outer prediction partition.
%
%       B
%           Comparison AUC vector containing one
%           value per outer prediction partition.
%
%   Info
%       Scalar structure containing prediction
%       partition and resampling information.
%
%       Required fields:
%
%           NumSplits
%           NumTrain
%           NumTest
%           Correction
%           SessionNames
%           DirectionNames
%
%       Typically obtained using
%       Paper3_ValidateStatisticalInputs.
%
%   Alpha
%       Significance level for confidence intervals
%       and Holm-adjusted significance decisions.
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
%           Training sample sizes.
%
%       NumTest
%           Testing sample sizes.
%
%       Correction
%           Realized resampling correction factor.
%
%       Alpha
%           Statistical significance level.
%
%       CorrectionMethod
%           Multiple-comparison correction method.
%
%       P
%           Unadjusted two-sided p-values.
%
%       PHolm
%           Holm-adjusted p-values.
%
%       Significant
%           Logical significance decisions based
%           on PHolm < Alpha.
%
%       Results
%           Structure vector containing individual
%           contrast metadata, integrated values,
%           paired differences and statistical
%           results.
%
% NOTES
%
%   - The effect direction is always B minus A.
%
%   - Input AUC vectors must follow the same
%     outer partition ordering.
%
%   - No spectral integration is performed.
%
%   - The spectral support is retained to enable
%     cross-session compatibility checks.
%
%   - A and B need not represent individual
%     prediction configurations. They may contain
%     marginal averages or derived AUC quantities.
%
%   - Signed AUC values are permitted.
%
%   - No hypotheses are excluded before Holm
%     correction.
%
%   - Confidence intervals are unadjusted.
%
%   - Cross-session replication and effect
%     magnitude criteria are evaluated separately.
%
%   - Archive pairing must be established before
%     constructing the input contrasts.
%
% DEPENDENCIES
%
%   GSPTB_ComputeResamplingCorrection
%   GSPTB_CorrectedResampledTTest
%   GSPTB_HolmCorrection
%
% SEE ALSO
%
%   Paper3_ComputeContrastStatistics,
%   Paper3_ValidateStatisticalInputs,
%   Paper3_ComputeCrossSessionFindings,
%   GSPTB_ComputeNormalizedAUC.



    %% 1. Validate top-level inputs
    
    narginchk(2,3);
    
    if nargin < 3 || isempty(Alpha)
    
        Alpha = 0.05;
    end
    
    validateattributes(Alpha,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1}, ...
        mfilename,'Alpha');
    
    Alpha = double(Alpha);
    
    assert(isstruct(Contrasts) && ...
        isvector(Contrasts) && ~isempty(Contrasts), ...
        'Contrasts must be a nonempty structure vector.');
    
    assert(isstruct(Info) && isscalar(Info), ...
        'Info must be a scalar structure.');
    
    Contrasts = Contrasts(:);
    
    NumContrasts = numel(Contrasts);
    
    
    
    %% 2. Validate required structure fields
    
    RequiredContrastFields = { ...
        'Name', ...
        'Comparison', ...
        'Session', ...
        'Direction', ...
        'X', ...
        'A', ...
        'B'};
    
    for f = 1:numel(RequiredContrastFields)
    
        Name = RequiredContrastFields{f};
    
        assert(isfield(Contrasts,Name), ...
            'Missing contrast field: %s.',Name);
    end
    
    RequiredInfoFields = { ...
        'NumSplits', ...
        'NumTrain', ...
        'NumTest', ...
        'Correction', ...
        'SessionNames', ...
        'DirectionNames'};
    
    for f = 1:numel(RequiredInfoFields)
    
        Name = RequiredInfoFields{f};
    
        assert(isfield(Info,Name), ...
            'Missing Info field: %s.',Name);
    end
    
    
    
    %% 3. Validate prediction partition information
    
    
    %% 3.1. Number of outer partitions
    
    validateattributes(Info.NumSplits,{'numeric'}, ...
        {'real','finite','scalar','integer','>=',2}, ...
        mfilename,'Info.NumSplits');
    
    NumSplits = double(Info.NumSplits);
    
    
    %% 3.2. Training and testing sample sizes
    
    validateattributes(Info.NumTrain,{'numeric'}, ...
        {'real','finite','vector','integer','positive'}, ...
        mfilename,'Info.NumTrain');
    
    validateattributes(Info.NumTest,{'numeric'}, ...
        {'real','finite','vector','integer','positive'}, ...
        mfilename,'Info.NumTest');
    
    NumTrain = double(Info.NumTrain(:));
    
    NumTest = double(Info.NumTest(:));
    
    assert(numel(NumTrain) == NumSplits, ...
        'Incorrect number of training sample sizes.');
    
    assert(numel(NumTest) == NumSplits, ...
        'Incorrect number of testing sample sizes.');
    
    
    %% 3.3. Realized resampling correction
    
    validateattributes(Info.Correction,{'numeric'}, ...
        {'real','finite','scalar','positive'}, ...
        mfilename,'Info.Correction');
    
    Correction = GSPTB_ComputeResamplingCorrection( ...
        NumTrain,NumTest);
    
    CorrectionTolerance = ...
        1e-12*max(1,abs(Correction));
    
    assert(abs(double(Info.Correction)-Correction) ...
        <= CorrectionTolerance, ...
        'Inconsistent resampling correction factor.');
    
    
    %% 3.4. Session and direction conventions
    
    assert(isequal(Info.SessionNames(:)', ...
        {'REST1','REST2'}), ...
        'Incorrect session definitions.');
    
    assert(isequal(Info.DirectionNames(:)', ...
        {'low','high'}), ...
        'Incorrect direction definitions.');
    
    AllowedSessions = {'REST1','REST2'};
    
    AllowedDirections = {'low','high','joint'};
    
    
    
    %% 4. Validate contrast metadata
    
    ContrastNames = cell(NumContrasts,1);
    
    for h = 1:NumContrasts
    
        Current = Contrasts(h);
    
    
        %% 4.1. Hypothesis and comparison identifiers
    
        ValidateText(Current.Name,'Name',h);
    
        ValidateText(Current.Comparison,'Comparison',h);
    
        ContrastNames{h} = Current.Name;
    
    
        %% 4.2. Session and direction identifiers
    
        ValidateText(Current.Session,'Session',h);
    
        ValidateText(Current.Direction,'Direction',h);
    
        assert(ismember(Current.Session,AllowedSessions), ...
            'Invalid session in contrast %d.',h);
    
        assert(ismember(Current.Direction, ...
            AllowedDirections), ...
            'Invalid direction in contrast %d.',h);
    end
    
    assert(numel(unique(ContrastNames)) == NumContrasts, ...
        'Contrast names must be unique.');
    
    
    
    %% 5. Initialize statistical outputs
    
    P = nan(NumContrasts,1);
    
    Template = struct( ...
        'Name','', ...
        'Comparison','', ...
        'Session','', ...
        'Direction','', ...
        'NumCutoffs',[], ...
        'X',[], ...
        'IntegrationBounds',[], ...
        'IntegrationRange',[], ...
        'PrecisionA','', ...
        'PrecisionB','', ...
        'AUCA',[], ...
        'AUCB',[], ...
        'Difference',[], ...
        'Statistics',[], ...
        'P',[], ...
        'PHolm',[], ...
        'Significant',false);
    
    Results = repmat(Template,NumContrasts,1);
    
    
    
    %% 6. Compute paired statistical contrasts
    
    for h = 1:NumContrasts
    
        Current = Contrasts(h);
    
    
        %% 6.1. Validate spectral support
    
        validateattributes(Current.X,{'numeric'}, ...
            {'real','finite','vector','nonempty'}, ...
            mfilename,'Contrast.X');
    
        X = double(Current.X(:));
    
        assert(numel(X) >= 2, ...
            'Insufficient spectral support in contrast %d.',h);
    
        assert(all(diff(X) > 0), ...
            ['Spectral support must be strictly ' ...
             'increasing in contrast %d.'],h);
    
        IntegrationRange = X(end)-X(1);
    
        assert(isfinite(IntegrationRange) && ...
            IntegrationRange > 0, ...
            'Invalid integration range in contrast %d.',h);
    
    
        %% 6.2. Validate paired AUC values
    
        validateattributes(Current.A,{'single','double'}, ...
            {'real','finite','vector','nonempty'}, ...
            mfilename,'Contrast.A');
    
        validateattributes(Current.B,{'single','double'}, ...
            {'real','finite','vector','nonempty'}, ...
            mfilename,'Contrast.B');
    
        assert(numel(Current.A) == NumSplits, ...
            'Incorrect number of reference AUC values in contrast %d.',h);
    
        assert(numel(Current.B) == NumSplits, ...
            'Incorrect number of comparison AUC values in contrast %d.',h);
    
        PrecisionA = class(Current.A);
    
        PrecisionB = class(Current.B);
    
        A = double(Current.A(:));
    
        B = double(Current.B(:));
    
        Difference = B-A;
    
        assert(all(isfinite(Difference)), ...
            'Nonfinite paired AUC differences in contrast %d.',h);
    
    
        %% 6.3. Corrected resampled t-test
    
        ComparisonStats = ...
            GSPTB_CorrectedResampledTTest( ...
                A,B,NumTrain,NumTest,Alpha);
    
        assert(abs(ComparisonStats.Correction-Correction) ...
            <= CorrectionTolerance, ...
            'Inconsistent correction in contrast %d.',h);
    
        validateattributes(ComparisonStats.P,{'numeric'}, ...
            {'real','finite','scalar','>=',0,'<=',1}, ...
            mfilename,'ComparisonStats.P');
    
        P(h) = ComparisonStats.P;
    
    
        %% 6.4. Store individual contrast results
    
        Results(h).Name = Current.Name;
    
        Results(h).Comparison = Current.Comparison;
    
        Results(h).Session = Current.Session;
    
        Results(h).Direction = Current.Direction;
    
        Results(h).NumCutoffs = numel(X);
    
        Results(h).X = X;
    
        Results(h).IntegrationBounds = [X(1),X(end)];
    
        Results(h).IntegrationRange = IntegrationRange;
    
        Results(h).PrecisionA = PrecisionA;
    
        Results(h).PrecisionB = PrecisionB;
    
        Results(h).AUCA = A;
    
        Results(h).AUCB = B;
    
        Results(h).Difference = Difference;
    
        Results(h).Statistics = ComparisonStats;
    
        Results(h).P = P(h);
    end
    
    
    
    %% 7. Multiple-comparison correction
    
    % Apply Holm correction to the entire supplied
    % hypothesis family, without preselection based
    % on significance or effect magnitude.
    
    PHolm = GSPTB_HolmCorrection(P);
    
    Significant = PHolm < Alpha;

    for h = 1:NumContrasts
    
        Results(h).PHolm = PHolm(h);
    
        Results(h).Significant = Significant(h);
    end
    
    
    
    %% 8. Assemble statistical outputs
    
    Stats = struct();
    
    Stats.NumContrasts = NumContrasts;
    
    Stats.NumSplits = NumSplits;
    
    Stats.NumTrain = NumTrain;
    
    Stats.NumTest = NumTest;
    
    Stats.Correction = Correction;
    
    Stats.Alpha = Alpha;
    
    Stats.CorrectionMethod = 'Holm';
    
    Stats.P = P;
    
    Stats.PHolm = PHolm;
    
    Stats.Significant = Significant;
    
    Stats.Results = Results;
end



%% Local functions

function ValidateText(Value,FieldName,ContrastIndex)
% Validate a nonempty character-row identifier.

    assert(ischar(Value) && isrow(Value) && ...
        ~isempty(strtrim(Value)), ...
        'Invalid %s in contrast %d.', ...
        FieldName,ContrastIndex);
end