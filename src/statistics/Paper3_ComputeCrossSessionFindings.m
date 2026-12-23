function Findings = Paper3_ComputeCrossSessionFindings( ...
    Stats,MinAbsDeltaAUC)
% Paper3_ComputeCrossSessionFindings
%
% Identify statistically reproducible findings
% satisfying a minimum effect magnitude criterion
% across acquisition sessions.
%
% SYNTAX
%
%   Findings = Paper3_ComputeCrossSessionFindings( ...
%       Stats)
%
%   Findings = Paper3_ComputeCrossSessionFindings( ...
%       Stats,MinAbsDeltaAUC)
%
% DESCRIPTION
%
%   Matches statistical hypotheses across REST1
%   and REST2 using their scientific comparison
%   identifiers and filtering directions.
%
%   A finding is retained for main-text reporting
%   when all three criteria are satisfied:
%
%       1. Holm-adjusted probabilities are strictly
%          below Alpha in both sessions.
%
%       2. Estimated effects have the same nonzero
%          sign in both sessions.
%
%       3. Absolute estimated effects are greater
%          than or equal to MinAbsDeltaAUC in
%          both sessions.
%
%   All matched findings are returned, irrespective
%   of whether these criteria are satisfied.
%
% INPUTS
%
%   Stats
%       Scalar statistical family structure
%       returned by Paper3_ComputeContrastStatistics.
%
%       Each scientific comparison and filtering
%       direction must have exactly one REST1
%       result and one REST2 result.
%
%   MinAbsDeltaAUC
%       Minimum absolute effect magnitude required
%       in both sessions for main-text reporting.
%
%       Default: 0.01.
%
% OUTPUTS
%
%   Findings
%       Structure vector containing one element
%       per matched cross-session comparison.
%
%       Fields:
%
%       Comparison
%           Scientific comparison identifier.
%
%       Direction
%           Filtering direction.
%
%       Name_REST1, Name_REST2
%           Session-specific hypothesis identifiers.
%
%       Index_REST1, Index_REST2
%           Indices in Stats.Results.
%
%       DeltaAUC_REST1, DeltaAUC_REST2
%           Session-specific mean paired effects.
%
%       P_REST1, P_REST2
%           Unadjusted two-sided probabilities.
%
%       PHolm_REST1, PHolm_REST2
%           Holm-adjusted probabilities.
%
%       Significant_REST1, Significant_REST2
%           Session-specific significance decisions.
%
%       LargeEnough_REST1, LargeEnough_REST2
%           Session-specific magnitude decisions.
%
%       BothSignificant
%           Both sessions are statistically
%           significant after Holm correction.
%
%       SameDirection
%           Both effects have the same nonzero
%           sign.
%
%       BothLargeEnough
%           Both absolute effects satisfy the
%           minimum magnitude criterion.
%
%       Replicated
%           BothSignificant and SameDirection.
%
%       RetainInMainText
%           All three reporting criteria satisfied.
%
%       Alpha
%           Statistical significance threshold.
%
%       MinAbsDeltaAUC
%           Minimum absolute effect threshold.
%
% NOTES
%
%   - Statistical significance is defined using
%     the strict inequality PHolm < Alpha.
%
%   - The effect magnitude criterion is inclusive:
%     abs(DeltaAUC) >= MinAbsDeltaAUC.
%
%   - No rounding or numerical tolerance is applied
%     to either reporting threshold.
%
%   - Zero effects do not satisfy directional
%     consistency, even when the minimum effect
%     threshold is zero.
%
%   - No additional hypothesis testing or
%     multiple-comparison correction is performed.
%
%   - The magnitude criterion concerns estimated
%     effects and is not a formal test against
%     a nonzero effect magnitude threshold.
%
%   - The term Replicated denotes operational
%     cross-session reproducibility within the
%     same participant cohort, rather than
%     independent-cohort replication.
%
%   - Missing or duplicated session results are
%     rejected rather than silently excluded.
%
%   - Matched session results must use identical
%     spectral integration coordinates.
%
% DEPENDENCIES
%
%   Base MATLAB.
%
% SEE ALSO
%
%   Paper3_ComputeContrastStatistics,
%   Paper3_ValidateStatisticalInputs,
%   GSPTB_CompareCurves,
%   GSPTB_HolmCorrection.



    %% 1. Input initialization
    
    narginchk(1,2);
    
    if nargin < 2 || isempty(MinAbsDeltaAUC)
    
        MinAbsDeltaAUC = 0.01;
    end
    
    validateattributes(MinAbsDeltaAUC, ...
        {'numeric'}, ...
        {'real','finite','scalar','nonnegative'});
    
    MinAbsDeltaAUC = double(MinAbsDeltaAUC);
    
    
    
    %% 2. Validate statistical family
    
    assert(isstruct(Stats) && isscalar(Stats), ...
        'Stats must be a scalar structure.');
    
    RequiredFields = { ...
        'NumContrasts','Alpha','CorrectionMethod', ...
        'P','PHolm','Significant','Results'};
    
    RequireFields(Stats,RequiredFields,'Stats');
    
    validateattributes(Stats.Alpha,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});
    
    Alpha = double(Stats.Alpha);
    
    assert(strcmp(Stats.CorrectionMethod,'Holm'), ...
        'Expected Holm-adjusted statistical results.');
    
    validateattributes(Stats.NumContrasts, ...
        {'numeric'}, ...
        {'real','finite','scalar','integer','>=',2});
    
    NumContrasts = double(Stats.NumContrasts);
    
    assert(mod(NumContrasts,2) == 0, ...
        'Expected an even number of session hypotheses.');
    
    assert(isstruct(Stats.Results) && ...
        isvector(Stats.Results) && ...
        numel(Stats.Results) == NumContrasts, ...
        'Incorrect statistical result dimensions.');
    
    Results = Stats.Results(:);
    
    RequiredFields = { ...
        'Name','Comparison','Session','Direction', ...
        'X','Statistics','P','PHolm','Significant'};
    
    RequireFields(Results,RequiredFields,'Results');
    
    
    
    %% 3. Validate family-level probabilities
    
    validateattributes(Stats.P,{'single','double'}, ...
        {'real','finite','vector','>=',0,'<=',1});
    
    validateattributes(Stats.PHolm, ...
        {'single','double'}, ...
        {'real','finite','vector','>=',0,'<=',1});
    
    assert(islogical(Stats.Significant) && ...
        isvector(Stats.Significant), ...
        'Invalid family-level significance decisions.');
    
    P = double(Stats.P(:));
    
    PHolm = double(Stats.PHolm(:));
    
    Significant = Stats.Significant(:);
    
    assert(numel(P) == NumContrasts && ...
        numel(PHolm) == NumContrasts && ...
        numel(Significant) == NumContrasts, ...
        'Incorrect family-level probability dimensions.');
    
    assert(all(PHolm >= P), ...
        'Adjusted probabilities cannot be below raw p.');
    
    assert(isequal(Significant,PHolm < Alpha), ...
        'Inconsistent family-level significance decisions.');
    
    
    
    %% 4. Extract and validate individual hypotheses
    
    Names = cell(NumContrasts,1);
    
    Comparisons = cell(NumContrasts,1);
    
    Sessions = cell(NumContrasts,1);
    
    Directions = cell(NumContrasts,1);
    
    DeltaAUC = nan(NumContrasts,1);
    
    AllowedSessions = {'REST1','REST2'};
    
    AllowedDirections = {'low','high','joint'};
    
    for c = 1:NumContrasts
    
    
        %% 4.1. Hypothesis identifiers
    
        Current = Results(c);
    
        ValidateLabel(Current.Name,'Name');
    
        ValidateLabel(Current.Comparison,'Comparison');
    
        ValidateLabel(Current.Session,'Session');
    
        ValidateLabel(Current.Direction,'Direction');
    
        assert(ismember(Current.Session, ...
            AllowedSessions), ...
            'Invalid acquisition session.');
    
        assert(ismember(Current.Direction, ...
            AllowedDirections), ...
            'Invalid filtering direction.');
    
        Names{c} = Current.Name;
    
        Comparisons{c} = Current.Comparison;
    
        Sessions{c} = Current.Session;
    
        Directions{c} = Current.Direction;
    
    
        %% 4.2. Estimated effect
    
        assert(isstruct(Current.Statistics) && ...
            isscalar(Current.Statistics), ...
            'Invalid contrast statistics structure.');
    
        RequireFields(Current.Statistics, ...
            {'MeanDifference'},'Statistics');
    
        validateattributes( ...
            Current.Statistics.MeanDifference, ...
            {'single','double'}, ...
            {'real','finite','scalar'});
    
        DeltaAUC(c) = ...
            double(Current.Statistics.MeanDifference);
    
    
        %% 4.3. Spectral integration coordinates
    
        validateattributes(Current.X,{'numeric'}, ...
            {'real','finite','vector','nonempty'});
    
        X = double(Current.X(:));
    
        assert(numel(X) >= 2 && ...
            all(diff(X) > 0), ...
            'Invalid spectral integration coordinates.');
    
    
        %% 4.4. Statistical consistency
    
        validateattributes(Current.P, ...
            {'single','double'}, ...
            {'real','finite','scalar','>=',0,'<=',1});
    
        validateattributes(Current.PHolm, ...
            {'single','double'}, ...
            {'real','finite','scalar','>=',0,'<=',1});
    
        assert(islogical(Current.Significant) && ...
            isscalar(Current.Significant), ...
            'Invalid contrast significance decision.');
    
        assert(double(Current.P) == P(c), ...
            'Inconsistent contrast raw probability.');
    
        assert(double(Current.PHolm) == PHolm(c), ...
            'Inconsistent contrast adjusted probability.');
    
        assert(Current.Significant == Significant(c), ...
            'Inconsistent contrast significance decision.');
    end
    
    assert(numel(unique(Names)) == NumContrasts, ...
        'Contrast names must be unique.');
    
    
    
    %% 5. Initialize cross-session findings
    
    NumFindings = NumContrasts/2;
    
    Template = struct();
    
    Template.Comparison = '';
    
    Template.Direction = '';
    
    Template.Name_REST1 = '';
    
    Template.Name_REST2 = '';
    
    Template.Index_REST1 = [];
    
    Template.Index_REST2 = [];
    
    Template.DeltaAUC_REST1 = NaN;
    
    Template.DeltaAUC_REST2 = NaN;
    
    Template.P_REST1 = NaN;
    
    Template.P_REST2 = NaN;
    
    Template.PHolm_REST1 = NaN;
    
    Template.PHolm_REST2 = NaN;
    
    Template.Significant_REST1 = false;
    
    Template.Significant_REST2 = false;
    
    Template.LargeEnough_REST1 = false;
    
    Template.LargeEnough_REST2 = false;
    
    Template.BothSignificant = false;
    
    Template.SameDirection = false;
    
    Template.BothLargeEnough = false;
    
    Template.Replicated = false;
    
    Template.RetainInMainText = false;
    
    Template.Alpha = Alpha;
    
    Template.MinAbsDeltaAUC = MinAbsDeltaAUC;
    
    Findings = repmat(Template,NumFindings,1);
    
    Processed = false(NumContrasts,1);
    
    f = 0;
    
    
    
    %% 6. Match and evaluate cross-session findings
    
    for c = 1:NumContrasts
    
    
        %% 6.1. Skip previously matched hypotheses
    
        if Processed(c)
    
            continue;
        end
    
    
        %% 6.2. Identify scientific comparison
    
        Comparison = Comparisons{c};
    
        Direction = Directions{c};
    
        Match = strcmp(Comparisons,Comparison) & ...
            strcmp(Directions,Direction);
    
        Index_REST1 = find( ...
            Match & strcmp(Sessions,'REST1'));
    
        Index_REST2 = find( ...
            Match & strcmp(Sessions,'REST2'));
    
        assert(numel(Index_REST1) == 1 && ...
            numel(Index_REST2) == 1, ...
            ['Expected exactly one REST1 and one REST2 ' ...
             'result for %s (%s).'], ...
            Comparison,Direction);
    
        i = Index_REST1;
    
        j = Index_REST2;
    
    
        %% 6.3. Verify matched spectral support
    
        X_REST1 = double(Results(i).X(:));
    
        X_REST2 = double(Results(j).X(:));
    
        assert(isequal(X_REST1,X_REST2), ...
            ['Incompatible spectral integration support ' ...
             'for %s (%s).'], ...
            Comparison,Direction);
    
    
        %% 6.4. Extract session-specific results
    
        Delta1 = DeltaAUC(i);
    
        Delta2 = DeltaAUC(j);
    
        Significant1 = Significant(i);
    
        Significant2 = Significant(j);
    
        LargeEnough1 = ...
            abs(Delta1) >= MinAbsDeltaAUC;
    
        LargeEnough2 = ...
            abs(Delta2) >= MinAbsDeltaAUC;
    
    
        %% 6.5. Evaluate reporting criteria
    
        BothSignificant = ...
            Significant1 && Significant2;
    
        SameDirection = ...
            sign(Delta1) == sign(Delta2) && ...
            sign(Delta1) ~= 0;
    
        BothLargeEnough = ...
            LargeEnough1 && LargeEnough2;
    
        Replicated = ...
            BothSignificant && SameDirection;
    
        RetainInMainText = ...
            Replicated && BothLargeEnough;
    
    
        %% 6.6. Store comparison identifiers
    
        f = f+1;
    
        assert(f <= NumFindings, ...
            'Unexpected number of matched findings.');
    
        Findings(f).Comparison = Comparison;
    
        Findings(f).Direction = Direction;
    
        Findings(f).Name_REST1 = Names{i};
    
        Findings(f).Name_REST2 = Names{j};
    
        Findings(f).Index_REST1 = i;
    
        Findings(f).Index_REST2 = j;
    
    
        %% 6.7. Store session-specific statistics
    
        Findings(f).DeltaAUC_REST1 = Delta1;
    
        Findings(f).DeltaAUC_REST2 = Delta2;
    
        Findings(f).P_REST1 = P(i);
    
        Findings(f).P_REST2 = P(j);
    
        Findings(f).PHolm_REST1 = PHolm(i);
    
        Findings(f).PHolm_REST2 = PHolm(j);
    
        Findings(f).Significant_REST1 = ...
            Significant1;
    
        Findings(f).Significant_REST2 = ...
            Significant2;
    
        Findings(f).LargeEnough_REST1 = ...
            LargeEnough1;
    
        Findings(f).LargeEnough_REST2 = ...
            LargeEnough2;
    
    
        %% 6.8. Store cross-session decisions
    
        Findings(f).BothSignificant = ...
            BothSignificant;
    
        Findings(f).SameDirection = ...
            SameDirection;
    
        Findings(f).BothLargeEnough = ...
            BothLargeEnough;
    
        Findings(f).Replicated = Replicated;
    
        Findings(f).RetainInMainText = ...
            RetainInMainText;
    
    
        %% 6.9. Mark matched hypotheses
    
        Processed([i,j]) = true;
    end
    
    
    
    %% 7. Verify complete hypothesis matching
    
    assert(all(Processed), ...
        'One or more session hypotheses were not matched.');
    
    assert(f == NumFindings, ...
        'Incorrect number of matched findings.');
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