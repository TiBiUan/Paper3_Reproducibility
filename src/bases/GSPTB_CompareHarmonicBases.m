function Out = GSPTB_CompareHarmonicBases( ...
    UBase,UAlt,KValues,Opts)
% GSPTB_CompareHarmonicBases
%
% Syntax:
%   Out = GSPTB_CompareHarmonicBases( ...
%       UBase,UAlt,KValues)
%
%   Out = GSPTB_CompareHarmonicBases( ...
%       UBase,UAlt,KValues,Opts)
%
% Description:
%   Compares a reference harmonic basis against one or
%   several alternative harmonic bases for each subject.
%
%   Structural similarity is quantified using optimal
%   one-to-one harmonic matching and normalized spectral
%   projector overlap.
%
%   The squared overlap matrix is computed once per
%   subject and condition. Cumulative sums allow
%   projector similarities to be evaluated efficiently
%   across multiple spectral cutoffs.
%
% Inputs:
%   UBase:
%       N-element cell vector containing reference
%       harmonic bases of dimensions R x R.
%
%   UAlt:
%       N x C cell array containing alternative harmonic
%       bases of dimensions R x R.
%
%       N denotes the number of subjects and C denotes
%       the number of alternative conditions.
%
%   KValues:
%       Vector of unique integer low-frequency cutoff
%       values between 1 and R.
%
%   Opts:
%       Optional scalar structure with fields:
%
%       ConditionNames:
%           Cell array of C condition labels.
%
%       CheckOrthonormality:
%           Whether to verify basis orthonormality.
%           Default: true.
%
%       OrthTolerance:
%           Maximum normalized Frobenius error allowed
%           in the orthonormality check.
%           Default: 1e-7.
%
%       ComputeHungarian:
%           Whether to compute optimal one-to-one
%           harmonic matching.
%           Default: true.
%
%       ComputeHighProjector:
%           Whether to compute complementary
%           high-frequency projector similarities.
%           Default: true.
%
%       HungarianReferenceOrder:
%           Logical scalar specifying whether matched
%           similarities are ordered according to the
%           reference harmonic indices (default: true).
%           Set to false only to reproduce the historical
%           ordering returned by matchpairs.
%
% Outputs:
%   Out:
%       Structure containing:
%
%       Hungarian:
%           N-by-C-by-R array of optimally matched squared
%           harmonic overlaps. By default, the third
%           dimension follows the reference harmonic
%           ordering.
%
%       HungarianReferenceIndex:
%           N-by-C-by-R array specifying the reference
%           harmonic index associated with each stored
%           Hungarian similarity. Under the default
%           convention, these indices follow 1:R.
%
%       ProjectorLow:
%           N x NK x C array of normalized overlap
%           between the first K harmonics.
%
%       ProjectorHigh:
%           N x NK x C array of normalized overlap
%           between the last R-K harmonics.
%
%       ProjectorLowDistance:
%           One minus ProjectorLow.
%
%       ProjectorHighDistance:
%           One minus ProjectorHigh.
%
%       KValues:
%           Original spectral cutoff values.
%
%       KValuesLow:
%           Number of retained low-frequency harmonics.
%
%       KValuesHigh:
%           Number of retained high-frequency harmonics.
%
%       ConditionNames:
%           Labels of the alternative conditions.
%
% Notes:
%   - All basis comparisons are performed in double
%     precision, as in the historical implementation.
%
%   - The high-frequency subspace is complementary to
%     the low-frequency subspace at each cutoff.
%
%   - Consequently, ProjectorHigh at cutoff K refers
%     to R-K retained harmonics, rather than K.
%
%   - At K = R, the complementary high-frequency
%     subspace is empty and its similarity is NaN.
%
%   - Disabled similarity computations return NaN
%     arrays of the corresponding output dimensions.
%
%   - Harmonic matching is invariant to sign changes
%     and allows permutations of harmonic indices.
%
%   - Individual matched similarities are not
%     necessarily unique when assignments are tied.
%
%   - The ordering of the assignment pairs returned by
%     matchpairs is not assumed to follow the reference
%     harmonic ordering. Matched similarities are
%     explicitly reordered using the reference indices.
%     This correction preserves the optimal assignment,
%     individual matched similarity values and overall
%     mean similarity, but may affect harmonic-resolved
%     summaries.
%
% Dependencies:
%   matchpairs (when ComputeHungarian is true).
%
% See also:
%   GSPTB_ComputeSortedHarmonics



%% 1. Input validation and default options

if nargin < 4 || isempty(Opts)

    Opts = struct;
end

assert(isstruct(Opts) && isscalar(Opts), ...
    'Opts must be a scalar structure.');

Opts = SetDefault(Opts,'CheckOrthonormality',true);

Opts = SetDefault(Opts,'OrthTolerance',1e-7);

Opts = SetDefault(Opts,'ComputeHungarian',true);

Opts = SetDefault(Opts,'ComputeHighProjector',true);

Opts = SetDefault(Opts,'HungarianReferenceOrder',true);

ValidateLogicalOption( ...
    Opts.CheckOrthonormality,'CheckOrthonormality');

ValidateLogicalOption( ...
    Opts.ComputeHungarian,'ComputeHungarian');

ValidateLogicalOption( ...
    Opts.ComputeHighProjector,'ComputeHighProjector');

ValidateLogicalOption(Opts.HungarianReferenceOrder, ...
    'HungarianReferenceOrder');

validateattributes(Opts.OrthTolerance, ...
    {'numeric'}, ...
    {'real','finite','scalar','nonnegative'}, ...
    mfilename,'Opts.OrthTolerance');

assert(iscell(UBase) && isvector(UBase) && ...
    ~isempty(UBase), ...
    'UBase must be a nonempty cell vector.');

assert(iscell(UAlt) && ismatrix(UAlt) && ...
    ~isempty(UAlt), ...
    'UAlt must be a nonempty cell matrix.');

UBase = UBase(:);

N = numel(UBase);

% For a single subject, accept either orientation
% of the alternative basis cell vector.
if N == 1 && isvector(UAlt)

    UAlt = reshape(UAlt,1,[]);
end

assert(size(UAlt,1) == N, ...
    'UAlt must contain one row per subject.');

C = size(UAlt,2);

R = size(UBase{1},1);

assert(R >= 1, ...
    'Harmonic bases must be nonempty.');

validateattributes(KValues, ...
    {'numeric'}, ...
    {'real','finite','nonempty','vector', ...
    'integer','>=',1,'<=',R}, ...
    mfilename,'KValues');

KValues = double(KValues(:)');

assert(numel(unique(KValues)) == numel(KValues), ...
    'KValues must contain unique values.');

NK = numel(KValues);



%% 2. Condition labels

if isfield(Opts,'ConditionNames')

    Names = Opts.ConditionNames;

    assert(iscellstr(Names) && isvector(Names) && ...
        numel(Names) == C, ...
        'ConditionNames must contain C text labels.');

    Names = reshape(Names,1,[]);

    assert(all(~cellfun(@isempty,Names)), ...
        'Condition labels must be nonempty.');

    assert(numel(unique(Names)) == C, ...
        'Condition labels must be unique.');

else

    Names = arrayfun( ...
        @(c)sprintf('Condition%d',c), ...
        1:C,'UniformOutput',false);
end

if Opts.ComputeHungarian

    assert(exist('matchpairs','file') == 2, ...
        ['Hungarian matching requires matchpairs. ', ...
        'Set ComputeHungarian=false to omit it.']);
end



%% 3. Output initialization

Out = struct;

Out.KValues = KValues;

Out.KValuesLow = KValues;

Out.KValuesHigh = R-KValues;

Out.ConditionNames = Names;

Out.Hungarian = nan(N,C,R);

Out.HungarianReferenceIndex = nan(N,C,R);

Out.ProjectorLow = nan(N,NK,C);

Out.ProjectorHigh = nan(N,NK,C);



%% 4. Harmonic basis comparisons

for n = 1:N

    % Reference harmonic basis.
    U0 = ValidateBasis(UBase{n},R,Opts,n,0);

    for c = 1:C

        % Alternative harmonic basis.
        U1 = ValidateBasis(UAlt{n,c},R,Opts,n,c);

        % Squared overlap between all pairs of
        % reference and alternative harmonics.
        W = abs(U0'*U1).^2;


        %% 4.1. Optimal harmonic assignment

        if Opts.ComputeHungarian

            % Minimize assignment cost, equivalently
            % maximizing total squared overlap.
            Pairs = matchpairs(1-W,1e6);

            assert(size(Pairs,1) == R, ...
                'Incomplete harmonic assignment.');

            assert(numel(unique(Pairs(:,1))) == R && ...
                numel(unique(Pairs(:,2))) == R, ...
                'Invalid one-to-one harmonic assignment.');

            Indices = sub2ind([R,R],Pairs(:,1),Pairs(:,2));

            MatchedValues = W(Indices);
            
            % Store the matched similarities according to the
            % reference harmonic ordering by default.
            if Opts.HungarianReferenceOrder
            
                OrderedValues = nan(R,1);
            
                OrderedValues(Pairs(:,1)) = MatchedValues;
            
            
                Out.Hungarian(n,c,:) = OrderedValues;
            
                Out.HungarianReferenceIndex(n,c,:) = (1:R)';
            
            else
            
                % Historical ordering, retained exclusively for
                % reproducibility and validation purposes.
                Out.Hungarian(n,c,:) = MatchedValues;
            
                Out.HungarianReferenceIndex(n,c,:) = Pairs(:,1);
            end
        end


        %% 4.2. Cumulative squared overlaps

        % Two-dimensional prefix sum.
        P = cumsum(cumsum(W,1),2);

        % Quantities used for the complementary
        % high-frequency subspace.
        if Opts.ComputeHighProjector

            Total = sum(W(:));

            RowPrefix = cumsum(sum(W,2));

            ColPrefix = cumsum(sum(W,1));
        end


        %% 4.3. Spectral projector similarities

        for k = 1:NK

            K = KValues(k);

            % Normalized overlap between the first
            % K reference and alternative harmonics.
            Low = P(K,K)/K;

            Out.ProjectorLow(n,k,c) = ...
                min(1,max(0,Low));

            % Normalized overlap between the
            % complementary high-frequency subspaces.
            if Opts.ComputeHighProjector && K < R

                HighNumerator = Total ...
                    - RowPrefix(K) ...
                    - ColPrefix(K) ...
                    + P(K,K);

                High = HighNumerator/(R-K);

                Out.ProjectorHigh(n,k,c) = ...
                    min(1,max(0,High));
            end
        end
    end
end



%% 5. Spectral projector distances

Out.ProjectorLowDistance = 1-Out.ProjectorLow;

Out.ProjectorHighDistance = 1-Out.ProjectorHigh;
end



%% Local function - Default option

function Opts = SetDefault(Opts,Name,Value)

    if ~isfield(Opts,Name)
    
        Opts.(Name) = Value;
    end

end



%% Local function - Logical option validation

function ValidateLogicalOption(Value,Name)

    assert(islogical(Value) && isscalar(Value), ...
        'Opts.%s must be a logical scalar.',Name);

end



%% Local function - Harmonic basis validation

function U = ValidateBasis(U,R,Opts,n,c)

    assert((isa(U,'double') || isa(U,'single')) && ...
        isequal(size(U),[R,R]) && isreal(U) && ...
        all(isfinite(U(:))), ...
        'Invalid basis for subject %d condition %d.',n,c);
    
    % Preserve the historical comparison precision.
    U = double(U);
    
    if Opts.CheckOrthonormality
    
        Error = norm(U'*U-eye(R),'fro')/sqrt(R);
    
        assert(Error <= Opts.OrthTolerance, ...
            ['Basis is not orthonormal: subject %d ', ...
            'condition %d (error %.3g).'],n,c,Error);
    end
end
