function Out = GSPTB_CompareStructureFunction( ...
    UBase,UAlt,KValues,FCBase,FCAlt,Opts)
% GSPTB_CompareStructureFunction
%
% Syntax
% ------
%   Out = GSPTB_CompareStructureFunction( ...
%       UBase,UAlt,KValues)
%
%   Out = GSPTB_CompareStructureFunction( ...
%       UBase,UAlt,KValues,[],[],Opts)
%
%   Out = GSPTB_CompareStructureFunction( ...
%       UBase,UAlt,KValues,FCBase,FCAlt)
%
%   Out = GSPTB_CompareStructureFunction( ...
%       UBase,UAlt,KValues,FCBase,FCAlt,Opts)
%
% Description
% -----------
%   Compares reference and alternative harmonic bases and,
%   optionally, their associated filtered functional connectivity
%   (FC) matrices.
%
%   Structural comparisons are delegated to
%   GSPTB_CompareHarmonicBases.
%
%   Functional comparisons are delegated to
%   GSPTB_ComputeFCSimilarity.
%
%   This function preserves the interface of the historical
%   combined structure-function comparison implementation
%   while separating its computational components.
%
% Inputs
% ------
%   UBase
%       Cell vector containing N reference harmonic bases.
%       Each basis is a real R x R matrix.
%
%   UAlt
%       N x C cell array containing alternative harmonic bases.
%       Each basis is a real R x R matrix.
%
%       N : Number of participants.
%       C : Number of alternative conditions.
%       R : Number of brain regions.
%
%       The reference basis of each participant is shared across
%       all alternative conditions.
%
%   KValues
%       Vector of unique integer low-pass retained-mode counts
%       between 1 and R.
%
%       Complementary high-pass projector comparisons retain
%       R-KValues modes.
%
%   FCBase
%       Optional reference FC array with dimensions
%
%           R x R x N x NS x ND x NK x 1
%
%   FCAlt
%       Optional alternative FC array with dimensions
%
%           R x R x N x NS x ND x NK x C
%
%       NS : Number of sessions.
%       ND : Number of filtering directions.
%       NK : Number of spectral cutoffs.
%
%       FC arrays must use the same participant and condition
%       ordering as the harmonic bases, and the same spectral
%       cutoff ordering as KValues.
%
%       Trailing singleton dimensions may be omitted.
%
%       Both FC arrays must be provided together, or both must
%       be empty. When omitted or empty, only structural
%       comparisons are performed.
%
%   Opts
%       Optional scalar structure containing:
%
%       .ConditionNames
%           Cell vector of alternative condition names.
%           Default: {'Condition1',...,'ConditionC'}.
%
%       .CheckOrthonormality
%           Whether to verify harmonic basis orthonormality.
%           Default: true.
%
%       .OrthTolerance
%           Absolute tolerance for the normalized Frobenius
%           orthonormality error.
%           Default: 1e-7.
%
%       .ComputeHungarian
%           Whether to compute optimal harmonic assignments.
%           Default: true.
%
%       .HungarianReferenceOrder
%           Whether to organize matched harmonic similarities
%           according to the reference harmonic indices.
%
%           true  : Corrected reference-based ordering.
%           false : Historical assignment ordering.
%
%           Default: true.
%
%       .ComputeHighProjector
%           Whether to compute complementary high-frequency
%           projector similarities.
%           Default: true.
%
%       .FCMask
%           FC entries used for Pearson similarity:
%
%           'offdiag' : Strict upper triangle.
%           'full'    : Upper triangle including diagonal.
%
%           Default: 'offdiag'.
%
% Outputs
% -------
%   Out
%       Structure containing:
%
%       .KValues
%           Input spectral cutoff values.
%
%       .KValuesLow
%           Low-pass projector retained-mode counts.
%
%       .KValuesHigh
%           Complementary high-pass projector retained-mode
%           counts, equal to R-KValues.
%
%       .ConditionNames
%           Alternative condition names.
%
%       .Hungarian
%           N x C x R array containing optimally matched
%           squared harmonic overlaps.
%
%       .HungarianReferenceIndex
%           N x C x R array containing the reference harmonic
%           index associated with each matched overlap.
%
%       .ProjectorLow
%           N x NK x C array containing normalized low-pass
%           projector similarities.
%
%       .ProjectorHigh
%           N x NK x C array containing normalized complementary
%           high-pass projector similarities.
%
%           Undefined when K=R, since the complementary
%           high-frequency subspace is empty.
%
%       .ProjectorLowDistance
%           One minus the low-pass projector similarity.
%
%       .ProjectorHighDistance
%           One minus the high-pass projector similarity.
%
%       .FCSimilarity
%           N x NS x ND x NK x C array containing Pearson
%           similarities between filtered FC matrices.
%
%           Empty when FC inputs are omitted.
%
%       .FCDistance
%           One minus the FC similarity.
%
%           Empty when FC inputs are omitted.
%
% Notes
% -----
%   Structural and functional comparisons are independent
%   computational operations.
%
%   The high-frequency projector comparison uses the complement
%   of the low-frequency subspace, retaining R-K modes.
%
%   This convention is distinct from the high-pass functional
%   filtering convention used in Paper 3, where K may denote
%   the number of retained high-frequency modes.
%
%   FC arrays are compared as supplied. This function does not
%   perform spectral filtering or modify FC matrices.
%
%   The corrected Hungarian ordering changes the placement of
%   matched overlaps along the harmonic dimension, but not the
%   optimal assignments or the individual matched values.
%
%   Historical ordering can be recovered by setting
%   Opts.HungarianReferenceOrder to false.
%
%   When Hungarian matching or high-frequency projector
%   comparisons are disabled, the corresponding outputs retain
%   their allocated dimensions and contain NaN values.
%
% Dependencies
% ------------
%   GSPTB_CompareHarmonicBases
%   GSPTB_ComputeFCSimilarity
%
%   Hungarian matching requires matchpairs, as described in
%   GSPTB_CompareHarmonicBases.
%
% See also
% --------
%   GSPTB_CompareHarmonicBases
%   GSPTB_ComputeFCSimilarity
%   GSPTB_ComputeFilteredFC



    %% 1. Default inputs and input validation

    if nargin < 4

        FCBase = [];
    end

    if nargin < 5

        FCAlt = [];
    end

    if nargin < 6 || isempty(Opts)

        Opts = struct();
    end

    % Validate the options structure.
    assert(isstruct(Opts) && isscalar(Opts), ...
        'Opts must be a scalar structure.');

    % Set the default FC mask.
    if ~isfield(Opts,'FCMask')

        Opts.FCMask = 'offdiag';
    end

    % FC inputs must be supplied together.
    assert(~xor(isempty(FCBase),isempty(FCAlt)), ...
        'Provide both FCBase and FCAlt, or neither.');



    %% 2. Structural comparisons

    Out = GSPTB_CompareHarmonicBases( ...
        UBase,UAlt,KValues,Opts);



    %% 3. Functional comparisons


    %% 3.1. Initialize the functional outputs

    Out.FCSimilarity = [];

    Out.FCDistance = [];

    % No functional comparison is required when both
    % FC arrays are empty.
    if isempty(FCBase)

        return;
    end


    %% 3.2. Structural-functional dimensional consistency

    % Infer the dimensions from the validated structural
    % comparison outputs.
    N = size(Out.Hungarian,1);

    C = size(Out.Hungarian,2);

    R = size(Out.Hungarian,3);

    NK = numel(Out.KValues);

    % Obtain the FC array dimensions.
    SizeBase = size(FCBase);

    SizeAlt = size(FCAlt);

    % Restore trailing singleton dimensions.
    SizeBase(end+1:7) = 1;

    SizeAlt(end+1:7) = 1;

    % Verify consistency with the harmonic bases.
    assert(SizeBase(1) == R && ...
        SizeBase(2) == R && ...
        SizeBase(3) == N, ...
        'Reference FC dimensions do not match the bases.');

    assert(SizeAlt(1) == R && ...
        SizeAlt(2) == R && ...
        SizeAlt(3) == N, ...
        'Alternative FC dimensions do not match the bases.');

    % Verify consistency with the spectral cutoff values.
    assert(SizeBase(6) == NK && SizeAlt(6) == NK, ...
        'FC cutoff dimensions do not match KValues.');

    % Verify consistency with the alternative conditions.
    assert(SizeBase(7) == 1 && SizeAlt(7) == C, ...
        'FC condition dimensions do not match the bases.');


    %% 3.3. FC similarities and distances

    [Out.FCSimilarity,Out.FCDistance] = ...
        GSPTB_ComputeFCSimilarity( ...
        FCBase,FCAlt,Opts.FCMask);
end