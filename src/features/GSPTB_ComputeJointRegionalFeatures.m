function [LogSDI,RegionalCross,Cross] = ...
    GSPTB_ComputeJointRegionalFeatures(XLow,XHigh,Opts)
% GSPTB_ComputeJointRegionalFeatures - Compute joint
% features from two spectrally filtered regional signals.
%
% Syntax:
%   [LogSDI,RegionalCross,Cross] = ...
%       GSPTB_ComputeJointRegionalFeatures(XLow,XHigh)
%
%   [LogSDI,RegionalCross,Cross] = ...
%       GSPTB_ComputeJointRegionalFeatures(XLow,XHigh,Opts)
%
% Description:
%   Computes the logarithmic structural decoupling index
%   and cross-frequency second moments from two sets of
%   temporally corresponding regional time courses.
%
%   The logarithmic structural decoupling index is defined
%   using regional uncentered energies:
%
%       ELow = mean(XLow.^2,1)
%       EHigh = mean(XHigh.^2,1)
%
%       LogSDI = 0.5*(log(EHigh)-log(ELow))
%
%   LogSDI is defined only for regions with strictly
%   positive energy in both filtered signals.
%
%   The ordered cross-frequency second-moment matrix is
%   defined as:
%
%       Cross = (XLow'*XHigh)/T
%
%   Regional cross-frequency second moments correspond
%   to the diagonal of this matrix.
%
% Inputs:
%   XLow  - T-by-R real matrix of low-frequency regional
%           time courses, in single or double precision.
%
%   XHigh - T-by-R real matrix of high-frequency regional
%           time courses, in single or double precision.
%
%           Both signals must have identical dimensions,
%           contain finite values and have at least three
%           time points.
%
%   Opts  - Optional scalar structure containing the
%           following fields:
%
%           FeatureNames:
%               Cell vector of character vectors or string
%               vector specifying the features to compute.
%
%               Supported names:
%                   'logsdi'
%                   'regionalcross'
%                   'cross'
%
%               Feature names are case-insensitive.
%               Repeated names are permitted.
%
%               Default:
%                   {'logsdi','regionalcross','cross'}
%
%           InvalidSDIPolicy:
%               Convention for handling regions with
%               nonpositive energy in either signal.
%
%               'all':
%                   Return an entirely NaN LogSDI vector
%                   if any region is invalid.
%
%               'regional':
%                   Assign NaN only to invalid regions.
%
%               Default: 'all'.
%
%           ELow:
%               Optional R-element vector of previously
%               computed low-frequency regional energies.
%
%           EHigh:
%               Optional R-element vector of previously
%               computed high-frequency regional energies.
%
%               Both energy vectors must be supplied
%               together or left empty.
%
%               Supplied energies must be real, finite,
%               nonnegative and consistent with the
%               supplied regional time courses.
%
%               Default: [] for both vectors.
%
% Outputs:
%   LogSDI        - 1-by-R double-precision vector of
%                   logarithmic structural decoupling
%                   index values.
%
%   RegionalCross - 1-by-R double-precision vector of
%                   regional cross-frequency second
%                   moments.
%
%   Cross         - R-by-R double-precision matrix of
%                   ordered cross-frequency second
%                   moments.
%
%   Unrequested features are returned as empty arrays.
%
% Notes:
%   - All computations are performed in double precision.
%   - No temporal centering or normalization is performed.
%   - No pseudocounts are introduced for LogSDI.
%   - Invalid LogSDI values are represented by NaN.
%   - The default invalid-SDI policy reproduces the
%     original participant-level exclusion convention.
%   - Supplied regional energies are not recomputed to
%     verify consistency with the input time courses.
%     Their consistency is the caller's responsibility.
%   - Cross-frequency second moments use normalization
%     by T rather than T-1.
%   - The cross-frequency matrix is generally asymmetric.
%     Rows correspond to XLow and columns to XHigh.
%   - When both cross-frequency representations are
%     requested, RegionalCross is extracted from the
%     diagonal of the full matrix.
%   - When only RegionalCross is requested, it is
%     computed without constructing the full matrix.
%   - No assumptions are made regarding spectral overlap
%     or complementarity of the two filtered signals.
%   - No feature vectorization or conversion to single
%     precision is performed.
%
% Dependencies:
%   None beyond MATLAB built-in functionality.
%
% See also:
%   GSPTB_ComputeRegionalFeatures
%   GSPTB_ReconstructFilteredSignal



    %% 1. Input validation

    validateattributes(XLow,{'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'XLow');

    validateattributes(XHigh,{'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'XHigh');

    assert(isequal(size(XLow),size(XHigh)), ...
        'Filtered signals must have identical dimensions.');

    % Number of time points and regions.
    [T,R] = size(XLow);

    assert(T >= 3, ...
        'At least three time points are required.');



    %% 2. Configuration

    if nargin < 3

        Opts = struct();
    end

    assert(isstruct(Opts) && isscalar(Opts), ...
        'Opts must be a scalar structure.');

    % Define the supported feature representations.
    SupportedFeatures = {'logsdi','regionalcross','cross'};

    % Reject unsupported configuration fields.
    SupportedFields = {'FeatureNames','InvalidSDIPolicy', ...
        'ELow','EHigh'};

    assert(all(ismember(fieldnames(Opts),SupportedFields)), ...
        'Unsupported configuration field.');

    % Assign default configuration values.
    if ~isfield(Opts,'FeatureNames')

        Opts.FeatureNames = SupportedFeatures;
    end

    if ~isfield(Opts,'InvalidSDIPolicy')

        Opts.InvalidSDIPolicy = 'all';
    end

    if ~isfield(Opts,'ELow')

        Opts.ELow = [];
    end

    if ~isfield(Opts,'EHigh')

        Opts.EHigh = [];
    end


    %% 2.1. Feature selection

    FeatureNames = Opts.FeatureNames;

    assert((iscellstr(FeatureNames) || isstring(FeatureNames)) ...
        && isvector(FeatureNames) && ~isempty(FeatureNames), ...
        'FeatureNames must be a nonempty vector of feature names.');

    FeatureNames = cellstr(lower(string(FeatureNames)));

    assert(all(ismember(FeatureNames,SupportedFeatures)), ...
        'Unsupported feature name.');

    % Determine which representations are requested.
    ComputeLogSDI = any(strcmp(FeatureNames,'logsdi'));

    ComputeRegionalCross = ...
        any(strcmp(FeatureNames,'regionalcross'));

    ComputeCross = any(strcmp(FeatureNames,'cross'));


    %% 2.2. Invalid-SDI convention

    Policy = Opts.InvalidSDIPolicy;

    assert((ischar(Policy) && isrow(Policy)) || ...
        (isstring(Policy) && isscalar(Policy)), ...
        'InvalidSDIPolicy must be a character or string scalar.');

    Policy = lower(string(Policy));

    assert(any(strcmp(Policy,{'all','regional'})), ...
        'Unsupported invalid-SDI policy.');


    %% 2.3. Optional regional energies

    ELow = Opts.ELow;

    EHigh = Opts.EHigh;

    % Either both energy vectors are supplied or neither.
    assert(isempty(ELow) == isempty(EHigh), ...
        'Both regional energy vectors must be supplied together.');

    if ~isempty(ELow)

        validateattributes(ELow,{'single','double'}, ...
            {'vector','numel',R,'real','finite','nonnegative'}, ...
            mfilename,'ELow');

        validateattributes(EHigh,{'single','double'}, ...
            {'vector','numel',R,'real','finite','nonnegative'}, ...
            mfilename,'EHigh');

        % Standardize energy precision and orientation.
        ELow = double(ELow(:)');

        EHigh = double(EHigh(:)');
    end



    %% 3. Initialization

    % Perform all computations in double precision.
    XLow = double(XLow);

    XHigh = double(XHigh);

    % Initialize unrequested outputs as empty arrays.
    LogSDI = [];

    RegionalCross = [];

    Cross = [];



    %% 4. Logarithmic structural decoupling index

    if ComputeLogSDI

        % Compute uncentered regional energies only when
        % they have not already been supplied.
        if isempty(ELow)

            ELow = mean(XLow.^2,1);

            EHigh = mean(XHigh.^2,1);
        end

        assert(all(isfinite(ELow)) && ...
            all(isfinite(EHigh)), ...
            'Nonfinite regional energy values.');

        % LogSDI is defined only for strictly positive
        % energy in both filtered signals.
        Valid = ELow > 0 & EHigh > 0;

        % Initialize invalid regions explicitly.
        LogSDI = nan(1,R);

        if strcmp(Policy,'all')

            % Preserve the original participant-level
            % invalidation convention.
            if all(Valid)

                LogSDI = 0.5*(log(EHigh)-log(ELow));
            end

        else

            % Compute LogSDI independently for each
            % region with strictly positive energies.
            LogSDI(Valid) = 0.5*( ...
                log(EHigh(Valid))-log(ELow(Valid)));
        end
    end



    %% 5. Cross-frequency second moments

    if ComputeCross

        % Compute ordered, uncentered cross-frequency
        % second moments between all regional pairings.
        Cross = (XLow'*XHigh)/T;

        assert(all(isfinite(Cross(:))), ...
            'Nonfinite cross-frequency matrix.');
    end



    %% 6. Regional cross-frequency second moments

    if ComputeRegionalCross

        if ComputeCross

            % Extract the diagonal of the full matrix,
            % preserving the original numerical convention.
            RegionalCross = diag(Cross)';

        else

            % Compute regional second moments directly,
            % without constructing the full matrix.
            RegionalCross = mean(XLow.*XHigh,1);
        end

        assert(all(isfinite(RegionalCross)), ...
            'Nonfinite regional cross-frequency values.');
    end
end