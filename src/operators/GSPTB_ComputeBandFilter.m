function h = GSPTB_ComputeBandFilter(R,StartIdx,EndIdx,Mode)
% GSPTB_ComputeBandFilter - Construct a rectangular
% band-pass or band-stop spectral filter.
%
% Syntax:
%   h = GSPTB_ComputeBandFilter(R,StartIdx,EndIdx,Mode)
%
% Description:
%   Constructs a binary spectral weighting vector that
%   either retains or suppresses a contiguous interval
%   of harmonics.
%
% Inputs:
%   R        - Total number of harmonics.
%              Positive integer scalar.
%
%   StartIdx - First harmonic index of the spectral
%              interval, inclusive.
%
%   EndIdx   - Last harmonic index of the spectral
%              interval, inclusive.
%
%   Mode     - Filtering mode:
%              1: Band-pass (retain the interval).
%              2: Band-stop (suppress the interval).
%
% Outputs:
%   h        - R-by-1 double-precision binary spectral
%              weighting vector.
%              Retained harmonics have weight 1.
%              Suppressed harmonics have weight 0.
%
% Notes:
%   - Spectral intervals are defined using harmonic
%     indices rather than eigenvalue magnitudes.
%   - The interpretation of the interval depends on
%     the ordering of the supplied harmonic basis.
%   - Both interval endpoints are included.
%   - Full-spectrum band-pass filtering is permitted.
%   - Full-spectrum band-stop filtering is rejected
%     because it suppresses every harmonic.
%   - For a complete orthonormal harmonic basis,
%     valid band-pass and band-stop filters defined
%     over the same interval are complementary.
%   - This function is provided as a supporting
%     utility for methodological extensions beyond
%     the filtering configurations reported in
%     Paper 3.



    %% 1. Input validation

    validateattributes(R,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'}, ...
        mfilename,'R');

    validateattributes(StartIdx,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',1,'<=',R}, ...
        mfilename,'StartIdx');

    validateattributes(EndIdx,{'numeric'}, ...
        {'scalar','real','finite','integer', ...
        '>=',StartIdx,'<=',R}, ...
        mfilename,'EndIdx');

    validateattributes(Mode,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',1,'<=',2}, ...
        mfilename,'Mode');



    %% 2. Spectral weighting vector

    h = zeros(R,1);

    h(StartIdx:EndIdx) = 1;



    %% 3. Band-stop filtering

    if Mode == 2

        h = 1-h;
    end



    %% 4. Nonempty spectral support

    assert(any(h), ...
        'Filter cannot suppress the entire spectrum.');
end
