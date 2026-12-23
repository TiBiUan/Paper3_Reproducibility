% U: R x R eigenvector matrix
% X: 1 x 2 cell array, each T x R
% FD: T x 2 framewise displacement
% K: number of retained harmonics
function [FC_Low,FC_High] = GSPTB_ComputeFilteredFC_Original(U,X,FD,K,Threshold)

    R = size(U,1);

    assert(size(U,2) == R);
    assert(K >= 1 && K <= R);

    % We want to concatenate two runs (AP and PA acquisition directions)
    assert(numel(X) == 2);

    % Concatenate scrubbed functional time courses
    XClean = [];

    % We add each run one after the other, only retaining clean data
    for run = 1:2
        assert(size(X{run},2) == R);
        assert(size(X{run},1) == size(FD,1));

        % We consider finite values with FD lower than Threshold
        Keep = isfinite(FD(:,run)) & FD(:,run) < Threshold;

        XClean = [XClean; X{run}(Keep,:)];
    end

    % Here, XClean has size n_retained_timepoints x R

    % Technical safeguard against insufficient data for FC estimation
    assert(size(XClean,1) >= 3, ...
        'Insufficient frames after scrubbing.');

    % Graph Fourier transform
    % The result has n_retained_timepoints x R
    % Essentially equivalent to (U'*XClean')'
    XHat = XClean * U;

    % Low-frequency reconstruction
    XLow = XHat(:,1:K) * U(:,1:K)';

    % High-frequency reconstruction
    XHigh = XHat(:,R-K+1:R) * U(:,R-K+1:R)';

    % (De)coupled functional connectivity
    FC_Low = corr(double(XLow));
    FC_High = corr(double(XHigh));

    % Regions with zero variance after spectral reconstruction have no
    % contribution in the corresponding spectral subspace
    ZeroVarLow  = std(double(XLow),0,1) < eps;
    ZeroVarHigh = std(double(XHigh),0,1) < eps;
    
    FC_Low(ZeroVarLow,:) = 0;
    FC_Low(:,ZeroVarLow) = 0;
    
    FC_High(ZeroVarHigh,:) = 0;
    FC_High(:,ZeroVarHigh) = 0;
end
