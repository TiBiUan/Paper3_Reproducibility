function XHat = GSPTB_ComputeGraphFourierCoefficients_Original( ...
    U,X,FD,Threshold)

    U = double(U);

    R = size(U,1);

    XClean = [];

    for run = 1:2

        assert(size(X{run},2) == R);
        assert(size(X{run},1) == size(FD,1));

        Keep = isfinite(FD(:,run)) & ...
            FD(:,run) < Threshold;

        XClean = [XClean; X{run}(Keep,:)];

    end

    assert(size(XClean,1) >= 3, ...
        'Insufficient frames.');

    XHat = double(XClean)*U;

    assert(all(isfinite(XHat(:))), ...
        'Invalid Fourier coefficients.');
end