function [LogSDI,RegionalCross,Cross] = ...
    GSPTB_ComputeJointRegionalFeatures_Original(XLow,XHigh)

    T = size(XLow,1);

    R = size(XLow,2);

    ELow = mean(XLow.^2,1);

    EHigh = mean(XHigh.^2,1);

    if all(ELow > 0) && all(EHigh > 0)

        LogSDI = 0.5*(log(EHigh)-log(ELow));

    else

        LogSDI = nan(1,R);
    end

    Cross = (XLow'*XHigh)/T;

    assert(all(isfinite(Cross(:))), ...
        'Invalid cross-frequency matrix.');

    RegionalCross = diag(Cross)';
end