function XFiltered = GSPTB_ReconstructFilteredSignal_Original( ...
    U,XHat,h)

    U = double(U);

    XHat = double(XHat);

    XFiltered = (XHat.*h')*U';
end