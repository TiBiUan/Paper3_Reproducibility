%% Characterization of original structural connectivity inputs
%
% Purpose:
%   Characterize the participant-specific structural connectivity
%   matrices before consolidation into the Paper 3 input files.
%
%   No modification of the original data is performed.



%% 1. Initialization

Cfg = GSPTB_Paper3Config();

OriginalRoot = '/Volumes/T7 Shield/HCP_SC2';

Loaded = load(fullfile('Inputs','Subject_Indices.mat'), ...
    'Subject_Indices');

SubjectIndices = Loaded.Subject_Indices(Cfg.Data.ToLoad);

NumSubjects = numel(SubjectIndices);

Scales = 1:4;

NumRegions = [126,172,274,504];

PropertyNames = Cfg.Structural.PropertyNames;

NumProperties = numel(PropertyNames);

ReferenceProperty = Cfg.Structural.ReferencePropertyIndex;



%% 2. Preallocation

SCInfo = struct();

for sc = Scales

    SCInfo(sc).Scale = sc;
    SCInfo(sc).NumRegions = NumRegions(sc);

    SCInfo(sc).SymmetryError = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).RelativeSymmetryError = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).NumNonfinite = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).NumNegative = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).NumNonzeroDiagonal = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).MaxAbsDiagonal = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).Density = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).MinValue = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).MaxValue = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).SupportDifference = ...
        nan(NumSubjects,NumProperties);

    SCInfo(sc).Precision = cell(NumSubjects,1);
end



%% 3. Characterization of structural connectivity matrices

for sc = Scales

    fprintf('\nProcessing Scale %d\n',sc);

    R = NumRegions(sc);

    % Off-diagonal and upper-triangular masks.
    OffDiagonal = ~eye(R);
    UpperTriangle = triu(true(R),1);

    for s = 1:NumSubjects


        %% 3.1. Loading and dimensionality checks

        FileName = sprintf( ...
            'sub-%d_atlas-L2018_res-scale%d.mat', ...
            SubjectIndices(s),sc);

        FilePath = fullfile(OriginalRoot,FileName);

        assert(isfile(FilePath), ...
            'Missing structural file: %s',FilePath);

        Loaded = load(FilePath,'A');

        assert(isfield(Loaded,'A'), ...
            'Missing structural array in %s',FilePath);

        A = Loaded.A;

        assert(isequal(size(A),[R,R,NumProperties]), ...
            'Unexpected array dimensions in %s',FilePath);

        assert(isfloat(A) && isreal(A), ...
            'Unexpected data type in %s',FilePath);

        SCInfo(sc).Precision{s} = class(A);


        %% 3.2. Reference structural support

        Reference = A(:,:,ReferenceProperty);

        ReferenceSupport = Reference ~= 0;


        %% 3.3. Property-specific characterization

        for p = 1:NumProperties

            W = A(:,:,p);

            % Absolute and relative symmetry errors.
            SCInfo(sc).SymmetryError(s,p) = ...
                max(abs(W-W.'),[],'all');

            SCInfo(sc).RelativeSymmetryError(s,p) = ...
                norm(W-W.','fro') / ...
                max(norm(W,'fro'),eps);

            % Nonfinite and negative values.
            SCInfo(sc).NumNonfinite(s,p) = ...
                nnz(~isfinite(W));

            SCInfo(sc).NumNegative(s,p) = ...
                nnz(W < 0);

            % Diagonal entries.
            SCInfo(sc).NumNonzeroDiagonal(s,p) = ...
                nnz(diag(W));

            SCInfo(sc).MaxAbsDiagonal(s,p) = ...
                max(abs(diag(W)));

            % Off-diagonal density.
            SCInfo(sc).Density(s,p) = ...
                nnz(W(OffDiagonal)) / nnz(OffDiagonal);

            % Range of structural weights.
            SCInfo(sc).MinValue(s,p) = ...
                min(W,[],'all');

            SCInfo(sc).MaxValue(s,p) = ...
                max(W,[],'all');

            % Differences in structural support relative to
            % the reference edge-weighting scheme.
            Support = W ~= 0;

            SCInfo(sc).SupportDifference(s,p) = ...
                nnz(xor(Support(UpperTriangle), ...
                        ReferenceSupport(UpperTriangle))) ...
                / nnz(UpperTriangle);
        end

        if mod(s,100) == 0 || s == NumSubjects

            fprintf('  %d/%d participants processed\n', ...
                s,NumSubjects);
        end
    end
end



%% 4. Summary of results

for sc = Scales

    fprintf('\n========================================\n');
    fprintf('Scale %d (%d regions)\n',sc,NumRegions(sc));
    fprintf('========================================\n');

    fprintf('Precision: %s\n', ...
        strjoin(unique(SCInfo(sc).Precision),', '));

    Summary = table( ...
        PropertyNames(:), ...
        max(SCInfo(sc).SymmetryError,[],1).', ...
        max(SCInfo(sc).RelativeSymmetryError,[],1).', ...
        sum(SCInfo(sc).NumNonfinite,1).', ...
        sum(SCInfo(sc).NumNegative,1).', ...
        mean(SCInfo(sc).NumNonzeroDiagonal,1).', ...
        max(SCInfo(sc).MaxAbsDiagonal,[],1).', ...
        min(SCInfo(sc).Density,[],1).', ...
        mean(SCInfo(sc).Density,1).', ...
        max(SCInfo(sc).Density,[],1).', ...
        min(SCInfo(sc).MinValue,[],1).', ...
        max(SCInfo(sc).MaxValue,[],1).', ...
        mean(SCInfo(sc).SupportDifference,1).', ...
        max(SCInfo(sc).SupportDifference,[],1).', ...
        'VariableNames',{ ...
            'Property', ...
            'MaxSymmetryError', ...
            'MaxRelativeSymmetryError', ...
            'NumNonfinite', ...
            'NumNegative', ...
            'MeanNonzeroDiagonal', ...
            'MaxAbsDiagonal', ...
            'MinDensity', ...
            'MeanDensity', ...
            'MaxDensity', ...
            'MinWeight', ...
            'MaxWeight', ...
            'MeanSupportDifference', ...
            'MaxSupportDifference'});

    disp(Summary);

    SCInfo(sc).Summary = Summary;
end