% Script_CompareLayer2
%
% Compare historical and reproduced Paper 3 Layer 2
% prediction results.
%
% Read-only: no source archives are modified.


%% 1. Paths

HistoricalFile = '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults/Layer2_Properties.mat';

ReproducedDir = '/Users/bolton/Desktop/Paper3_Reproducibility/Results';


%% 2. Historical archive and configuration

H = load(HistoricalFile,'FinalResults');

H = H.FinalResults;

ShortNames = {'FC','NFD','ML','MFA','MADC'};

Names = { ...
    'FiberCount', ...
    'NormalizedFiberDensity', ...
    'MedianLength', ...
    'MedianFA', ...
    'MedianADC'};

PropertyIndices = [1,3,5,6,7];

K = [5:2:215,216];

ExpectedSize = [107,100,4,2,2];

assert(isequal(H.PropertyNames(:),Names(:)));

assert(isequal(double(H.PropertyIndices(:)), ...
    PropertyIndices(:)));

assert(isequal(H.SessionNames(:), ...
    {'REST1';'REST2'}));

assert(isequal(lower(string(H.FilterNames(:))), ...
    ["low";"high"]));

assert(isequal(H.FactorNames(:), ...
    {'MentalHealth';'Cognition'; ...
    'ProcessingSpeed';'SubstanceUse'}));


%% 3. Compare each property

Comparison = struct();

Rows = cell(numel(Names),1);

for p = 1:numel(Names)

    %% 3.1. Load historical and reproduced results

    A = H.Prediction.(ShortNames{p});

    File = fullfile(ReproducedDir, ...
        sprintf('Paper3_Property_%s.mat',Names{p}));

    N = load(File,'Results','Cfg','PredOpts');

    B = N.Results;


    %% 3.2. Metadata and completion checks

    assert(isequal(B.PropertyName,Names{p}));

    assert(B.PropertyIndex == PropertyIndices(p));

    assert(isequal(double(A.KValues(:)),K(:)));

    assert(isequal(double(B.KValues(:)),K(:)));

    assert(isequal(double(H.SubjectIndices(:)), ...
        double(B.SubjectIndices(:))));

    assert(isequal(H.FactorNames(:), ...
        B.FactorNames(:)));

    assert(isequal(H.SessionNames(:), ...
        N.Cfg.Tasks.Names(:)));

    assert(islogical(B.Completed) && ...
        numel(B.Completed) == numel(K) && ...
        all(B.Completed(:)));

    if p == 1

        ReferencePredOpts = N.PredOpts;

    else

        assert(isequaln(N.PredOpts,ReferencePredOpts), ...
            ['Prediction settings differ between ' ...
            'reproduced properties.']);

    end

    assert(isequal(size(A.R2),ExpectedSize) && ...
        isequal(size(B.R2),ExpectedSize));

    assert(isequal(size(A.LambdaOpt),ExpectedSize) && ...
        isequal(size(B.LambdaOpt),ExpectedSize));


    %% 3.3. Numerical comparison

    R = CompareArrays(A.R2,B.R2);

    L = CompareArrays(A.LambdaOpt,B.LambdaOpt);

    Comparison.(Names{p}).R2 = R;

    Comparison.(Names{p}).LambdaOpt = L;


    %% 3.4. Summary table entry

    Rows{p} = table( ...
        string(Names{p}), ...
        R.NumValues, ...
        R.NumExact, ...
        R.PercentExact, ...
        R.MaxAbsDiff, ...
        R.MeanAbsDiff, ...
        R.RMSE, ...
        L.NumExact, ...
        L.PercentExact, ...
        L.MaxAbsDiff, ...
        'VariableNames',{ ...
        'Property', ...
        'NumValues', ...
        'R2Exact', ...
        'R2ExactPct', ...
        'R2MaxAbsDiff', ...
        'R2MeanAbsDiff', ...
        'R2RMSE', ...
        'LambdaExact', ...
        'LambdaExactPct', ...
        'LambdaMaxAbsDiff'});


    %% 3.5. Property-specific reporting

    fprintf('\n%s\n',Names{p});

    fprintf('  R2 exact matches: %d/%d\n', ...
        R.NumExact,R.NumValues);

    fprintf('  R2 maximum absolute difference: %.16g\n', ...
        R.MaxAbsDiff);

    fprintf('  R2 mean absolute difference: %.16g\n', ...
        R.MeanAbsDiff);

    fprintf('  R2 RMSE: %.16g\n',R.RMSE);

    fprintf('  LambdaOpt exact matches: %d/%d\n', ...
        L.NumExact,L.NumValues);

    fprintf('  LambdaOpt maximum absolute difference: %.16g\n', ...
        L.MaxAbsDiff);

end


%% 4. Global summary

Summary = vertcat(Rows{:});

disp(Summary);

Total = sum(Summary.NumValues);

fprintf('\n========================================\n');
fprintf('Global Layer 2 comparison\n');
fprintf('========================================\n');

fprintf('R2 exact: %d/%d (%.9f%%)\n', ...
    sum(Summary.R2Exact), ...
    Total, ...
    100*sum(Summary.R2Exact)/Total);

fprintf('R2 maximum absolute difference: %.16g\n', ...
    max(Summary.R2MaxAbsDiff));

fprintf('R2 mean absolute difference: %.16g\n', ...
    sum(Summary.NumValues.*Summary.R2MeanAbsDiff)/Total);

fprintf('R2 RMSE: %.16g\n', ...
    sqrt(sum(Summary.NumValues.*Summary.R2RMSE.^2)/Total));

fprintf('LambdaOpt exact: %d/%d (%.9f%%)\n', ...
    sum(Summary.LambdaExact), ...
    Total, ...
    100*sum(Summary.LambdaExact)/Total);

fprintf('LambdaOpt maximum absolute difference: %.16g\n', ...
    max(Summary.LambdaMaxAbsDiff));

fprintf('All metadata and completion checks passed.\n');


%% 5. Investigation of differing regularization selections

for p = 1:numel(Names)

    A = H.Prediction.(ShortNames{p});

    File = fullfile(ReproducedDir, ...
        sprintf('Paper3_Property_%s.mat',Names{p}));

    N = load(File,'Results');

    B = N.Results;

    D = abs(double(A.R2)-double(B.R2));

    DifferentLambda = A.LambdaOpt ~= B.LambdaOpt;

    fprintf('\n%s\n',Names{p});

    fprintf('Different lambda selections: %d\n', ...
        nnz(DifferentLambda));

    Indices = find(DifferentLambda);

    for i = 1:numel(Indices)

        idx = Indices(i);

        [k,o,f,s,d] = ind2sub(size(A.R2),idx);

        fprintf('\n  Exceptional case %d\n',i);

        fprintf('    K: %d\n',K(k));
        fprintf('    Outer partition: %d\n',o);
        fprintf('    Factor: %s\n',H.FactorNames{f});
        fprintf('    Session: %s\n',H.SessionNames{s});
        fprintf('    Direction: %s\n', ...
            string(H.FilterNames(d)));

        fprintf('    Historical lambda: %.16g\n', ...
            A.LambdaOpt(idx));

        fprintf('    Reproduced lambda: %.16g\n', ...
            B.LambdaOpt(idx));

        fprintf('    Historical R2: %.16g\n',A.R2(idx));

        fprintf('    Reproduced R2: %.16g\n',B.R2(idx));

        fprintf('    Absolute R2 difference: %.16g\n', ...
            D(idx));

    end

    fprintf('\n  Among identical lambda selections:\n');

    fprintf('    Maximum absolute R2 difference: %.16g\n', ...
        max(D(~DifferentLambda)));

    fprintf('    Mean absolute R2 difference: %.16g\n', ...
        mean(D(~DifferentLambda)));

    fprintf('    R2 RMSE: %.16g\n', ...
        sqrt(mean(D(~DifferentLambda).^2)));

end


%% Local function - Numerical array comparison

function M = CompareArrays(A,B)

    assert(isequal(size(A),size(B)), ...
        'Array dimensions differ.');

    assert(isreal(A) && isreal(B) && ...
        all(isfinite(A(:))) && ...
        all(isfinite(B(:))), ...
        'Nonfinite or complex prediction values.');

    A = double(A(:));

    B = double(B(:));

    D = A-B;

    M.NumValues = numel(A);

    M.NumExact = nnz(A == B);

    M.PercentExact = 100*M.NumExact/M.NumValues;

    M.MaxAbsDiff = max(abs(D));

    M.MeanAbsDiff = mean(abs(D));

    M.RMSE = sqrt(mean(D.^2));

end