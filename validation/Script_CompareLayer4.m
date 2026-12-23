%% Script_CompareLayer4
%
% Compare historical and reproduced Layer 4 prediction results.
%
% The 24 affinity configurations are compared individually.
% The raw NFD reference is assessed separately.
%
% Differences in regularization parameter selection are
% explicitly localized across cutoffs, partitions, behavioral
% factors, sessions and filtering directions.


%% 1. Initialization

clear;
clc;

HistoricalFile = '/Users/bolton/Desktop/GSP_Paper3/Results/FinalResults/Layer4_Affinities.mat';

ReproducedDir = ...
    '/Users/bolton/Desktop/Paper3_Reproducibility/Results';

T = load(HistoricalFile,'FinalResults');

H = T.FinalResults;

clear T;


%% 2. Validate historical metadata

ExpectedK = [5:2:215,216];

ExpectedSize = [107,100,4,2,2];

assert(numel(H.SubjectIndices) == 875);
assert(numel(unique(H.SubjectIndices)) == 875);

assert(isequal(string(H.FactorNames(:)), ...
    ["MentalHealth";"Cognition"; ...
     "ProcessingSpeed";"SubstanceUse"]));

assert(isequal(string(H.SessionNames(:)), ...
    ["REST1";"REST2"]));

assert(isequal(string(H.FilterNames(:)), ...
    ["Low";"High"]));


%% 3. Define configuration correspondence

Kernels = {'gaussian','cosine','spearman'};

ShortKernels = {'GAU','COS','SPE'};

Methods = {'knn','mst'};

Densities = [10,20,30,40];

NumConfigurations = 24;

Names = cell(NumConfigurations,1);

ShortNames = cell(NumConfigurations,1);

c = 0;

for g = 1:numel(Kernels)

    for q = 1:numel(Densities)

        for m = 1:numel(Methods)

            c = c+1;

            Names{c} = sprintf('%s_%s_%d', ...
                Kernels{g},Methods{m},Densities(q));

            ShortNames{c} = sprintf('%s_%s_%d', ...
                ShortKernels{g},upper(Methods{m}), ...
                Densities(q));

        end

    end

end

assert(c == NumConfigurations);


%% 4. Initialize comparison summaries

NumValues = zeros(NumConfigurations,1);

R2Exact = zeros(NumConfigurations,1);
R2MaxAbs = zeros(NumConfigurations,1);
R2MeanAbs = zeros(NumConfigurations,1);
R2RMSE = zeros(NumConfigurations,1);

LambdaExact = zeros(NumConfigurations,1);
LambdaMaxAbs = zeros(NumConfigurations,1);

SameLambdaMaxAbs = zeros(NumConfigurations,1);
SameLambdaMeanAbs = zeros(NumConfigurations,1);
SameLambdaRMSE = zeros(NumConfigurations,1);

PredOptsReference = [];

fprintf('Layer 4 empirical reproduction\n');
fprintf('Affinity configurations: %d\n\n', ...
    NumConfigurations);


%% 5. Compare affinity configurations

for c = 1:NumConfigurations

    fprintf('\n========================================\n');
    fprintf('%s (%d/%d)\n', ...
        Names{c},c,NumConfigurations);
    fprintf('========================================\n');

    % Historical results.

    A = H.Prediction.(ShortNames{c});

    % Reproduced results.

    File = fullfile(ReproducedDir, ...
        sprintf('Paper3_Aff_%s.mat',Names{c}));

    assert(isfile(File), ...
        'Missing reproduced archive: %s',File);

    N = load(File,'Results','Cfg','PredOpts');

    B = N.Results;


    %% 5.1. Metadata and completeness checks

    assert(isequal(A.KValues(:),ExpectedK(:)));

    assert(isequal(A.KValues(:),B.KValues(:)));

    assert(islogical(B.Completed));
    assert(numel(B.Completed) == 107);
    assert(all(B.Completed(:)));

    assert(isequal(size(A.R2),ExpectedSize));
    assert(isequal(size(B.R2),ExpectedSize));

    assert(isequal(size(A.LambdaOpt),ExpectedSize));
    assert(isequal(size(B.LambdaOpt),ExpectedSize));

    if c == 1

        PredOptsReference = N.PredOpts;

    else

        assert(isequaln(N.PredOpts,PredOptsReference), ...
            'Prediction settings differ across configurations.');

    end


    %% 5.2. Compare prediction scores

    R = CompareArrays(A.R2,B.R2);

    NumValues(c) = R.N;

    R2Exact(c) = R.Exact;
    R2MaxAbs(c) = R.MaxAbs;
    R2MeanAbs(c) = R.MeanAbs;
    R2RMSE(c) = R.RMSE;

    fprintf('\nR2 comparison:\n');
    PrintComparison(R);


    %% 5.3. Compare regularization parameters

    L = CompareArrays(A.LambdaOpt,B.LambdaOpt);

    LambdaExact(c) = L.Exact;
    LambdaMaxAbs(c) = L.MaxAbs;

    fprintf('\nLambda comparison:\n');
    PrintComparison(L);


    %% 5.4. Localize different lambda selections

    D = abs(double(A.R2)-double(B.R2));

    DifferentLambda = ...
        A.LambdaOpt ~= B.LambdaOpt;

    Indices = find(DifferentLambda);

    fprintf('\nDifferent lambda selections: %d\n', ...
        numel(Indices));

    for i = 1:numel(Indices)

        idx = Indices(i);

        [k,o,f,s,d] = ind2sub(size(A.R2),idx);

        fprintf('\nK = %d, Outer = %d, %s, %s, %s\n', ...
            A.KValues(k),o, ...
            char(string(H.FactorNames(f))), ...
            char(string(H.SessionNames(s))), ...
            char(string(H.FilterNames(d))));

        fprintf('Historical lambda: %.16g\n', ...
            A.LambdaOpt(idx));

        fprintf('Reproduced lambda: %.16g\n', ...
            B.LambdaOpt(idx));

        fprintf('Historical R2: %.16g\n',A.R2(idx));
        fprintf('Reproduced R2: %.16g\n',B.R2(idx));

        fprintf('Absolute R2 difference: %.16g\n', ...
            D(idx));

    end


    %% 5.5. R2 agreement for identical lambda selections

    Dsame = D(~DifferentLambda);

    if ~isempty(Dsame)

        SameLambdaMaxAbs(c) = max(Dsame);

        SameLambdaMeanAbs(c) = mean(Dsame);

        SameLambdaRMSE(c) = sqrt(mean(Dsame.^2));

    else

        SameLambdaMaxAbs(c) = NaN;
        SameLambdaMeanAbs(c) = NaN;
        SameLambdaRMSE(c) = NaN;

    end

    fprintf('\nAmong identical lambda selections:\n');

    fprintf('Maximum absolute R2 difference: %.16g\n', ...
        SameLambdaMaxAbs(c));

    fprintf('Mean absolute R2 difference: %.16g\n', ...
        SameLambdaMeanAbs(c));

    fprintf('R2 RMSE: %.16g\n', ...
        SameLambdaRMSE(c));

    clear A B N R L D Dsame DifferentLambda Indices;

end


%% 6. Configuration-specific summary

DifferentLambdaCount = NumValues-LambdaExact;

Summary = table( ...
    Names,NumValues, ...
    R2Exact,R2MaxAbs,R2MeanAbs,R2RMSE, ...
    LambdaExact,DifferentLambdaCount,LambdaMaxAbs, ...
    SameLambdaMaxAbs,SameLambdaMeanAbs,SameLambdaRMSE);

fprintf('\n========================================\n');
fprintf('Configuration-specific summary\n');
fprintf('========================================\n');

disp(Summary);


%% 7. Global comparison

TotalValues = sum(NumValues);

assert(TotalValues == 4108800);

GlobalR2Exact = sum(R2Exact);

GlobalR2MaxAbs = max(R2MaxAbs);

GlobalR2MeanAbs = ...
    sum(NumValues.*R2MeanAbs)/TotalValues;

GlobalR2RMSE = sqrt( ...
    sum(NumValues.*R2RMSE.^2)/TotalValues);

GlobalLambdaExact = sum(LambdaExact);

GlobalLambdaMaxAbs = max(LambdaMaxAbs);

fprintf('\n========================================\n');
fprintf('Global Layer 4 comparison\n');
fprintf('========================================\n');

fprintf('Configurations: %d\n',NumConfigurations);

fprintf('Prediction values: %d\n',TotalValues);

fprintf('\nR2:\n');

fprintf('Exact matches: %d/%d (%.9f%%)\n', ...
    GlobalR2Exact,TotalValues, ...
    100*GlobalR2Exact/TotalValues);

fprintf('Maximum absolute difference: %.16g\n', ...
    GlobalR2MaxAbs);

fprintf('Mean absolute difference: %.16g\n', ...
    GlobalR2MeanAbs);

fprintf('RMSE: %.16g\n',GlobalR2RMSE);

fprintf('\nLambda:\n');

fprintf('Exact matches: %d/%d (%.9f%%)\n', ...
    GlobalLambdaExact,TotalValues, ...
    100*GlobalLambdaExact/TotalValues);

fprintf('Different selections: %d\n', ...
    TotalValues-GlobalLambdaExact);

fprintf('Maximum absolute difference: %.16g\n', ...
    GlobalLambdaMaxAbs);


%% 8. Global R2 agreement for identical lambdas

Valid = LambdaExact > 0;

TotalSameLambda = sum(LambdaExact);

if TotalSameLambda > 0

    GlobalSameLambdaMaxAbs = ...
        max(SameLambdaMaxAbs(Valid));

    GlobalSameLambdaMeanAbs = ...
        sum(LambdaExact(Valid).* ...
        SameLambdaMeanAbs(Valid))/TotalSameLambda;

    GlobalSameLambdaRMSE = sqrt( ...
        sum(LambdaExact(Valid).* ...
        SameLambdaRMSE(Valid).^2)/TotalSameLambda);

    fprintf('\nAmong identical lambda selections:\n');

    fprintf('Maximum absolute R2 difference: %.16g\n', ...
        GlobalSameLambdaMaxAbs);

    fprintf('Mean absolute R2 difference: %.16g\n', ...
        GlobalSameLambdaMeanAbs);

    fprintf('R2 RMSE: %.16g\n', ...
        GlobalSameLambdaRMSE);

end


%% 9. Reference configuration

fprintf('\n========================================\n');
fprintf('Raw NFD reference (separate comparison)\n');
fprintf('========================================\n');

A = H.Prediction.Raw;

File = fullfile(ReproducedDir, ...
    'Paper3_Property_NormalizedFiberDensity.mat');

N = load(File,'Results');

B = N.Results;

assert(isequal(A.KValues(:),B.KValues(:)));

assert(all(B.Completed(:)));

fprintf('\nReference R2:\n');

PrintComparison(CompareArrays(A.R2,B.R2));

fprintf('\nReference lambda:\n');

PrintComparison(CompareArrays( ...
    A.LambdaOpt,B.LambdaOpt));

fprintf('\nAll metadata and completion checks passed.\n');


%% Local functions

function Out = CompareArrays(A,B)

    assert(isequal(size(A),size(B)));

    assert(isreal(A) && isreal(B));

    assert(all(isfinite(A(:))));
    assert(all(isfinite(B(:))));

    A = double(A(:));
    B = double(B(:));

    D = abs(A-B);

    Out.N = numel(A);

    Out.Exact = nnz(A == B);

    Out.MaxAbs = max(D);

    Out.MeanAbs = mean(D);

    Out.RMSE = sqrt(mean(D.^2));

end


function PrintComparison(Out)

    fprintf('Exact matches: %d/%d (%.9f%%)\n', ...
        Out.Exact,Out.N,100*Out.Exact/Out.N);

    fprintf('Maximum absolute difference: %.16g\n', ...
        Out.MaxAbs);

    fprintf('Mean absolute difference: %.16g\n', ...
        Out.MeanAbs);

    fprintf('RMSE: %.16g\n',Out.RMSE);

end