function [Results,OuterPredictions] = ...
    GSPTB_KernelRidgeRegression_MultiTarget( ...
    Ker,B,PredOpts,OuterIndex)
% GSPTB_KernelRidgeRegression_MultiTarget - Perform
% nested kernel ridge regression for multiple behavioral
% targets.
%
% Syntax:
%   Results = GSPTB_KernelRidgeRegression_MultiTarget( ...
%       Ker,B,PredOpts)
%
%   Results = GSPTB_KernelRidgeRegression_MultiTarget( ...
%       Ker,B,PredOpts,OuterIndex)
%
%   [Results,OuterPredictions] = ...
%       GSPTB_KernelRidgeRegression_MultiTarget( ...
%       Ker,B,PredOpts,OuterIndex)
%
% Description:
%   Performs nested cross-validation for kernel ridge
%   regression using predefined participant partitions.
%
%   Inner cross-validation selects a target-specific
%   regularization parameter by maximizing the mean
%   unadjusted coefficient of determination across
%   inner validation folds.
%
%   Eigendecompositions of inner training kernels are
%   shared across behavioral targets and regularization
%   values to reduce computational costs.
%
%   Final models are fitted using the complete outer
%   training sets and evaluated on held-out participants.
%
% Inputs:
%   Ker      - S-by-S subject similarity kernel, where
%              S is the number of participants.
%              Real, finite and symmetric within
%              numerical precision.
%
%   B        - S-by-T behavioral target matrix, where
%              T is the number of behavioral targets.
%              Real and finite.
%
%   PredOpts - Scalar structure containing:
%
%       Lambda
%           Vector of strictly positive regularization
%           parameters.
%
%       NumOuterSplits
%           Number of outer cross-validation splits.
%
%       NumInnerFolds
%           Number of inner cross-validation folds.
%
%       Splits
%           Predefined prediction partition structure
%           containing the fields:
%
%               tt      - Outer training indices.
%               leftout - Outer test indices.
%               train   - Inner training indices.
%               test    - Inner validation indices.
%
%           All indices refer to participant positions
%           within Ker and B.
%
%       Covariate
%           S-by-P matrix of evaluation covariates,
%           where P is the number of covariates.
%
%       IncludeIntercept
%           Optional logical scalar controlling
%           intercept inclusion during covariate
%           residualization.
%
%           Default: false.
%
%   OuterIndex - Optional scalar identifying a single
%                outer split to process.
%
%                Default: all outer splits.
%
% Outputs:
%   Results - Structure containing:
%
%       R2
%           NumOuterSplits-by-T matrix of unadjusted
%           coefficients of determination.
%
%       R2_Cova
%           NumOuterSplits-by-T matrix of covariate-
%           adjusted coefficients of determination.
%
%       LambdaOpt
%           NumOuterSplits-by-T matrix of selected
%           regularization parameters.
%
%   OuterPredictions - Optional NumOuterSplits-by-1
%                      cell array containing held-out
%                      predictions for all targets.
%
%                      Rows within each prediction
%                      matrix follow the corresponding
%                      outer test participant ordering.
%
% Notes:
%   - All numerical computations use double precision.
%   - Prediction partitions must be validated upstream.
%     Family-aware partitioning is not performed here.
%   - Inner training kernels are symmetrized before
%     eigendecomposition, as in the original pipeline.
%   - Outer training kernels are used unchanged.
%   - Regularization is implemented as K + lambda*I.
%   - No kernel centering, behavioral standardization
%     or model intercept is introduced.
%   - Inner validation scores are averaged with equal
%     weight across folds.
%   - Ties in regularization selection are resolved
%     using the first maximum in the supplied grid.
%   - Covariate adjustment is applied only during
%     outer evaluation and does not affect model fitting
%     or regularization selection.
%   - Constant inner validation targets are rejected.
%   - When processing a single outer split, unprocessed
%     result rows remain NaN and corresponding prediction
%     cells remain empty.
%
% Dependencies:
%   GSPTB_ComputeR2
%   GSPTB_ComputeR2_Covariate
%
% See also:
%   GSPTB_CreateBehavioralPredictionSplits,
%   GSPTB_CreateInnerPredictionSplits,
%   GSPTB_LoadPredictionSplits



    %% 1. Input validation


    %% 1.1. Kernel and behavioral targets

    validateattributes(Ker,{'single','double'}, ...
        {'2d','square','nonempty','real','finite'}, ...
        mfilename,'Ker');

    validateattributes(B,{'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'B');

    [S,T] = size(B);

    assert(S >= 2, ...
        'At least two participants are required.');

    assert(isequal(size(Ker),[S,S]), ...
        'Kernel and behavioral dimensions do not match.');

    % Check kernel symmetry without modifying its values.
    if isa(Ker,'single')

        SymmetryTolerance = 1e-6;

    else

        SymmetryTolerance = 1e-12;
    end

    Ker = double(Ker);

    B = double(B);

    SymmetryError = norm(Ker-Ker','fro') / ...
        max(norm(Ker,'fro'),eps);

    assert(SymmetryError <= SymmetryTolerance, ...
        'The subject similarity kernel is not symmetric.');



    %% 1.2. Prediction options

    assert(isstruct(PredOpts) && isscalar(PredOpts), ...
        'PredOpts must be a scalar structure.');

    RequiredFields = { ...
        'Lambda', ...
        'NumOuterSplits', ...
        'NumInnerFolds', ...
        'Splits', ...
        'Covariate'};

    assert(all(isfield(PredOpts,RequiredFields)), ...
        'PredOpts is missing required fields.');

    validateattributes(PredOpts.Lambda, ...
        {'single','double'}, ...
        {'vector','nonempty','real','finite','positive'}, ...
        mfilename,'PredOpts.Lambda');

    validateattributes(PredOpts.NumOuterSplits, ...
        {'numeric'}, ...
        {'scalar','real','finite','integer','positive'}, ...
        mfilename,'PredOpts.NumOuterSplits');

    validateattributes(PredOpts.NumInnerFolds, ...
        {'numeric'}, ...
        {'scalar','real','finite','integer','>=',2}, ...
        mfilename,'PredOpts.NumInnerFolds');

    Lambda = double(PredOpts.Lambda(:)');

    NumLambda = numel(Lambda);

    NumOuter = double(PredOpts.NumOuterSplits);

    NumInner = double(PredOpts.NumInnerFolds);



    %% 1.3. Covariate options

    validateattributes(PredOpts.Covariate, ...
        {'single','double'}, ...
        {'2d','nonempty','real','finite'}, ...
        mfilename,'PredOpts.Covariate');

    assert(size(PredOpts.Covariate,1) == S, ...
        'Covariate rows must match the participant count.');

    Covariate = double(PredOpts.Covariate);

    % Preserve the historical no-intercept convention.
    if isfield(PredOpts,'IncludeIntercept')

        IncludeIntercept = PredOpts.IncludeIntercept;

        validateattributes(IncludeIntercept,{'logical'}, ...
            {'scalar'},mfilename,'IncludeIntercept');

    else

        IncludeIntercept = false;
    end



    %% 1.4. Prediction partition structure

    Splits = PredOpts.Splits;

    assert(isstruct(Splits) && isscalar(Splits), ...
        'Splits must be a scalar structure.');

    SplitFields = {'tt','leftout','train','test'};

    assert(all(isfield(Splits,SplitFields)), ...
        'Splits is missing required fields.');

    % Check the partition container dimensions.
    % Detailed participant and family checks are
    % performed upstream.
    for f = 1:numel(SplitFields)

        Values = Splits.(SplitFields{f});

        assert(iscell(Values) && isvector(Values) && ...
            numel(Values) == NumOuter, ...
            'Unexpected outer partition dimensions.');
    end



    %% 1.5. Outer split selection

    if nargin < 4 || isempty(OuterIndex)

        OuterIndices = 1:NumOuter;

    else

        validateattributes(OuterIndex,{'numeric'}, ...
            {'scalar','real','finite','integer', ...
            '>=',1,'<=',NumOuter}, ...
            mfilename,'OuterIndex');

        OuterIndices = OuterIndex;
    end



    %% 2. Initialize outputs

    R2 = nan(NumOuter,T);

    R2_Cova = nan(NumOuter,T);

    LambdaOpt = nan(NumOuter,T);

    % Store held-out predictions only when requested.
    StorePredictions = nargout > 1;

    OuterPredictions = [];

    if StorePredictions

        OuterPredictions = cell(NumOuter,1);
    end



    %% 3. Nested cross-validation

    for no = OuterIndices


        %% 3.1. Outer participant partitions

        idx_tt = Splits.tt{no};

        idx_val = Splits.leftout{no};

        assert(iscell(Splits.train{no}) && ...
            iscell(Splits.test{no}) && ...
            numel(Splits.train{no}) == NumInner && ...
            numel(Splits.test{no}) == NumInner, ...
            'Unexpected inner partition dimensions.');

        R2_Inner = nan(NumInner,NumLambda,T);



        %% 3.2. Inner cross-validation

        for ni = 1:NumInner

            % Retrieve inner training and validation
            % participants.
            idx_train = Splits.train{no}{ni};

            idx_test = Splits.test{no}{ni};

            % Extract kernel and behavioral subsets.
            K_train = Ker(idx_train,idx_train);

            K_test = Ker(idx_test,idx_train);

            B_train = B(idx_train,:);

            B_test = B(idx_test,:);

            assert(size(B_test,1) >= 2, ...
                'Insufficient inner validation observations.');

            % Share the eigendecomposition across all
            % behavioral targets.
            K_train = (K_train+K_train')/2;

            [V,D] = eig(K_train,'vector');

            % Check the regularized eigenvalues.
            % Do not clip negative kernel eigenvalues.
            RegularizedEigenvalues = D+Lambda;

            assert(all(isfinite(RegularizedEigenvalues(:))), ...
                'Nonfinite regularized kernel eigenvalues.');

            assert(all(RegularizedEigenvalues(:) ~= 0), ...
                'A regularized inner kernel is singular.');

            % Project behavioral targets and the
            % validation kernel into the eigenbasis.
            VB = V'*B_train;

            KV = K_test*V;

            % Evaluate all regularization values
            % independently for each behavioral target.
            for t = 1:T

                Actual = B_test(:,t);

                assert(~all(Actual == Actual(1)), ...
                    'A constant inner validation target was found.');

                % Preserve the historical vectorized
                % regularization evaluation.
                Coeff = VB(:,t)./RegularizedEigenvalues;

                Predictions = KV*Coeff;

                % Compute unadjusted R2 for every
                % candidate regularization parameter.
                SS_res = sum((Predictions-Actual).^2,1);

                SS_tot = sum((Actual-mean(Actual)).^2);

                assert(isfinite(SS_tot) && SS_tot > 0, ...
                    'Invalid inner validation target variance.');

                Scores = 1-SS_res/SS_tot;

                assert(all(isfinite(Scores)), ...
                    'Nonfinite inner validation scores.');

                R2_Inner(ni,:,t) = Scores;
            end
        end



        %% 3.3. Target-specific regularization selection

        for t = 1:T

            MeanR2 = mean(R2_Inner(:,:,t),1);

            [~,idx_best] = max(MeanR2);

            LambdaOpt(no,t) = Lambda(idx_best);
        end



        %% 3.4. Outer model fitting

        K_tt = Ker(idx_tt,idx_tt);

        K_val = Ker(idx_val,idx_tt);

        Identity = eye(numel(idx_tt));

        if StorePredictions

            OuterPredictions{no} = ...
                nan(numel(idx_val),T);
        end

        % Fit each target using its selected
        % regularization parameter.
        for t = 1:T

            alpha = (K_tt+LambdaOpt(no,t)*Identity) ...
                \ B(idx_tt,t);

            B_pred = K_val*alpha;

            B_true = B(idx_val,t);

            assert(all(isfinite(B_pred)), ...
                'Nonfinite outer test predictions.');



            %% 3.5. Outer model evaluation

            R2(no,t) = GSPTB_ComputeR2( ...
                B_pred,B_true);

            R2_Cova(no,t) = GSPTB_ComputeR2_Covariate( ...
                B_pred,B_true,Covariate(idx_val,:), ...
                IncludeIntercept);

            % Optionally retain the actual held-out
            % predictions for subsequent analyses.
            if StorePredictions

                OuterPredictions{no}(:,t) = B_pred;
            end
        end
    end



    %% 4. Assemble results

    Results.R2 = R2;

    Results.R2_Cova = R2_Cova;

    Results.LambdaOpt = LambdaOpt;
end