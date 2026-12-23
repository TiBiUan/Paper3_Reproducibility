function [Results] = GSPTB_KernelRidgeRegression_MultiTarget_Original(Ker,B,PredOpts,OuterIndex)
% Nested KRR for multiple behavioral targets.
%
% Ker: S x S subject similarity kernel
% B:   S x T behavioral target matrix
%
% Each target has its own optimal lambda, but all targets
% share the same cross-validation splits and eigendecompositions.
% Optional OuterIndex (1-based): process only that outer split.
% Without it, all outer splits are processed as before.
% Outputs retain NumOuter x T shape (other rows NaN if restricted).

    Ker = double(Ker);
    B = double(B);
    Lambda = double(PredOpts.Lambda(:)');

    [S,T] = size(B);
    NumOuter = PredOpts.NumOuterSplits;
    NumInner = PredOpts.NumInnerFolds;
    NumLambda = numel(Lambda);

    assert(isequal(size(Ker),[S S]), ...
        'Kernel and behavioral dimensions do not match.');

    assert(all(isfinite(B(:))), ...
        'Behavioral targets contain missing or nonfinite values.');

    Splits = PredOpts.Splits;

    % Initialize outputs
    R2 = NaN(NumOuter,T);
    R2_Cova = NaN(NumOuter,T);
    LambdaOpt = NaN(NumOuter,T);

    if nargin < 4 || isempty(OuterIndex)
        OuterIndices = 1:NumOuter;
    else
        validateattributes(OuterIndex,{'numeric'}, ...
            {'scalar','integer','>=',1,'<=',NumOuter},mfilename,'OuterIndex');
        OuterIndices = OuterIndex;
    end

    for no = OuterIndices

        idx_tt = Splits.tt{no};
        idx_val = Splits.leftout{no};

        R2_Inner = NaN(NumInner,NumLambda,T);

        % Inner cross-validation
        for ni = 1:NumInner

            idx_train = Splits.train{no}{ni};
            idx_test = Splits.test{no}{ni};

            K_train = Ker(idx_train,idx_train);
            K_test = Ker(idx_test,idx_train);

            B_train = B(idx_train,:);
            B_test = B(idx_test,:);

            % Eigendecomposition shared across targets
            K_train = (K_train+K_train')/2;
            [V,D] = eig(K_train,'vector');

            % Project all behavioral targets into eigenbasis
            VB = V' * B_train;
            KV = K_test * V;

            % Evaluate all regularization values
            for t = 1:T

                Coeff = VB(:,t) ./ (D + Lambda);

                Predictions = KV * Coeff;

                SS_res = sum((Predictions-B_test(:,t)).^2,1);
                SS_tot = sum((B_test(:,t)-mean(B_test(:,t))).^2);

                R2_Inner(ni,:,t) = 1 - SS_res/SS_tot;
            end
        end

        % Select optimal lambda independently for each target
        for t = 1:T

            MeanR2 = mean(R2_Inner(:,:,t),1);
            [~,idx_best] = max(MeanR2);

            LambdaOpt(no,t) = Lambda(idx_best);
        end

        % Outer training kernel
        K_tt = Ker(idx_tt,idx_tt);
        K_val = Ker(idx_val,idx_tt);

        % Fit each target with its selected regularizer
        for t = 1:T

            alpha = (K_tt + LambdaOpt(no,t)*eye(numel(idx_tt))) ...
                \ B(idx_tt,t);

            B_pred = K_val*alpha;
            B_true = B(idx_val,t);

            R2(no,t) = GSPTB_ComputeR2(B_pred,B_true);

            R2_Cova(no,t) = GSPTB_ComputeR2_Covariate( ...
                B_pred,B_true,PredOpts.Covariate(idx_val,:));
        end
    end

    Results.R2 = R2;
    Results.R2_Cova = R2_Cova;
    Results.LambdaOpt = LambdaOpt;
end