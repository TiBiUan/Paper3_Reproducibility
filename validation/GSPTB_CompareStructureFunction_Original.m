function Out = GSPTB_CompareStructureFunction_Original(UBase, UAlt, KValues, FCBase, FCAlt, Opts)
% GSPTB_CompareStructureFunction
% Compare spectral bases and filtered functional connectivity for Layers 2-5.
%
% INPUTS
%   UBase       : 1 x N cell arrays; each entry R x R real orthonormal basis.
%   UAlt        : N x C cell array, with C the number of conditions.
%   KValues     : vector of integer low-pass retained-mode counts, 1..R.
%   FCBase,FCAlt: optional numeric arrays [R,R,N,Session,Direction,K,Condition]
%                 OR [] if only structural outputs are required.
%                 The arrays must use identical subjects, sessions, directions,
%                 K order and conditions. Baseline may have Condition=1, which
%                 is implicitly replicated against alternative conditions.
%   Opts        : optional struct:
%       .ConditionNames : cellstr labels for alternatives
%       .CheckOrthonormality : true (default)
%       .OrthTolerance : 1e-7
%       .FCMask : 'offdiag' (default) or 'full'
%       .ComputeHungarian : true (default); requires matchpairs (Statistics Toolbox)
%       .ComputeHighProjector : true (default)
%
% OUTPUTS
%   .Hungarian          [N x C] mean optimal squared basis overlap
%   .ProjectorLow       [N x K x C] normalized overlap of low-pass projectors
%   .ProjectorHigh      [N x K x C] normalized overlap of high-pass projectors
%   .ProjectorLowDistance, .ProjectorHighDistance = 1 - similarity
%   .FCSimilarity       [N x Session x Direction x K x C] Pearson FC similarity
%   .FCDistance         1 - FC similarity (range [0,2])
%   .KValues, .ConditionNames
%
% NOTE: This interface accepts one alternative basis per subject/condition.
% To compare several alternatives, UAlt can be an N x C cell array. UBase
% must be N x 1 (or 1 x N) and is shared across conditions.
%
% MATLAB R2025b-compatible. No parallel toolbox required.

    if nargin < 4, FCBase = []; end
    if nargin < 5, FCAlt = []; end
    if nargin < 6 || isempty(Opts), Opts = struct; end

    Opts = setdefault(Opts,'CheckOrthonormality',true);
    Opts = setdefault(Opts,'OrthTolerance',1e-7);
    Opts = setdefault(Opts,'FCMask','offdiag');
    Opts = setdefault(Opts,'ComputeHungarian',true);
    Opts = setdefault(Opts,'ComputeHighProjector',true);
    
    assert(iscell(UBase) && iscell(UAlt),'Basis inputs must be cell arrays.');

    UBase = UBase(:);

    % Number of subjects
    N = numel(UBase);

    assert(size(UAlt,1)==N || (N==1 && isvector(UAlt)), ...
        'UAlt must have N rows (subjects) and C columns (conditions).');

    if N==1 && isvector(UAlt), UAlt=reshape(UAlt,1,[]); end

    % Number of conditions to compare to the original
    C = size(UAlt,2);

    % Number of brain regions
    R = size(UBase{1},1);

    % Candidate K values at which to operate
    KValues = double(KValues(:)');

    assert(all(KValues==round(KValues)) && all(KValues>=1) && all(KValues<=R), ...
        'KValues must be integer retained-mode counts between 1 and R.');
    assert(numel(unique(KValues))==numel(KValues),'KValues must be unique.');

    % Number of candidate K values
    NK = numel(KValues);

    if isfield(Opts,'ConditionNames')
        names=Opts.ConditionNames;
        assert(numel(names)==C,'ConditionNames must have C elements.');
    else
        names=arrayfun(@(c)sprintf('Condition%d',c),1:C,'UniformOutput',false);
    end
    
    % Initializes the outputs
    Out = struct;
    Out.KValues=KValues;
    Out.ConditionNames=names;
    Out.Hungarian=nan(N,C,R);
    Out.ProjectorLow=nan(N,NK,C);
    Out.ProjectorHigh=nan(N,NK,C);
    
    % Same process for each subject at hand...
    for n=1:N

        % Gets a double-format copy of the current subject's harmonic basis
        % and checks it
        U0=double(UBase{n});
        validateBasis(U0,R,Opts,n,0);

        % Same for all conditions to compare to
        for c=1:C

            % Gets the harmonic basis of interest and checks it
            U1=double(UAlt{n,c});
            validateBasis(U1,R,Opts,n,c);

            % Transfer matrix W
            W=abs(U0'*U1).^2;

            if Opts.ComputeHungarian
                if exist('matchpairs','file')~=2
                    error(['Hungarian matching requires matchpairs (Statistics and Machine ' ...
                           'Learning Toolbox). Set ComputeHungarian=false to omit it.']);
                end
                
                % Finds the optimal matching based on 1 - similarity 
                pairs=matchpairs(1-W,1e6); % minimize cost = maximize squared overlap
                
                % Checks the dimensionality
                assert(size(pairs,1)==R,'Incomplete harmonic assignment.');

                % Converts the results into index format
                idx=sub2ind([R,R],pairs(:,1),pairs(:,2));

                % Keeps track of the mean similarity between matched pairs
                % as a measure of "structural similarity"
                Out.Hungarian(n,c,:)=W(idx);
            end

            % Prefix sum over squared overlaps: ||U0(:,1:K)' U1(:,1:K)||_F^2
            P=cumsum(cumsum(W,1),2);

            % Sum of all elements
            total=sum(W(:));

            rowPrefix=cumsum(sum(W,2));
            colPrefix=cumsum(sum(W,1));

            % Same process across all candidate K values
            for k=1:NK

                % Current K
                kk=KValues(k);

                % Computes the projector
                low=P(kk,kk)/kk;
                Out.ProjectorLow(n,k,c)=min(1,max(0,low));

                if Opts.ComputeHighProjector && kk<R
                    
                    % Overlap between complementary subspaces (indices K+1:R)
                    highNumer=total-rowPrefix(kk)-colPrefix(kk)+P(kk,kk);
                    Out.ProjectorHigh(n,k,c)=min(1,max(0,highNumer/(R-kk)));
                end
            end
        end
    end

    % From projector to projector distance
    Out.ProjectorLowDistance=1-Out.ProjectorLow;
    Out.ProjectorHighDistance=1-Out.ProjectorHigh;
    
    Out.FCSimilarity=[];
    Out.FCDistance=[];

    % Below, we compute "function" similarity
    if xor(isempty(FCBase),isempty(FCAlt))
        error('Provide both FCBase and FCAlt, or neither.');
    end

    if ~isempty(FCBase)
        
        sz0=size(FCBase); sz1=size(FCAlt);

        sz0(end+1:7)=1; sz1(end+1:7)=1;

        % Checks the dimensionality of the inputs
        assert(all(sz0(1:6)==sz1(1:6)) && sz0(7)==1 && sz1(7)==C, ...
            'FC dimensions must be [R,R,N,Session,Direction,K,Condition], baseline C=1.');
        
        assert(sz0(1)==R && sz0(2)==R && sz0(3)==N && sz0(6)==NK, ...
            'FC arrays do not match basis dimensions or KValues.');
        
        % Sets the mask to consider for computations
        if strcmpi(Opts.FCMask,'offdiag')
            mask=triu(true(R),1);
        elseif strcmpi(Opts.FCMask,'full')
            mask=triu(true(R),0);
        else
            error('FCMask must be offdiag or full!');
        end

        % Number of sessions and number of directions
        ns=sz0(4); nd=sz0(5);

        Out.FCSimilarity=nan(N,ns,nd,NK,C);

        for n=1:N
            for s=1:ns
                for d=1:nd
                    for k=1:NK

                        % Samples the reference FC for subject n, session
                        % s, direction d, K value k
                        F0=double(FCBase(:,:,n,s,d,k,1));

                        % Vectorizes it
                        v0=F0(mask);

                        % Same across conditions to compare to
                        for c=1:C

                            % Gets and vectorizes
                            F1=double(FCAlt(:,:,n,s,d,k,c));
                            v1=F1(mask);

                            % Checks how many valid (finite) values
                            valid=isfinite(v0)&isfinite(v1);

                            % No computations if not enough values are
                            % present
                            if nnz(valid)<3, continue; end

                            % Else, computes correlation
                            a=v0(valid); b=v1(valid);
                            a=a-mean(a); b=b-mean(b);
                            den=sqrt(sum(a.^2)*sum(b.^2));
                            
                            if den>0
                                Out.FCSimilarity(n,s,d,k,c)=max(-1,min(1,sum(a.*b)/den));
                            end
                        end
                    end
                end
            end
        end

        % Converts from similarity to distance
        Out.FCDistance=1-Out.FCSimilarity;
    end
end

function Opts=setdefault(Opts,name,value)
    if ~isfield(Opts,name), Opts.(name)=value; end
end

% Checks that a harmonic basis is real-valued, finite and of correct size;
% also checks orthonormality is explicitly asked
function validateBasis(U,R,Opts,n,c)
    
    assert(isequal(size(U),[R,R]) && isreal(U) && all(isfinite(U(:))), ...
        'Invalid basis for subject %d condition %d.',n,c);
    
    if Opts.CheckOrthonormality
        err=norm(U'*U-eye(R),'fro')/sqrt(R);
        assert(err<=Opts.OrthTolerance, ...
            'Basis is not orthonormal: subject %d condition %d (error %.3g).',n,c,err);
    end
end
