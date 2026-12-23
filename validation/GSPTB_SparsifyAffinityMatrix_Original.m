function [Ws,Info] = GSPTB_SparsifyAffinityMatrix_Original(W,Density,Method)
% GSPTB_SparsifyAffinityMatrix  Sparsify an undirected affinity matrix.
%
%   Ws = GSPTB_SparsifyAffinityMatrix(W,Density)
%   [Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,Density,Method)
%
%   INPUTS
%   W       : N-by-N symmetric, nonnegative affinity matrix.
%   Density : Target fraction of possible undirected edges, in [0,1].
%   Method  : 'global' (default), 'knn', or 'mst'.
%
%   METHODS
%   'global' : Retain the globally strongest positive edges.
%   'knn'    : Retain k strongest positive neighbors per node, then
%              symmetrize using the union of selected edges. Select k
%              to minimize the difference from the target density.
%   'mst'    : Construct a maximum spanning tree of positive edges,
%              then add the strongest remaining edges to target density.
%
%   All methods preserve original edge weights and set the diagonal
%   to zero. Edge ties are resolved deterministically by index.
%
%   MST requires a connected positive-weight input graph.
%   If target density is below spanning-tree density, an error occurs.
%
%   OUTPUTS
%   Ws      : Sparsified symmetric affinity matrix.
%   Info    : Structure with graph statistics.

% Global method by default if none provided
if nargin < 3 || isempty(Method)
    Method = 'global';
end

% Checks that the connectivity matrix has expected properties
validateattributes(W,{'numeric'}, ...
    {'2d','square','real','finite','nonnegative'},mfilename,'W');

% Checks we provide a reasonable density
validateattributes(Density,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1},mfilename,'Density');

% We get a double-precision array for our matrix
W = double(W);

% n = number of regions
n = size(W,1);

assert(n >= 2,'W must contain at least two nodes.');

% Ensures that the matrix is symmetric with predefined tolerance
tol = 1e-10*max(1,max(abs(W(:))));

assert(max(abs(W-W.'),[],'all') <= tol, ...
    'W must be symmetric.');

% Makes it exactly symmetric to be sure
W = (W+W.')/2;

% Diagonal elements set to zero
W(1:n+1:end) = 0;

% Lowercase method names
Method = lower(char(Method));

% All upper triangular edge values are extracted into "weights"
mask = triu(true(n),1);
indices = find(mask);
weights = W(indices);

% Max possible number of edges
numPossible = numel(indices);

% Requested number
numRequested = round(Density*numPossible);

% mask for positive-valued edges (to discard zero-valued ones)
positive = weights > 0;

% Only focuses on these weights
candidateIndices = indices(positive);
candidateWeights = weights(positive);

% Sort positive edges by descending weight, then ascending index
% This means that if weights are equal, the index is the follow-up
% criterion to establish their ordering (lower index first). This is an
% arbitrary criterion ensuring reproducibility
[~,order] = sortrows([-candidateWeights,double(candidateIndices)],[1 2]);

% Sorted indices
sortedIndices = candidateIndices(order);

switch Method

    % If global...
    case 'global'

        % We want to keep the requested amount of edges, but it may be that
        % we have less, so we keep as many as we can
        numKeep = min(numRequested,numel(sortedIndices));

        % Indices of retained edges
        keep = sortedIndices(1:numKeep);

        kSelected = NaN;

    % If knn...
    case 'knn'

        % Sort each row by descending affinity
        % Zero entries are never selected
        [~,neighborOrder] = sort(W,2,'descend');

        % Evaluate k from 0 to n-1 and select closest density
        bestDifference = Inf;
        bestMask = false(n);
        kSelected = 0;

        % We gradually increase the candidate amount of neighbours per node
        for k = 0:n-1

            % We start with a fully false matrix
            directed = false(n);

            % If we consider minimum one neighbor...
            if k > 0

                % For each row, we select the top k neighbours, make sure
                % we remove null values, and set the remaining connections
                % to true in directed
                for i = 1:n
                    neighbors = neighborOrder(i,1:k);
                    neighbors = neighbors(W(i,neighbors)>0);
                    directed(i,neighbors) = true;
                end
            end

            % We want to make sure that if (2,3) is retained, (3,2) is also
            % retained
            undirected = directed | directed.';
            undirected(1:n+1:end) = false;

            % We compute how many connections are obtained this way
            % compared to the possible amount
            achieved = nnz(triu(undirected,1))/numPossible;

            % We get the difference
            difference = abs(achieved-Density);

            % If the difference tops our current one, then we keep track of
            % the new optimum
            if difference < bestDifference
                bestDifference = difference;
                bestMask = undirected;
                kSelected = k;
            end
        end

        % We have the resulting indices in keep
        keep = find(triu(bestMask,1));

    % If mst...
    case 'mst'

        % Minimal tree density
        minTreeDensity = (n-1)/numPossible;

        % We must request more edges than n-1, the size of the maximum
        % spanning tree
        assert(numRequested >= n-1, ...
            ['Target density is below the minimum required ' ...
             'for a spanning tree (%.4f).'],minTreeDensity);

        % Creates a graph representation from W
        G = graph(W);

        % We need a fully connected graph
        assert(max(conncomp(G)) == 1, ...
            'Positive-weight affinity graph is disconnected.');

        % We create a graph between all our regions, where the weights are
        % negative-valued versions of the original connectivity values
        [ii,jj,vv] = find(triu(W,1));
        Gneg = graph(ii,jj,-vv,n);

        % Finding the minimum spanning tree for this graph, is equivalent
        % to finding the maximum spanning tree for the original
        % connectivity matrix
        T = minspantree(Gneg);

        % Finds the indices (rows and columns) of the connections
        [ti,tj] = find(triu(adjacency(T),1));

        % Finds the corresponding "matrix version" indices
        treeIndices = sub2ind([n n],ti,tj);

        % We fill in an n x n matrix with the retaining connections as true
        selected = false(n);
        selected(treeIndices) = true;

        % We make sure we also retain the symmetrical pairs
        selected = selected | selected.';

        % By definition, we have numRemaining edges left to fill
        numRemaining = numRequested-(n-1);

        % The remaining indices are those from sortedIndices that are not
        % in treeIndices; they have already been ordered in descending
        % weight order
        remaining = sortedIndices(~ismember(sortedIndices,treeIndices));

        % We add either numRemaining, or as many as we can
        extra = remaining(1:min(numRemaining,numel(remaining)));

        % Final set of kept indices
        keep = [treeIndices;extra(:)];

        kSelected = NaN;

    otherwise
        error('Unknown sparsification method: %s',Method);
end

% We now create our output matrix with only the weights with the indices
% recorded in keep
Ws = zeros(n);
Ws(keep) = W(keep);

% Ensures we also get the lower diagonal (i.e., symmetric Ws)
Ws = Ws+Ws.';

% Graph statistics
Gout = graph(Ws);

% Components and degrees
components = conncomp(Gout);
degrees = degree(Gout);

% Actual number of retained connections
numRetained = nnz(triu(Ws,1));

% Fills the output structure
Info = struct( ...
    'Method',Method, ...
    'RequestedDensity',Density, ...
    'AchievedDensity',numRetained/numPossible, ...
    'NumRetained',numRetained, ...
    'NumPossible',numPossible, ...
    'NumComponents',max(components), ...
    'NumIsolated',sum(degrees==0), ...
    'MinDegree',min(degrees), ...
    'MaxDegree',max(degrees), ...
    'MeanDegree',mean(degrees), ...
    'K',kSelected);
end
