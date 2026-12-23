function [Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,Density,Method)
% GSPTB_SparsifyAffinityMatrix - Sparsify an undirected affinity matrix.
%
% Syntax:
%   Ws = GSPTB_SparsifyAffinityMatrix(W,Density)
%
%   [Ws,Info] = GSPTB_SparsifyAffinityMatrix(W,Density,Method)
%
% Description:
%   Sparsifies a nonnegative affinity matrix at a requested
%   network density using global thresholding, k-nearest-neighbor
%   selection, or maximum spanning tree construction.
%
% Inputs:
%   W       - Square, symmetric, nonnegative affinity matrix.
%
%   Density - Target fraction of possible undirected edges,
%             between zero and one.
%
%   Method  - Sparsification procedure:
%
%             'global':
%                 Retain the globally strongest positive edges.
%
%             'knn':
%                 Retain up to k strongest positive neighbors
%                 per node and symmetrize using the union of
%                 selected edges. Select k to minimize the
%                 absolute discrepancy from the target density.
%
%             'mst':
%                 Construct a maximum spanning tree of positive
%                 edges, then add the strongest remaining
%                 positive edges to reach the target density.
%
%             Default: 'global'.
%
% Outputs:
%   Ws      - Symmetric, nonnegative sparsified affinity matrix
%             with zero diagonal, returned in double precision.
%
%   Info    - Structure containing graph diagnostics:
%
%             Method           - Selected sparsification method.
%             RequestedDensity - Target network density.
%             AchievedDensity  - Actual network density.
%             NumRetained      - Number of retained edges.
%             NumPossible      - Number of possible edges.
%             NumComponents    - Number of connected components.
%             NumIsolated      - Number of isolated nodes.
%             MinDegree        - Minimum node degree.
%             MaxDegree        - Maximum node degree.
%             MeanDegree       - Mean node degree.
%             K                - Selected k for kNN; NaN otherwise.
%
% Notes:
%   - The input matrix is converted to double precision,
%     symmetrized within a numerical tolerance, and assigned
%     zero diagonal entries before sparsification.
%   - All methods preserve the retained affinity weights
%     after input preparation.
%   - Only strictly positive edges can be retained.
%   - For global and MST sparsification, the requested edge
%     count is obtained by rounding the target density times
%     the number of possible undirected edges.
%   - Global and MST sparsification retain fewer edges than
%     requested if insufficient positive edges are available.
%   - kNN sparsification does not necessarily achieve the
%     requested density exactly. The degree of a node may
%     exceed k after symmetrization.
%   - For kNN, the smallest k is retained when multiple
%     candidates yield exactly the same density discrepancy.
%   - Global and kNN sparsification do not guarantee graph
%     connectivity.
%   - MST sparsification requires a connected positive-weight
%     input graph and a rounded requested edge count of at
%     least N-1, where N is the number of nodes.
%   - Global edge ranking and the addition of edges after MST
%     construction resolve equal weights by ascending MATLAB
%     linear index.
%   - kNN neighbor ordering follows MATLAB's stable row-wise
%     sorting. Spanning tree selection follows MATLAB's
%     minspantree implementation.



    %% 1. Input validation and preparation

    % Default sparsification method.
    if nargin < 3 || isempty(Method)

        Method = 'global';
    end

    % Validate the affinity matrix.
    validateattributes(W,{'numeric'}, ...
        {'2d','square','real','finite','nonnegative'}, ...
        mfilename,'W');

    % Validate the requested density.
    validateattributes(Density,{'numeric'}, ...
        {'scalar','real','finite','>=',0,'<=',1}, ...
        mfilename,'Density');

    % Convert to double precision.
    W = double(W);

    n = size(W,1);

    assert(n >= 2,'W must contain at least two nodes.');

    % Verify symmetry within a numerical tolerance.
    tol = 1e-10*max(1,max(abs(W(:))));

    assert(max(abs(W-W.'),[],'all') <= tol, ...
        'W must be symmetric.');

    % Enforce exact symmetry and remove self-connections.
    W = (W+W.')/2;

    W(1:n+1:end) = 0;

    % Standardize the method name.
    Method = lower(char(Method));



    %% 2. Positive edge identification and ordering

    % Extract unique undirected edges.
    mask = triu(true(n),1);

    indices = find(mask);

    weights = W(indices);

    % Compute possible and requested edge counts.
    numPossible = numel(indices);

    numRequested = round(Density*numPossible);

    % Identify strictly positive edges.
    positive = weights > 0;

    candidateIndices = indices(positive);

    candidateWeights = weights(positive);

    % Sort by descending weight, then ascending linear index.
    [~,order] = sortrows( ...
        [-candidateWeights,double(candidateIndices)],[1 2]);

    sortedIndices = candidateIndices(order);



    %% 3. Sparsification

    switch Method

        case 'global'

            % Retain the strongest available positive edges.
            numKeep = min(numRequested,numel(sortedIndices));

            keep = sortedIndices(1:numKeep);

            kSelected = NaN;

        case 'knn'

            % Sort neighbors by descending affinity.
            [~,neighborOrder] = sort(W,2,'descend');

            % Initialize the exhaustive search over k.
            bestDifference = Inf;

            bestMask = false(n);

            kSelected = 0;

            for k = 0:n-1

                % Initialize directed neighbor selections.
                directed = false(n);

                if k > 0

                    % Retain up to k positive neighbors per node.
                    for i = 1:n

                        neighbors = neighborOrder(i,1:k);

                        neighbors = neighbors(W(i,neighbors)>0);

                        directed(i,neighbors) = true;
                    end
                end

                % Symmetrize using the union of selections.
                undirected = directed | directed.';

                undirected(1:n+1:end) = false;

                % Compute the achieved density.
                achieved = nnz(triu(undirected,1))/numPossible;

                difference = abs(achieved-Density);

                % Update only for a strictly smaller discrepancy.
                if difference < bestDifference

                    bestDifference = difference;

                    bestMask = undirected;

                    kSelected = k;
                end
            end

            % Extract retained undirected edges.
            keep = find(triu(bestMask,1));

        case 'mst'

            % Minimum density of a spanning tree.
            minTreeDensity = (n-1)/numPossible;

            % Verify feasibility of the requested edge count.
            assert(numRequested >= n-1, ...
                ['Target density is below the minimum required ' ...
                 'for a spanning tree (%.4f).'],minTreeDensity);

            % Verify connectivity of the positive-weight graph.
            G = graph(W);

            assert(max(conncomp(G)) == 1, ...
                'Positive-weight affinity graph is disconnected.');

            % Construct a graph with negated edge weights.
            [ii,jj,vv] = find(triu(W,1));

            Gneg = graph(ii,jj,-vv,n);

            % A minimum spanning tree of negated weights
            % corresponds to a maximum spanning tree.
            T = minspantree(Gneg);

            % Extract the spanning tree edge indices.
            [ti,tj] = find(triu(adjacency(T),1));

            treeIndices = sub2ind([n n],ti,tj);

            % Determine the number of additional edges.
            numRemaining = numRequested-(n-1);

            % Identify remaining edges in descending weight order.
            remaining = sortedIndices( ...
                ~ismember(sortedIndices,treeIndices));

            % Add the strongest available remaining edges.
            extra = remaining( ...
                1:min(numRemaining,numel(remaining)));

            keep = [treeIndices;extra(:)];

            kSelected = NaN;

        otherwise

            error('Unknown sparsification method: %s',Method);
    end



    %% 4. Output matrix construction

    % Preserve the weights of retained edges.
    Ws = zeros(n);

    Ws(keep) = W(keep);

    % Restore the symmetric representation.
    Ws = Ws+Ws.';



    %% 5. Graph diagnostics

    Gout = graph(Ws);

    components = conncomp(Gout);

    degrees = degree(Gout);

    numRetained = nnz(triu(Ws,1));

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
