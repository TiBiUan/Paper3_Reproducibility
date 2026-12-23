function [H] = GSPTB_GetPopulationConnectomeHarmonics(A)
% GSPTB_GetPopulationConnectomeHarmonics - Compute the
% harmonic representation of a population connectome.
%
% Syntax:
%   H = GSPTB_GetPopulationConnectomeHarmonics(A)
%
% Description:
%   Constructs the symmetric normalized graph Laplacian
%   of a supplied adjacency matrix and computes its
%   orthonormal harmonic basis, ordered according to
%   ascending eigenvalues.
%
% Inputs:
%   A - R-by-R real, finite, symmetric, nonnegative
%       population adjacency matrix in single or double
%       precision.
%
% Outputs:
%   H - Structure containing the harmonic representation:
%
%       L      - R-by-R symmetric normalized Laplacian,
%                up to numerical precision.
%
%       U      - R-by-R orthonormal harmonic basis.
%                Columns are ordered according to
%                ascending eigenvalues.
%
%       Lambda - R-by-1 vector of ordered eigenvalues.
%                Lambda(k) corresponds to U(:,k).
%
% Notes:
%   - The input adjacency matrix must already have been
%     constructed. This function does not select
%     participants, average structural connectomes, or
%     estimate a consensus topology.
%   - Self-connections are retained when computing the
%     weighted node degrees.
%   - Zero-degree nodes are handled by setting their
%     inverse square-root degrees to zero.
%   - H.L contains the normalized Laplacian before the
%     explicit numerical symmetrization performed
%     internally during harmonic decomposition.
%   - Eigenvector signs are not standardized.
%   - Individual eigenvectors are not uniquely defined
%     within degenerate eigenspaces.
%   - Although intended for population connectomes,
%     this function can also be applied to individual
%     adjacency matrices.
%   - Input validation is performed by the underlying
%     Laplacian and harmonic decomposition functions.
%
% Dependencies:
%   GSPTB_ComputeNormalizedLaplacian
%   GSPTB_ComputeSortedHarmonics
%
% See also:
%   GSPTB_ComputePopulationConnectome



    %% 1. Normalized graph Laplacian

    L = GSPTB_ComputeNormalizedLaplacian(A);



    %% 2. Harmonic decomposition

    [U,Lambda] = GSPTB_ComputeSortedHarmonics(L);



    %% 3. Output structure

    H.L = L;

    H.U = U;

    H.Lambda = Lambda;
end
