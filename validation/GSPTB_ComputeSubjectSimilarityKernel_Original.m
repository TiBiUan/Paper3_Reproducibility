function Ker = ...
    GSPTB_ComputeSubjectSimilarityKernel_Original( ...
    Features,Method)
% GSPTB_ComputeSubjectSimilarityKernel_Original -
% Historical subject similarity kernel expressions
% extracted from the original Paper 3 scripts.
%
% Inputs:
%   Features - Participant-by-feature matrix.
%
%   Method   - 'pearson' or 'cosine'.
%
% Outputs:
%   Ker      - Subject similarity kernel.
%
% Notes:
%   - Pearson expression extracted from Layers 6
%     and 7.
%   - Cosine expression extracted from Layer 7.
%   - Historical numerical expressions are retained.
%   - Layer-specific validity checks and warning
%     messages are not included in this reference.
%   - Intended for validation of valid feature
%     configurations only.



    Feats = double(Features);

    switch Method

        case 'pearson'

            Ker = corr(Feats');

        case 'cosine'

            Norms = sqrt(sum(Feats.^2,2));

            Feats = Feats./Norms;

            Ker = Feats*Feats';
    end
end