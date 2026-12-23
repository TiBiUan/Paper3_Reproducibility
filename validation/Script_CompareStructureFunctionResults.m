% Compare completed Paper 3 structure-function archives against historical
% results. Read-only: no archive is modified or recomputed.

ResultsDir = '/Users/bolton/Desktop/Paper3_Reproducibility/Results';

HistoricalDir = uigetdir(ResultsDir, ...
    'Select the folder containing the historical Layer2-5 MAT files');
assert(~isequal(HistoricalDir,0),'No historical folder selected.');

HistoricalFiles = {'Layer2_Properties.mat', ...
    'Layer3_Construction.mat','Layer4_Affinities.mat','Layer5_GSOs.mat'};
Fields = {'ProjectorLow','ProjectorHigh', ...
    'FCSimilarity','HungarianPerHarmonic'};

for L = 2:5
    fprintf('\n========================================\nLayer %d\n',L);
    A = load(fullfile(ResultsDir, ...
        sprintf('Paper3_Layer%d_StructureFunction.mat',L)), ...
        'Out','Metadata');
    B = load(fullfile(HistoricalDir,HistoricalFiles{L-1}), ...
        'FinalResults');
    N = A.Out;
    M = A.Metadata;
    H = B.FinalResults;

    assert(M.Layer == L && N.Layer == L && H.Layer == L);
    assert(isequal(double(N.SubjectIndices(:)), ...
        double(H.SubjectIndices(:))));
    assert(isequal(double(M.SubjectIndices(:)), ...
        double(N.SubjectIndices(:))));
    assert(M.NumSubjects == 875 && M.NumRegions == 216);
    assert(numel(M.KValues) == 107);
    assert(isequal(N.KValues(:),M.KValues(:)));
    assert(isequal(N.KValuesHigh(:), ...
        M.NumRegions-M.KValues(:)));
    assert(isequal(string(M.SessionNames(:)), ...
        string(H.SessionNames(:))));
    assert(isequal(lower(string(M.DirectionNames(:))), ...
        lower(string(H.FilterNames(:)))));
    assert(M.HungarianReferenceOrder && N.HungarianReferenceOrder);

    P = fieldnames(H.Prediction);
    for p = 1:numel(P)
        assert(isequal(double(H.Prediction.(P{p}).KValues(:)), ...
            double(N.KValues(:))));
    end

    switch L
        case 2
            OldNames = string(H.ContrastedProperties(:));
            NewNames = string(N.ConditionNames(:));
            MappedNames = NewNames;
        case 3
            OldNames = string(H.ContrastedConstructions(:));
            NewNames = string(N.ConditionNames(:));
            assert(isequal(NewNames, ...
                ["AllEdges_AllValues";"ConsensusEdges_AllValues"]));
            MappedNames = ["Population AllEdges";"Population Consensus"];
        case 4
            OldNames = string(H.ContrastedAffinities(:));
            NewNames = string(N.ConditionNames(:));
            MappedNames = strings(size(NewNames));
            for c = 1:numel(NewNames)
                Parts = split(NewNames(c),"_");
                MappedNames(c) = upper(extractBefore(Parts(1),2)) ...
                    + extractAfter(Parts(1),1) ...
                    + upper(Parts(2)) ...
                    + string(round(100*str2double(Parts(3))));
            end
        case 5
            OldNames = string(H.ContrastedGSOs(:));
            NewNames = string(N.ConditionNames(:));
            assert(isequal(NewNames, ...
                ["Laplacian";"Adjacency";"Modularity"; ...
                "Diffusion_0";"Diffusion_05";"Diffusion_1"]));
            MappedNames = ["Unnormalized Laplacian";"Adjacency"; ...
                "Modularity";"Diffusion 0";"Diffusion 0.5";"Diffusion 1"];
    end

    [Found,Order] = ismember(MappedNames,OldNames);
    assert(all(Found) && numel(unique(Order)) == numel(OldNames) ...
        && numel(Order) == numel(OldNames), ...
        'Condition alignment failed.');
    C = numel(Order);
    assert(all(N.Completed(:)));
    if L == 3
        assert(numel(N.Completed) == 100);
        Expected = zeros(M.NumSubjects,1);
        for o = 1:numel(M.Splits.leftout)
            ix = M.Splits.leftout{o};
            if islogical(ix), ix = find(ix); end
            Expected(ix) = Expected(ix)+1;
        end
        assert(isequal(N.TestAppearanceCount,repmat(Expected,1,C)));
        fprintf('Participants never held out: %d\n',nnz(Expected==0));
    else
        assert(numel(N.Completed) == M.NumSubjects);
    end

    Terminal = N.KValues(:) == M.NumRegions;
    assert(nnz(Terminal)==1);
    assert(all(isnan(N.ProjectorHigh(:,Terminal,:)),'all'));
    fprintf('Metadata, conditions and completion: PASS\n');
    fprintf('Nonfinite FC contributions (new): %d\n', ...
        sum(N.NumNonfiniteFC(:)));

    fprintf('\n%-29s %10s %10s %12s %12s %12s\n', ...
        'Measure','Finite N','MaskDiff','MeanAbs','MaxAbs','RMSE');

    for f = 1:numel(Fields)
        Field = Fields{f};
        X = double(N.(Field));
        if strcmp(Field,'FCSimilarity')
            Y = double(H.(Field)(:,:,:,:,Order));
        else
            Y = double(H.(Field)(:,:,Order));
        end
        assert(isequal(size(X),size(Y)), ...
            'Unexpected dimensions in %s.',Field);
        CompareArrays(Field,Y,X);

        if strcmp(Field,'HungarianPerHarmonic')
            % Mean over harmonics is invariant to a permutation, including
            % when split-specific scores are averaged in Layer 3.
            CompareArrays('Hungarian: mean over modes', ...
                mean(Y,2),mean(X,2));
            if L ~= 3
                % With one basis pair per participant, the matched values
                % should also be invariant to a change of indexing.
                CompareArrays('Hungarian: sorted modes', ...
                    sort(Y,2),sort(X,2));
            end
        end
    end

    % Retain terminal FC (full-band), unlike empty high projector.
    Y = double(H.FCSimilarity(:,:,:,Terminal,Order));
    X = double(N.FCSimilarity(:,:,:,Terminal,:));
    CompareArrays('FC: terminal full band',Y,X);
    fprintf('Terminal high projector finite: old=%d, new=%d\n', ...
        nnz(isfinite(H.ProjectorHigh(:,Terminal,:))), ...
        nnz(isfinite(N.ProjectorHigh(:,Terminal,:))));
    fprintf('Terminal FC finite: old=%d, new=%d\n', ...
        nnz(isfinite(Y)),nnz(isfinite(X)));
    fprintf('Configuration comparisons: %d\n',C);
    clear A B H M N X Y
end
fprintf('\nStructure-function comparison finished.\n');

function CompareArrays(Label,Old,New)
    assert(isequal(size(Old),size(New)));
    Valid = isfinite(Old) & isfinite(New);
    MaskDiff = nnz(xor(isfinite(Old),isfinite(New)) | ...
        xor(isnan(Old),isnan(New)) | ...
        xor(isinf(Old),isinf(New)));
    D = New(Valid)-Old(Valid);
    if isempty(D)
        MeanAbs=NaN; MaxAbs=NaN; RMSE=NaN;
    else
        MeanAbs=mean(abs(D)); MaxAbs=max(abs(D));
        RMSE=sqrt(mean(D.^2));
    end
    fprintf('%-29s %10d %10d %12.4e %12.4e %12.4e\n', ...
        Label,nnz(Valid),MaskDiff,MeanAbs,MaxAbs,RMSE);
end
