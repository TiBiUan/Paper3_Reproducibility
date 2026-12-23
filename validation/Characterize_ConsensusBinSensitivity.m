%% Sensitivity of population consensus connectomes to distance binning
%
% Purpose:
%   Characterize the influence of the number of distance bins
%   on population consensus connectome construction.
%
%   Sensitivity is assessed in terms of:
%   - Overall and hemisphere-specific connection density.
%   - Binary topology relative to the 20-bin reference.
%   - Weighted connectivity relative to the 20-bin reference.
%   - Preservation of individual connection length distributions.
%
% Notes:
%   - Participant selections are identical across bin values.
%   - Population samples are nested within each realization.
%   - AllValues averaging is used for weighted comparisons.
%   - Only off-diagonal connections are considered.



%% 1. Initialization

Cfg = GSPTB_Paper3Config();

Root = 'Inputs';

Loaded = load(fullfile(Root,'Subject_Indices.mat'), ...
    'Subject_Indices');

Data.SubjectIndices = ...
    Loaded.Subject_Indices(Cfg.Data.ToLoad);

Data.NumSubjects = numel(Data.SubjectIndices);

Data.NumRegions = Cfg.Atlas.NumRegions;

Adj = GSPTB_LoadStructuralConnectivity(Cfg,Data,Root);

% Geometry inputs: adjust the path if necessary.
GeometryRoot = '/Users/bolton/Desktop/GSP_Paper3';

Loaded = load(fullfile(GeometryRoot,'dist.mat'),'dist');

dist = Loaded.dist;

Loaded = load(fullfile(GeometryRoot,'hemiid.mat'),'hemiid');

hemiid = Loaded.hemiid(:);



%% 2. Analysis parameters

BinValues = [1,2,5,10,15,20,25,30,40,50,75,100];

ReferenceBins = 20;

SampleSizes = [5,10,20,50,100,200,300,500,700,875];

NumRealizations = 5;

NumBins = numel(BinValues);

NumSampleSizes = numel(SampleSizes);

PreviousState = rng;

RestoreRNG = onCleanup(@() rng(PreviousState));

rng(42,'twister');



%% 3. Connection masks

UpperTriangle = triu(true(Data.NumRegions),1);

InterMask = UpperTriangle & (hemiid ~= hemiid.');

IntraMask = UpperTriangle & (hemiid == hemiid.');

NumPossibleEdges = nnz(UpperTriangle);



%% 4. Output initialization

OutputSize = [NumRealizations,NumSampleSizes,NumBins];

Results.Density = nan(OutputSize);

Results.DensityError = nan(OutputSize);

Results.DensityErrorInter = nan(OutputSize);

Results.DensityErrorIntra = nan(OutputSize);

Results.Jaccard = nan(OutputSize);

Results.JaccardInter = nan(OutputSize);

Results.JaccardIntra = nan(OutputSize);

Results.WeightedDifference = nan(OutputSize);

Results.LengthErrorInter = nan(OutputSize);

Results.LengthErrorIntra = nan(OutputSize);

Results.NumChangedEdges = nan(OutputSize);

Results.IndividualDensity = nan( ...
    NumRealizations,NumSampleSizes);

Results.SampleIndices = cell( ...
    NumRealizations,NumSampleSizes);



%% 5. Sensitivity analysis

TotalTimer = tic;

for r = 1:NumRealizations

    Order = randperm(Data.NumSubjects);

    for n = 1:NumSampleSizes

        SampleTimer = tic;

        idx = Order(1:SampleSizes(n));

        Results.SampleIndices{r,n} = idx;

        % Individual connection prevalence.
        A_Selected = cat(3,Adj{idx});

        Prevalence = mean(A_Selected > 0,3);

        clear A_Selected

        % Population-average edge weights.
        A_Pop = GSPTB_ComputePopulationAverage(Adj,idx);

        % Reference consensus topology and weighted matrix.
        G_Ref = GSPTB_ComputePopulationConsensusMask( ...
            Adj,idx,dist,hemiid,ReferenceBins);

        W_Ref = A_Pop .* G_Ref;

        ReferenceNorm = norm(W_Ref,'fro');

        assert(ReferenceNorm > 0);

        % Mean individual connection densities.
        IndividualDensity = mean(Prevalence(UpperTriangle));

        IndividualDensityInter = mean(Prevalence(InterMask));

        IndividualDensityIntra = mean(Prevalence(IntraMask));

        Results.IndividualDensity(r,n) = IndividualDensity;


        for b = 1:NumBins

            % Compute consensus topology.
            if BinValues(b) == ReferenceBins

                G = G_Ref;

            else

                G = GSPTB_ComputePopulationConsensusMask( ...
                    Adj,idx,dist,hemiid,BinValues(b));
            end

            % Verify fundamental topological properties.
            assert(isequal(G,G.'));

            assert(all(diag(G) == 0));

            assert(all(G(:) == 0 | G(:) == 1));

            assert(~any(logical(G) & Prevalence == 0,'all'));


            %% 5.1. Density preservation

            Results.Density(r,n,b) = ...
                mean(G(UpperTriangle));

            Results.DensityError(r,n,b) = ...
                Results.Density(r,n,b) - IndividualDensity;

            Results.DensityErrorInter(r,n,b) = ...
                mean(G(InterMask)) - IndividualDensityInter;

            Results.DensityErrorIntra(r,n,b) = ...
                mean(G(IntraMask)) - IndividualDensityIntra;


            %% 5.2. Binary topology

            Results.Jaccard(r,n,b) = ComputeJaccard( ...
                G(UpperTriangle),G_Ref(UpperTriangle));

            Results.JaccardInter(r,n,b) = ComputeJaccard( ...
                G(InterMask),G_Ref(InterMask));

            Results.JaccardIntra(r,n,b) = ComputeJaccard( ...
                G(IntraMask),G_Ref(IntraMask));

            Results.NumChangedEdges(r,n,b) = ...
                nnz(xor(G(UpperTriangle), ...
                        G_Ref(UpperTriangle)));


            %% 5.3. Weighted structural representation

            W = A_Pop .* G;

            Results.WeightedDifference(r,n,b) = ...
                norm(W-W_Ref,'fro') / ReferenceNorm;


            %% 5.4. Connection length distributions

            Results.LengthErrorInter(r,n,b) = ...
                ComputeLengthDistributionError( ...
                    dist(InterMask), ...
                    Prevalence(InterMask), ...
                    G(InterMask));

            Results.LengthErrorIntra(r,n,b) = ...
                ComputeLengthDistributionError( ...
                    dist(IntraMask), ...
                    Prevalence(IntraMask), ...
                    G(IntraMask));
        end

        fprintf(['Realization %d/%d | Sample size %d | ' ...
                 'Elapsed time %.2f seconds\n'], ...
            r,NumRealizations,SampleSizes(n),toc(SampleTimer));
    end
end

clear RestoreRNG



%% 6. Reference configuration sanity checks

ReferenceIndex = find(BinValues == ReferenceBins);

assert(all(Results.Jaccard(:,:,ReferenceIndex) == 1,'all'));

assert(all(Results.WeightedDifference(:,:,ReferenceIndex) ...
    == 0,'all'));

assert(all(Results.NumChangedEdges(:,:,ReferenceIndex) ...
    == 0,'all'));



%% 7. Numerical summary

% Focus on the full cohort.
n = find(SampleSizes == Data.NumSubjects);

Summary = table( ...
    BinValues(:), ...
    squeeze(mean(Results.Density(:,n,:),1)), ...
    squeeze(mean(abs(Results.DensityError(:,n,:)),1)), ...
    squeeze(mean(Results.Jaccard(:,n,:),1)), ...
    squeeze(mean(Results.WeightedDifference(:,n,:),1)), ...
    squeeze(mean(Results.NumChangedEdges(:,n,:),1)), ...
    squeeze(mean(Results.LengthErrorInter(:,n,:),1)), ...
    squeeze(mean(Results.LengthErrorIntra(:,n,:),1)), ...
    'VariableNames',{ ...
        'NumBins', ...
        'Density', ...
        'AbsDensityError', ...
        'Jaccard', ...
        'WeightedDifference', ...
        'NumChangedEdges', ...
        'LengthErrorInter', ...
        'LengthErrorIntra'});

disp(Summary);

fprintf('Total elapsed time: %.2f seconds\n',toc(TotalTimer));



%% 8. Visualization

Colors = parula(NumSampleSizes);

Metrics = {
    abs(Results.DensityError);
    Results.Jaccard;
    Results.WeightedDifference;
    Results.NumChangedEdges;
    Results.LengthErrorInter;
    Results.LengthErrorIntra
    };

MetricNames = {
    'Absolute density error';
    'Jaccard similarity';
    'Relative Frobenius distance';
    'Number of changed edges';
    'Interhemispheric length error';
    'Intrahemispheric length error'
    };

figure('Color','w','Position',[100,100,1300,750]);

tiledlayout(2,3,'TileSpacing','compact', ...
    'Padding','compact');

for m = 1:numel(Metrics)

    nexttile

    hold on

    for n = 1:NumSampleSizes

        Values = squeeze(Metrics{m}(:,n,:));

        MeanValues = mean(Values,1);

        plot(BinValues,MeanValues, ...
            'Color',Colors(n,:), ...
            'LineWidth',1.5, ...
            'Marker','.', ...
            'MarkerSize',10);
    end

    xline(ReferenceBins,'k--', ...
        'HandleVisibility','off');

    set(gca,'XScale','log');

    xticks([1,2,5,10,20,50,100]);

    xlabel('Number of distance bins');

    ylabel(MetricNames{m});

    box off

    if m == 2

        ylim([0,1.02]);
    end

    if m == 1

        lgd = legend(string(SampleSizes), ...
            'Location','best');
        
        title(lgd,'Sample size');
    end
end



%% 9. Store analysis parameters

Results.BinValues = BinValues;

Results.ReferenceBins = ReferenceBins;

Results.SampleSizes = SampleSizes;

Results.NumRealizations = NumRealizations;

Results.NumPossibleEdges = NumPossibleEdges;

Results.RandomSeed = 42;

% Uncomment to archive the results.
% save('ConsensusBinSensitivity.mat','Results','Summary');



%% Local functions

function J = ComputeJaccard(A,B)

    A = logical(A);

    B = logical(B);

    NumUnion = nnz(A | B);

    if NumUnion == 0

        J = 1;

    else

        J = nnz(A & B) / NumUnion;
    end
end


function D = ComputeLengthDistributionError( ...
    Distances,IndividualWeights,ConsensusWeights)

    % Group identical distances before computing cumulative
    % distributions to avoid artificial differences at ties.
    [~,~,Groups] = unique(Distances(:));

    IndividualCounts = accumarray( ...
        Groups,double(IndividualWeights(:)));

    ConsensusCounts = accumarray( ...
        Groups,double(ConsensusWeights(:)));

    if sum(IndividualCounts) == 0 || ...
            sum(ConsensusCounts) == 0

        D = NaN;

        return
    end

    IndividualCDF = cumsum(IndividualCounts) / ...
        sum(IndividualCounts);

    ConsensusCDF = cumsum(ConsensusCounts) / ...
        sum(ConsensusCounts);

    D = max(abs(IndividualCDF-ConsensusCDF));
end
