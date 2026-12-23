%% Characterization of weighted spectral filtering precision
%
% Purpose:
%   Characterize the dependence of caching-induced numerical
%   discrepancies on spectral cutoff, filtering direction
%   and spectral filter configuration.
%
% Required inputs:
%   Validation_WeightedFilteredFC_HCP_10Subjects_8Cutoffs.mat
%
% Generated outputs:
%   Figure 1 - Combined caching discrepancies.
%   Figure 2 - Separate contributions of the signal and PSD
%              caches for power-matched filtering.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.
%
% Notes:
%   All quantities are extracted from previously computed
%   validation results. No filtering is performed here.
%
%   Exact zero discrepancies are omitted from logarithmic
%   plots rather than replaced by arbitrary positive values.



%% 1. Initialization

Root = '//Users/bolton/Desktop/Paper3_Reproducibility';

InputFile = fullfile(Root,'validation', ...
    'Validation_WeightedFilteredFC_HCP_10Subjects_8Cutoffs.mat');

load(InputFile,'Results');

KValues = Results.KValues;

NumK = numel(KValues);

NumFilters = numel(Results.FilterNames);

DirectionNames = {'Low-pass','High-pass'};

FilterLabels = {
    'Rectangular - indices'
    'Heat - indices'
    'Heat - power'
    'Regularized - indices'
    'Regularized - power'
    };

Colors = [
    0.00 0.00 0.00
    0.00 0.35 0.80
    0.00 0.35 0.80
    0.80 0.15 0.15
    0.80 0.15 0.15
    ];

LineStyles = {'-','-','--','-','--'};

Markers = {'o','o','s','o','s'};

FontSize = 11;

LineWidth = 1.6;

MarkerSize = 5;

% Combined caching pathway.
p = 3;



%% 2. Figure 1 - Combined caching discrepancies

MetricFields = {
    'FCRMSE'
    'FCMaxError'
    'FilterMaxError'
    'RetainedPowerError'
    };

MetricLabels = {
    'Median FC RMSE'
    'Maximum absolute FC error'
    'Maximum filter coefficient error'
    'Maximum retained power error'
    };

Aggregation = {
    'median'
    'max'
    'max'
    'max'
    };

NumMetrics = numel(MetricFields);

% Aggregate across participants and sessions.
Curves = NaN(NumMetrics,2,NumK,NumFilters);

for m = 1:NumMetrics

    CurrentMetric = Results.(MetricFields{m});

    for direction = 1:2

        for k = 1:NumK

            for f = 1:NumFilters

                v = CurrentMetric( ...
                    :,:,direction,k,f,p);

                v = v(:);

                switch Aggregation{m}

                    case 'median'

                        Curves(m,direction,k,f) = ...
                            median(v,'omitnan');

                    case 'max'

                        Curves(m,direction,k,f) = ...
                            max(v,[],'omitnan');
                end
            end
        end
    end
end


%% 2A. Plot combined caching discrepancies

Fig1 = figure( ...
    'Color','w', ...
    'Position',[100,50,1050,1100]);

TL1 = tiledlayout(4,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

Axes1 = gobjects(NumMetrics,2);

LegendHandles = gobjects(NumFilters,1);

PanelLabels = 'ABCDEFGH';

for m = 1:NumMetrics

    for direction = 1:2

        ax = nexttile(TL1);

        Axes1(m,direction) = ax;

        hold(ax,'on');

        for f = 1:NumFilters

            y = reshape( ...
                Curves(m,direction,:,f),1,[]);

            % Do not represent exact zeros on log axes.
            y(y <= 0) = NaN;

            hp = semilogy(ax,KValues,y, ...
                'Color',Colors(f,:), ...
                'LineStyle',LineStyles{f}, ...
                'Marker',Markers{f}, ...
                'MarkerSize',MarkerSize, ...
                'LineWidth',LineWidth);

            if m == 1 && direction == 1

                LegendHandles(f) = hp;

            end

        end

        set(ax, ...
            'YScale','log', ...
            'FontSize',FontSize, ...
            'TickDir','out', ...
            'Box','off', ...
            'XLim',[0,max(KValues)+5]);

        xticks(ax,[0,50,100,150,200]);

        grid(ax,'on');

        ax.GridAlpha = 0.12;

        if direction == 1

            ylabel(ax,MetricLabels{m});

        end

        if m == 1

            title(ax,DirectionNames{direction}, ...
                'FontWeight','bold');

        end

        if m == NumMetrics

            xlabel(ax,'Spectral cutoff K');

        else

            ax.XTickLabel = [];

        end

        Panel = PanelLabels((m-1)*2+direction);

        text(ax,0.025,0.96,Panel, ...
            'Units','normalized', ...
            'FontWeight','bold', ...
            'FontSize',FontSize+2, ...
            'VerticalAlignment','top');

        if m == 3

            text(ax,0.97,0.05, ...
                'Index-matched errors = 0', ...
                'Units','normalized', ...
                'HorizontalAlignment','right', ...
                'VerticalAlignment','bottom', ...
                'FontSize',FontSize-2, ...
                'Color',[0.4,0.4,0.4]);

        end

    end

    % Identical vertical limits across spectral directions.
    v = reshape(Curves(m,:,:,:),[],1);

    Limits = localLogLimits(v);

    ylim(Axes1(m,1),Limits);
    ylim(Axes1(m,2),Limits);

end

LG1 = legend(Axes1(1,1), ...
    LegendHandles,FilterLabels, ...
    'Orientation','horizontal', ...
    'NumColumns',3, ...
    'Box','off', ...
    'FontSize',FontSize);

LG1.Layout.Tile = 'south';

title(TL1, ...
    'Numerical consequences of combined single-precision caching', ...
    'FontSize',FontSize+3, ...
    'FontWeight','bold');


%% 3. Figure 2 - Separate caching contributions
%
% Restrict this figure to power-matched filtering, for which
% both sources of quantization can influence the final FC.

PowerFilterIndices = [3,5];

PathwayLabels = {
    'Signal cache only'
    'PSD cache only'
    'Combined cache'
    };

PathwayColors = [
    0.00 0.35 0.80
    0.85 0.45 0.10
    0.45 0.20 0.65
    ];

PathwayMarkers = {'o','s','d'};

PowerFilterLabels = {
    'Heat - power'
    'Regularized - power'
    };

% Dimensions:
% Filter x direction x cutoff x pathway x aggregation.
%
% Aggregation 1: Median FC RMSE.
% Aggregation 2: Maximum absolute FC error.

PathwayCurves = NaN(2,2,NumK,3,2);

for f = 1:2

    FilterIndex = PowerFilterIndices(f);

    for direction = 1:2

        for k = 1:NumK

            for p = 1:3

                v = Results.FCRMSE( ...
                    :,:,direction,k,FilterIndex,p);

                PathwayCurves(f,direction,k,p,1) = ...
                    median(v(:),'omitnan');

                v = Results.FCMaxError( ...
                    :,:,direction,k,FilterIndex,p);

                PathwayCurves(f,direction,k,p,2) = ...
                    max(v,[],'all','omitnan');

            end

        end

    end

end


%% 3A. Plot separate caching contributions

Fig2 = figure( ...
    'Color','w', ...
    'Position',[150,50,1050,1100]);

TL2 = tiledlayout(4,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

Axes2 = gobjects(4,2);

LegendHandles2 = gobjects(3,1);

RowLabels = {
    'Heat: median FC RMSE'
    'Heat: maximum FC error'
    'Regularized: median FC RMSE'
    'Regularized: maximum FC error'
    };

for f = 1:2

    for m = 1:2

        Row = (f-1)*2+m;

        for direction = 1:2

            ax = nexttile(TL2);

            Axes2(Row,direction) = ax;

            hold(ax,'on');

            for p = 1:3

                y = reshape( ...
                    PathwayCurves(f,direction,:,p,m), ...
                    1,[]);

                y(y <= 0) = NaN;

                hp = semilogy(ax,KValues,y, ...
                    'Color',PathwayColors(p,:), ...
                    'LineStyle','-', ...
                    'Marker',PathwayMarkers{p}, ...
                    'MarkerSize',MarkerSize, ...
                    'LineWidth',LineWidth);

                if Row == 1 && direction == 1

                    LegendHandles2(p) = hp;

                end

            end

            set(ax, ...
                'YScale','log', ...
                'FontSize',FontSize, ...
                'TickDir','out', ...
                'Box','off', ...
                'XLim',[0,max(KValues)+5]);

            xticks(ax,[0,50,100,150,200]);

            grid(ax,'on');

            ax.GridAlpha = 0.12;

            if direction == 1

                ylabel(ax,RowLabels{Row});

            end

            if Row == 1

                title(ax,DirectionNames{direction}, ...
                    'FontWeight','bold');

            end

            if Row == 4

                xlabel(ax,'Spectral cutoff K');

            else

                ax.XTickLabel = [];

            end

            Panel = PanelLabels( ...
                (Row-1)*2+direction);

            text(ax,0.025,0.96,Panel, ...
                'Units','normalized', ...
                'FontWeight','bold', ...
                'FontSize',FontSize+2, ...
                'VerticalAlignment','top');

        end

    end

end

% Use common limits for the same metric across both
% filter families and both filtering directions.
for m = 1:2

    v = reshape(PathwayCurves(:,:,:,:,m),[],1);

    Limits = localLogLimits(v);

    for f = 1:2

        Row = (f-1)*2+m;

        ylim(Axes2(Row,1),Limits);
        ylim(Axes2(Row,2),Limits);

    end

end

LG2 = legend(Axes2(1,1), ...
    LegendHandles2,PathwayLabels, ...
    'Orientation','horizontal', ...
    'Box','off', ...
    'FontSize',FontSize);

LG2.Layout.Tile = 'south';

title(TL2, ...
    'Separate contributions of signal and spectral power caching', ...
    'FontSize',FontSize+3, ...
    'FontWeight','bold');


%% 4. Additional numerical characterization

% Quantify how frequently PSD-only quantization produces
% larger FC errors than signal-only quantization.
%
% Exclude terminal cutoffs, where PSD quantization cannot
% change the identity filter.

Nonterminal = KValues < max(KValues);

NumRows = 4;

Configuration = strings(NumRows,1);
Direction = strings(NumRows,1);

NumComparisons = zeros(NumRows,1);

MedianRMSESignal = NaN(NumRows,1);
MedianRMSEPSD = NaN(NumRows,1);

MedianPSDtoSignalRatio = NaN(NumRows,1);

FractionPSDDominantRMSE = NaN(NumRows,1);
FractionPSDDominantMaxError = NaN(NumRows,1);

FractionCombinedBelowBoth = NaN(NumRows,1);

Row = 0;

for f = 1:2

    FilterIndex = PowerFilterIndices(f);

    for direction = 1:2

        Row = Row+1;

        Configuration(Row) = ...
            string(PowerFilterLabels{f});

        Direction(Row) = ...
            string(DirectionNames{direction});

        SignalRMSE = Results.FCRMSE( ...
            :,:,direction,Nonterminal,FilterIndex,1);

        PSDRMSE = Results.FCRMSE( ...
            :,:,direction,Nonterminal,FilterIndex,2);

        CombinedRMSE = Results.FCRMSE( ...
            :,:,direction,Nonterminal,FilterIndex,3);

        SignalMax = Results.FCMaxError( ...
            :,:,direction,Nonterminal,FilterIndex,1);

        PSDMax = Results.FCMaxError( ...
            :,:,direction,Nonterminal,FilterIndex,2);

        SignalRMSE = SignalRMSE(:);
        PSDRMSE = PSDRMSE(:);
        CombinedRMSE = CombinedRMSE(:);

        SignalMax = SignalMax(:);
        PSDMax = PSDMax(:);

        NumComparisons(Row) = numel(SignalRMSE);

        MedianRMSESignal(Row) = median(SignalRMSE);

        MedianRMSEPSD(Row) = median(PSDRMSE);

        Valid = SignalRMSE > 0;

        MedianPSDtoSignalRatio(Row) = median( ...
            PSDRMSE(Valid)./SignalRMSE(Valid));

        FractionPSDDominantRMSE(Row) = ...
            mean(PSDRMSE > SignalRMSE);

        FractionPSDDominantMaxError(Row) = ...
            mean(PSDMax > SignalMax);

        FractionCombinedBelowBoth(Row) = mean( ...
            CombinedRMSE < SignalRMSE & ...
            CombinedRMSE < PSDRMSE);

    end

end

PathwaySummary = table( ...
    Configuration,Direction,NumComparisons, ...
    MedianRMSESignal,MedianRMSEPSD, ...
    MedianPSDtoSignalRatio, ...
    FractionPSDDominantRMSE, ...
    FractionPSDDominantMaxError, ...
    FractionCombinedBelowBoth);

fprintf('\nSeparate caching contribution summary:\n');

disp(PathwaySummary);


%% 5. Export figures and characterization results

OutputRoot = fullfile(Root,'validation','figures');

if ~exist(OutputRoot,'dir')

    mkdir(OutputRoot);

end

exportgraphics(Fig1,fullfile(OutputRoot, ...
    'WeightedFilteredFC_CombinedCaching.png'), ...
    'Resolution',300);

exportgraphics(Fig2,fullfile(OutputRoot, ...
    'WeightedFilteredFC_SeparateCaching.png'), ...
    'Resolution',300);

savefig(Fig1,fullfile(OutputRoot, ...
    'WeightedFilteredFC_CombinedCaching.fig'));

savefig(Fig2,fullfile(OutputRoot, ...
    'WeightedFilteredFC_SeparateCaching.fig'));

save(fullfile(Root,'validation', ...
    'Characterization_WeightedFilteredFC_Caching.mat'), ...
    'Curves','PathwayCurves','PathwaySummary', ...
    'KValues','FilterLabels','DirectionNames', ...
    'MetricFields','Aggregation','PathwayLabels');


%% Local function - Logarithmic axis limits

function Limits = localLogLimits(v)

    v = v(isfinite(v) & v > 0);

    if isempty(v)

        Limits = [1e-16,1e-15];

        return

    end

    Lower = 10^floor(log10(min(v)));

    Upper = 10^ceil(log10(max(v)));

    if Lower == Upper

        Lower = Lower/10;

        Upper = Upper*10;

    end

    Limits = [Lower,Upper];

end
