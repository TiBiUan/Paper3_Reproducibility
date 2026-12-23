%% Characterization of spectral filter matching
%
% Purpose:
%   Characterize the relationships between spectral
%   signal power, effective harmonic count, and
%   spectral filter family.
%
% Required inputs:
%   SpectralFilter_HCP_875Subjects.mat
%
% Generated outputs:
%   Figure 1 - Normalized spectral power distributions.
%   Figure 2 - Effective harmonic count under power
%              matching.
%   Figure 3 - Retained spectral power under index
%              matching.
%   Figure 4 - Differences relative to rectangular
%              filtering.
%
%   Additional numerical characterization of
%   rectangular power matching.
%
% Manuscript correspondence:
%   Layer 6 - Spectral filtering.
%
% Notes:
%   These analyses provide additional methodological
%   characterization beyond the manuscript results.
%
%   Shaded areas represent interquartile ranges
%   across participants, not confidence intervals.


%% 1. Initialization

Root = '/Users/bolton/Desktop/Paper3_Reproducibility';

InputFile = fullfile(Root,'validation', ...
    'SpectralFilter_HCP_875Subjects.mat');

load(InputFile,'Results');

KValues = double(Results.KValues(:).');

R = size(Results.Lambda,1);

S = numel(Results.SubjectIndices);

NumK = numel(KValues);

SessionNames = Results.SessionNames;

DirectionNames = {'Low-pass','High-pass'};

assert(all(Results.Completed));

assert(R == 216);

assert(S == 875);

assert(KValues(end) == R);


% Visualization settings.
Colors = [
    0.00 0.00 0.00;  % Rectangular
    0.10 0.35 0.80;  % Heat
    0.80 0.15 0.15   % Regularized
    ];

LineStyles = {'-','--'};

LineWidth = 2;

ShadeAlpha = 0.12;

FontSize = 12;

ExportFigures = false;

FigureRoot = fullfile(Root,'validation','figures');

if ExportFigures && ~exist(FigureRoot,'dir')

    mkdir(FigureRoot);

end


%% 2. Participant-normalized spectral power

% Dimensions:
%   Harmonic x participant x session

PSD = double(Results.PSD);

TotalPower = sum(PSD,1);

assert(all(isfinite(TotalPower),'all'));

assert(all(TotalPower > 0,'all'));

NormalizedPSD = PSD./TotalPower;

assert(max(abs(sum(NormalizedPSD,1)-1), ...
    [],'all') < 1e-12);

% Cumulative power along ascending harmonic indices.
CumulativePSD = cumsum(NormalizedPSD,1);

HarmonicIndices = 1:R;


%% Figure 1 - Spectral power distributions

Fig1 = figure('Color','w', ...
    'Position',[100 100 1100 420]);

Layout = tiledlayout(1,2, ...
    'TileSpacing','compact','Padding','compact');


% Panel A: Harmonic-wise power.
ax = nexttile;

hold(ax,'on');

Handles = gobjects(2,1);

for session = 1:2

    % Transpose to participant x harmonic.
    Values = 100*NormalizedPSD(:,:,session).';

    Handles(session) = localPlotDistribution( ...
        ax,HarmonicIndices,Values,Colors(1,:), ...
        LineStyles{session},LineWidth,ShadeAlpha);

end

% Uniform-power reference.
yline(ax,100/R,':', ...
    'Color',[0.5 0.5 0.5], ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

set(ax,'YScale','log');

xlabel(ax,'Harmonic index');

ylabel(ax,'Relative spectral power (%)');

title(ax,'A. Harmonic-wise power');

xlim(ax,[1 R]);

legend(ax,Handles,SessionNames, ...
    'Location','northeast','Box','off');

localFormatAxes(ax,FontSize);


% Panel B: Cumulative spectral power.
ax = nexttile;

hold(ax,'on');

for session = 1:2

    Values = 100*CumulativePSD(:,:,session).';

    Handles(session) = localPlotDistribution( ...
        ax,HarmonicIndices,Values,Colors(1,:), ...
        LineStyles{session},LineWidth,ShadeAlpha);

end

% Uniform-power reference.
plot(ax,HarmonicIndices, ...
    100*HarmonicIndices/R,':', ...
    'Color',[0.5 0.5 0.5], ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

xlabel(ax,'Harmonic index');

ylabel(ax,'Cumulative spectral power (%)');

title(ax,'B. Cumulative power');

xlim(ax,[1 R]);

ylim(ax,[0 100]);

legend(ax,Handles,SessionNames, ...
    'Location','southeast','Box','off');

localFormatAxes(ax,FontSize);


%% Figure 2 - Effective harmonic count under power matching

Fig2 = figure('Color','w', ...
    'Position',[100 100 1100 450]);

Layout = tiledlayout(1,2, ...
    'TileSpacing','compact','Padding','compact');

% Smooth power-matched configurations.
FilterIndices = [3,5];

for direction = 1:2

    ax = nexttile;

    hold(ax,'on');

    Handles = gobjects(5,1);

    % Rectangular reference.
    Handles(1) = plot(ax,KValues,KValues, ...
        'Color',Colors(1,:), ...
        'LineWidth',LineWidth);

    Counter = 1;

    for method = 1:2

        f = FilterIndices(method);

        for session = 1:2

            Values = Results.EffectiveK( ...
                :,:,session,direction,f);

            Counter = Counter+1;

            Handles(Counter) = localPlotDistribution( ...
                ax,KValues,Values,Colors(method+1,:), ...
                LineStyles{session}, ...
                LineWidth,ShadeAlpha);

        end

    end

    xlabel(ax,'Reference rectangular cutoff K');

    ylabel(ax,'Effective harmonic count');

    title(ax,DirectionNames{direction});

    xlim(ax,[0 R]);

    ylim(ax,[0 R]);

    axis(ax,'square');

    legend(ax,Handles, ...
        {'Rectangular reference', ...
         'Heat - REST1', ...
         'Heat - REST2', ...
         'Regularized - REST1', ...
         'Regularized - REST2'}, ...
        'Location','northwest','Box','off');

    localFormatAxes(ax,FontSize);

end


%% Figure 3 - Retained power under index matching

Fig3 = figure('Color','w', ...
    'Position',[100 100 1100 450]);

Layout = tiledlayout(1,2, ...
    'TileSpacing','compact','Padding','compact');

% Rectangular and smooth index-matched filters.
FilterIndices = [1,2,4];

for direction = 1:2

    ax = nexttile;

    hold(ax,'on');

    Handles = gobjects(6,1);

    Counter = 0;

    for method = 1:3

        f = FilterIndices(method);

        for session = 1:2

            Values = 100*Results.RetainedPower( ...
                :,:,session,direction,f);

            Counter = Counter+1;

            Handles(Counter) = localPlotDistribution( ...
                ax,KValues,Values,Colors(method,:), ...
                LineStyles{session}, ...
                LineWidth,ShadeAlpha);

        end

    end

    % Expected power for a uniform PSD.
    plot(ax,KValues,100*KValues/R,':', ...
        'Color',[0.5 0.5 0.5], ...
        'LineWidth',1.2, ...
        'HandleVisibility','off');

    xlabel(ax,'Effective harmonic count K');

    ylabel(ax,'Retained spectral power (%)');

    title(ax,DirectionNames{direction});

    xlim(ax,[0 R]);

    ylim(ax,[0 100]);

    legend(ax,Handles, ...
        {'Rectangular - REST1', ...
         'Rectangular - REST2', ...
         'Heat - REST1', ...
         'Heat - REST2', ...
         'Regularized - REST1', ...
         'Regularized - REST2'}, ...
        'Location','southeast','Box','off');

    localFormatAxes(ax,FontSize);

end


%% Figure 4 - Differences relative to rectangular filtering

Fig4 = figure('Color','w', ...
    'Position',[100 100 1100 780]);

Layout = tiledlayout(2,2, ...
    'TileSpacing','compact','Padding','compact');


% Collect paired, participant-level differences.
DeltaK = {
    Results.DeltaK_Heat_Power
    Results.DeltaK_Regularized_Power
    };

DeltaPower = {
    100*Results.DeltaPower_Heat_Indices
    100*Results.DeltaPower_Regularized_Indices
    };


% Panels A and B: Power-matched effective K.
for direction = 1:2

    ax = nexttile;

    hold(ax,'on');

    Handles = gobjects(4,1);

    Counter = 0;

    for method = 1:2

        for session = 1:2

            Values = DeltaK{method}( ...
                :,:,session,direction);

            Counter = Counter+1;

            Handles(Counter) = localPlotDistribution( ...
                ax,KValues,Values,Colors(method+1,:), ...
                LineStyles{session}, ...
                LineWidth,ShadeAlpha);

        end

    end

    yline(ax,0,':k','HandleVisibility','off');

    xlabel(ax,'Reference rectangular cutoff K');

    ylabel(ax,'Difference in effective K');

    title(ax,sprintf('%s. %s - Power matching', ...
        char('A'+direction-1), ...
        DirectionNames{direction}));

    xlim(ax,[0 R]);

    legend(ax,Handles, ...
        {'Heat - REST1', ...
         'Heat - REST2', ...
         'Regularized - REST1', ...
         'Regularized - REST2'}, ...
        'Location','best','Box','off');

    localFormatAxes(ax,FontSize);

end


% Panels C and D: Index-matched retained power.
for direction = 1:2

    ax = nexttile;

    hold(ax,'on');

    Counter = 0;

    for method = 1:2

        for session = 1:2

            Values = DeltaPower{method}( ...
                :,:,session,direction);

            Counter = Counter+1;

            Handles(Counter) = localPlotDistribution( ...
                ax,KValues,Values,Colors(method+1,:), ...
                LineStyles{session}, ...
                LineWidth,ShadeAlpha);

        end

    end

    yline(ax,0,':k','HandleVisibility','off');

    xlabel(ax,'Effective harmonic count K');

    ylabel(ax,'Retained power difference (pp)');

    title(ax,sprintf('%s. %s - Index matching', ...
        char('C'+direction-1), ...
        DirectionNames{direction}));

    xlim(ax,[0 R]);

    legend(ax,Handles, ...
        {'Heat - REST1', ...
         'Heat - REST2', ...
         'Regularized - REST1', ...
         'Regularized - REST2'}, ...
        'Location','best','Box','off');

    localFormatAxes(ax,FontSize);

end


%% 3. Numerical characterization of spectral power

% Fraction of power contained in selected numbers
% of low- and high-frequency harmonics.
SelectedK = [1,5,10,20,50,100,108,150,200,216];

PowerSummary = table();

for session = 1:2

    for direction = 1:2

        for K = SelectedK

            if direction == 1

                Values = sum( ...
                    NormalizedPSD(1:K,:,session),1);

            else

                Values = sum( ...
                    NormalizedPSD(R-K+1:R,:,session),1);

            end

            Values = 100*Values(:);

            CurrentRow = table( ...
                string(SessionNames{session}), ...
                string(DirectionNames{direction}), ...
                K, ...
                mean(Values), ...
                prctile(Values,25), ...
                median(Values), ...
                prctile(Values,75), ...
                'VariableNames',{ ...
                    'Session','Direction','K', ...
                    'MeanPower','Q25', ...
                    'MedianPower','Q75'});

            PowerSummary = [
                PowerSummary;CurrentRow
                ];

        end

    end

end

disp(PowerSummary);


%% 4. Directional consistency of matching differences

% Quantify how frequently the observed differences
% follow the theoretical expectation for a PSD
% decreasing monotonically with harmonic index.
%
% Exclude the terminal identity configuration.

Nonterminal = 1:NumK-1;

SignTolerance = 1e-10;

ConsistencySummary = table();

for method = 1:2

    for session = 1:2

        for direction = 1:2

            ValuesK = DeltaK{method}( ...
                :,Nonterminal,session,direction);

            ValuesPower = DeltaPower{method}( ...
                :,Nonterminal,session,direction)/100;

            if direction == 1

                % Expected low-pass behavior:
                %   DeltaK > 0
                %   DeltaPower < 0
                ExpectedK = ValuesK > SignTolerance;

                ExpectedPower = ...
                    ValuesPower < -SignTolerance;

            else

                % Expected high-pass behavior:
                %   DeltaK < 0
                %   DeltaPower > 0
                ExpectedK = ValuesK < -SignTolerance;

                ExpectedPower = ...
                    ValuesPower > SignTolerance;

            end

            NumCases = numel(ValuesK);

            MethodNames = {'Heat','Regularized'};

            CurrentRow = table( ...
                string(MethodNames{method}), ...
                string(SessionNames{session}), ...
                string(DirectionNames{direction}), ...
                NumCases, ...
                100*nnz(ExpectedK)/NumCases, ...
                100*nnz(ExpectedPower)/NumCases, ...
                100*nnz(abs(ValuesK) <= ...
                    SignTolerance)/NumCases, ...
                100*nnz(abs(ValuesPower) <= ...
                    SignTolerance)/NumCases, ...
                'VariableNames',{ ...
                    'Method','Session','Direction', ...
                    'NumCases', ...
                    'ExpectedDeltaK_Percent', ...
                    'ExpectedDeltaPower_Percent', ...
                    'ZeroDeltaK_Percent', ...
                    'ZeroDeltaPower_Percent'});

            ConsistencySummary = [
                ConsistencySummary;CurrentRow
                ];

        end

    end

end

disp(ConsistencySummary);


%% 5. Rectangular power-matching characterization

% The rectangular power target was obtained from
% the corresponding rectangular index-matched
% filter. Consequently, the original cutoff should
% be sufficient in exact arithmetic.

ReferenceK = reshape(KValues,1,NumK,1,1);

RectangularPowerK = ...
    Results.EffectiveK(:,:,:,:,6);

RectangularDeltaK = ...
    RectangularPowerK-ReferenceK;

RectangularOvershoot = ...
    Results.RetainedPower(:,:,:,:,6) - ...
    Results.ReferencePower;

FallbackMask = Results.Fallback(:,:,:,:,6);

assert(~any(FallbackMask(:,Nonterminal,:,:),'all'));


% Distribution of selected harmonic count changes.
[UniqueDifferences,~,Group] = ...
    unique(RectangularDeltaK(:));

Counts = accumarray(Group,1);

RectangularSummary = table( ...
    UniqueDifferences, ...
    Counts, ...
    100*Counts/numel(RectangularDeltaK), ...
    'VariableNames',{ ...
        'DeltaK','NumConfigurations','Percentage'});

disp(RectangularSummary);


% Count nonterminal identity responses.
NumNonterminalIdentity = nnz( ...
    Results.IdentityResponse( ...
        :,Nonterminal,:,:,6));

fprintf('\nRectangular power matching:\n');

fprintf('Terminal fallback cases: %d/%d\n', ...
    nnz(FallbackMask),S*2*2);

fprintf('Nonterminal identity responses: %d\n', ...
    NumNonterminalIdentity);

fprintf('Configurations retaining additional harmonics: %d\n', ...
    nnz(RectangularDeltaK > 0));

fprintf('Configurations retaining fewer harmonics: %d\n', ...
    nnz(RectangularDeltaK < 0));


%% 6. Largest rectangular power overshoot

[MaxOvershoot,LinearIndex] = ...
    max(RectangularOvershoot(:));

[s,k,session,direction] = ind2sub( ...
    size(RectangularOvershoot),LinearIndex);

K = KValues(k);

N = RectangularPowerK(s,k,session,direction);

PSD_Current = NormalizedPSD(:,s,session);

if direction == 1

    Order = (1:R).';

else

    Order = (R:-1:1).';

end

ReferencePower = sum(PSD_Current(Order(1:K)));

AchievedPower = sum(PSD_Current(Order(1:N)));

if N > K

    AdditionalPower = ...
        sum(PSD_Current(Order(K+1:N)));

else

    AdditionalPower = 0;

end

fprintf('\nMaximum rectangular power overshoot:\n');

fprintf('Participant: %d\n', ...
    Results.SubjectIndices(s));

fprintf('Session: %s\n',SessionNames{session});

fprintf('Direction: %s\n',DirectionNames{direction});

fprintf('Reference cutoff: %d\n',K);

fprintf('Selected harmonic count: %d\n',N);

fprintf('Reference power: %.8f %%\n', ...
    100*ReferencePower);

fprintf('Achieved power: %.8f %%\n', ...
    100*AchievedPower);

fprintf('Overshoot: %.8f percentage points\n', ...
    100*MaxOvershoot);

fprintf('Power of additional harmonics: %.8f %%\n', ...
    100*AdditionalPower);


%% 7. Optional figure export

if ExportFigures

    Figures = [Fig1,Fig2,Fig3,Fig4];

    FigureNames = {
        'SpectralPowerDistribution'
        'EffectiveK_PowerMatching'
        'RetainedPower_IndexMatching'
        'SpectralMatching_Differences'
        };

    for f = 1:numel(Figures)

        savefig(Figures(f), ...
            fullfile(FigureRoot, ...
            [FigureNames{f},'.fig']));

        exportgraphics(Figures(f), ...
            fullfile(FigureRoot, ...
            [FigureNames{f},'.png']), ...
            'Resolution',300);

    end

end

disp('Spectral filter characterization completed.');


%% Local function - Median and interquartile range

function Handle = localPlotDistribution( ...
    ax,X,Values,Color,LineStyle,LineWidth,ShadeAlpha)

    X = X(:).';

    assert(size(Values,2) == numel(X));

    assert(all(isfinite(Values),'all'));

    Q25 = prctile(Values,25,1);

    Median = median(Values,1);

    Q75 = prctile(Values,75,1);

    fill(ax, ...
        [X,fliplr(X)], ...
        [Q25,fliplr(Q75)], ...
        Color, ...
        'FaceAlpha',ShadeAlpha, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    Handle = plot(ax,X,Median, ...
        'Color',Color, ...
        'LineStyle',LineStyle, ...
        'LineWidth',LineWidth);

end


%% Local function - Axes formatting

function localFormatAxes(ax,FontSize)

    set(ax, ...
        'FontSize',FontSize, ...
        'FontName','Helvetica', ...
        'LineWidth',1, ...
        'TickDir','out', ...
        'Box','off', ...
        'Layer','top');

end
