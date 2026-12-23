function Figures = GSPTB_PlotStructureFunction(Out, Opts, Behavior)
% GSPTB_PlotStructureFunction
% Plot Structure, Function, Hungarian and Behavior results.
%
% Figures = GSPTB_PlotStructureFunction(Out)
% Figures = GSPTB_PlotStructureFunction(Out,Opts)
% Figures = GSPTB_PlotStructureFunction(Out,Opts,Behavior)
%
% INPUT
% Out:
%   .KValues              [1 x NK]
%   .ProjectorLow         [N x NK x C]
%   .ProjectorHigh        [N x NK x C]
%   .FCSimilarity         [N x Session x Direction x NK x C]
%   .HungarianPerHarmonic [N x R x C]
%
% Behavior (optional):
%   .R2Baseline [NK x Folds x Factors x Sessions x Directions]
%   .R2Alt      cell array containing C arrays of the same size
%   .FactorIndex  (default 2, Cognition)
%   .FactorName   (default 'Cognition')
%   .BaselineName (default 'Baseline')
%   .BaselineColor (default [0.2 0.2 0.2])
%
% Opts (optional):
%   .ConditionNames
%   .Colors          [C x 3]
%   .Band            'sd', 'sem', or 'none'
%   .BandScale       default 1
%   .Alpha           default 0.17
%   .LineWidth       default 1.8
%   .ShowHungarian   default true
%   .StructureYLim   default [0 1]
%   .FunctionYLim    default [-1 1]
%   .BehaviorYLim    optional
%   .SessionNames
%   .DirectionNames
%   .TitlePrefix     default 'Layer 2'
%   .Visible         default 'on'
%
% Bands summarize variability across subjects or prediction folds.
% They are NOT family-aware confidence intervals.

if nargin < 2 || isempty(Opts)
    Opts = struct;
end

if nargin < 3
    Behavior = [];
end

Opts = defaultOpt(Opts,'Band','sd');
Opts = defaultOpt(Opts,'BandScale',1);
Opts = defaultOpt(Opts,'Alpha',0.17);
Opts = defaultOpt(Opts,'LineWidth',1.8);
Opts = defaultOpt(Opts,'ShowHungarian',true);
Opts = defaultOpt(Opts,'StructureYLim',[0 1]);
Opts = defaultOpt(Opts,'FunctionYLim',[-1 1]);
Opts = defaultOpt(Opts,'TitlePrefix','Layer 2');
Opts = defaultOpt(Opts,'Visible','on');

assert(isfield(Out,'KValues') && ...
       isfield(Out,'ProjectorLow') && ...
       isfield(Out,'ProjectorHigh'), ...
       'Missing structural similarity fields.');

K = double(Out.KValues(:)');
N = size(Out.ProjectorLow,1);
NK = numel(K);
C = size(Out.ProjectorLow,3);

assert(size(Out.ProjectorLow,2)==NK && ...
       size(Out.ProjectorHigh,2)==NK && ...
       size(Out.ProjectorHigh,1)==N && ...
       size(Out.ProjectorHigh,3)==C, ...
       'Projector dimensions are inconsistent.');

%% Condition labels

if isfield(Opts,'ConditionNames')
    names = cellstr(string(Opts.ConditionNames));
elseif isfield(Out,'ConditionNames')
    names = cellstr(string(Out.ConditionNames));
else
    names = arrayfun(@(c)sprintf('Condition %d',c), ...
        1:C,'UniformOutput',false);
end

assert(numel(names)==C, ...
    'ConditionNames must have C entries.');

if ~isfield(Opts,'Colors')
    Opts.Colors = lines(C);
end

assert(isequal(size(Opts.Colors),[C 3]), ...
    'Colors must be C x 3.');

assert(any(strcmpi(Opts.Band,{'sd','sem','none'})), ...
    'Band must be sd, sem or none.');

assert(Opts.Alpha>=0 && Opts.Alpha<=1, ...
    'Alpha must be between 0 and 1.');

Figures = struct( ...
    'Structure',[], ...
    'Function',[], ...
    'Hungarian',[], ...
    'Behavior',[]);

%% 1. Structural subspace similarity

% Number of harmonics
R = max(K);

Figures.Structure = figure( ...
    'Color','w', ...
    'Visible',Opts.Visible, ...
    'Name',[Opts.TitlePrefix ' - Structure'], ...
    'Position',[100 100 1100 440]);

t = tiledlayout(Figures.Structure,1,2, ...
    'TileSpacing','compact','Padding','compact');

for d = 1:2

    ax = nexttile(t,d);
    hold(ax,'on');

    if d == 1

        % Low-frequency projector:
        % First K harmonics are retained
        A = Out.ProjectorLow;
        KPlot = K;

        ttl = 'Low-frequency subspace';

    else

        % High-frequency projector:
        % Original computation retained harmonics K+1:R,
        % corresponding to R-K retained high-frequency harmonics.
        KHigh = R-K;

        % Sort by increasing number of retained harmonics
        [KPlot,idx] = sort(KHigh,'ascend');

        % Reorder projector similarities accordingly
        A = Out.ProjectorHigh(:,idx,:);

        % Remove empty subspace (KPlot = 0)
        valid = KPlot > 0;
        KPlot = KPlot(valid);
        A = A(:,valid,:);

        ttl = 'High-frequency subspace';

    end

    % Plot each structural condition
    for c = 1:C

        Y = reshape(A(:,:,c),N,numel(KPlot));

        drawCurve(ax,KPlot,Y,Opts.Colors(c,:),Opts,true);

    end

    %title(ax,ttl);
    %xlabel(ax,'Number of retained harmonics');
    %ylabel(ax,'Projector similarity');

    ylim(ax,Opts.StructureYLim);
    xlim(ax,[min(K) R]);

    grid(ax,'on');
    box(ax,'off');

end

%legend(nexttile(t,1),names, ...
%    'Location','best','Box','off');

%title(t,[Opts.TitlePrefix ...
%    ' | Structural subspace similarity']);


%% 2. Functional connectivity similarity

if isfield(Out,'FCSimilarity') && ...
        ~isempty(Out.FCSimilarity)

    F = Out.FCSimilarity;

    ns = size(F,2);
    nd = size(F,3);

    assert(size(F,1)==N && ...
           size(F,4)==NK && ...
           size(F,5)==C, ...
           'FCSimilarity dimensions are inconsistent.');

    if ~isfield(Opts,'SessionNames')
        if ns==2
            Opts.SessionNames = {'REST1','REST2'};
        else
            Opts.SessionNames = arrayfun( ...
                @(i)sprintf('Session %d',i), ...
                1:ns,'UniformOutput',false);
        end
    end

    if ~isfield(Opts,'DirectionNames')
        if nd==2
            Opts.DirectionNames = {'Low','High'};
        else
            Opts.DirectionNames = arrayfun( ...
                @(i)sprintf('Direction %d',i), ...
                1:nd,'UniformOutput',false);
        end
    end

    assert(numel(Opts.SessionNames)==ns && ...
           numel(Opts.DirectionNames)==nd, ...
           'Session or direction labels have wrong lengths.');

    Figures.Function = figure( ...
        'Color','w', ...
        'Visible',Opts.Visible, ...
        'Name',[Opts.TitlePrefix ' - Function'], ...
        'Position',[130 130 1100 730]);

    tf = tiledlayout(Figures.Function,ns,nd, ...
        'TileSpacing','compact','Padding','compact');

    for s = 1:ns
        for d = 1:nd

            ax = nexttile(tf,(s-1)*nd+d);
            hold(ax,'on');

            for c = 1:C
                Y = reshape(F(:,s,d,:,c),N,NK);

                drawCurve(ax,K,Y, ...
                    Opts.Colors(c,:),Opts,false);
            end

            %title(ax,[ ...
            %    char(string(Opts.SessionNames{s})) ...
            %    ' | ' ...
            %    char(string(Opts.DirectionNames{d}))]);

            %xlabel(ax,'Spectral cutoff K');
            %ylabel(ax,'FC similarity (Pearson r)');

            ylim(ax,Opts.FunctionYLim);
            xlim(ax,[min(K) max(K)]);

            grid(ax,'on');
            box(ax,'off');
        end
    end

    %legend(nexttile(tf,1),names, ...
    %    'Location','best','Box','off');

    %title(tf,[Opts.TitlePrefix ...
    %    ' | Functional connectivity similarity']);
end

%% 3. Harmonic-wise Hungarian similarity

if Opts.ShowHungarian && ...
        isfield(Out,'HungarianPerHarmonic') && ...
        ~isempty(Out.HungarianPerHarmonic) && ...
        any(isfinite(Out.HungarianPerHarmonic(:)))

    H = Out.HungarianPerHarmonic;

    assert(size(H,1)==N && size(H,3)==C, ...
        'Hungarian dimensions are inconsistent.');

    R = size(H,2);

    Figures.Hungarian = figure( ...
        'Color','w', ...
        'Visible',Opts.Visible, ...
        'Name',[Opts.TitlePrefix ' - Hungarian'], ...
        'Position',[160 160 850 420]);

    ax = axes(Figures.Hungarian);
    hold(ax,'on');

    for c = 1:C
        Y = reshape(H(:,:,c),N,R);

        drawCurve(ax,1:R,Y, ...
            Opts.Colors(c,:),Opts,true);
    end

    xlabel(ax,'Baseline harmonic index');
    ylabel(ax,'Matched squared overlap');

    %title(ax,[Opts.TitlePrefix ...
    %    ' | Harmonic-wise Hungarian similarity']);

    ylim(ax,[0 1]);
    xlim(ax,[1 R]);

    grid(ax,'on');
    box(ax,'off');

    %legend(ax,names,'Location','best','Box','off');
end

%% 4. Behavioral prediction

if ~isempty(Behavior)

    assert(isfield(Behavior,'R2Baseline') && ...
           isfield(Behavior,'R2Alt'), ...
           'Behavior requires R2Baseline and R2Alt.');

    if ~isfield(Behavior,'FactorIndex')
        Behavior.FactorIndex = 2;
    end

    if ~isfield(Behavior,'FactorName')
        Behavior.FactorName = 'Cognition';
    end

    if ~isfield(Behavior,'BaselineName')
        Behavior.BaselineName = 'Baseline';
    end

    if ~isfield(Behavior,'BaselineColor')
        Behavior.BaselineColor = [0.20 0.20 0.20];
    end

    assert(iscell(Behavior.R2Alt) && ...
           numel(Behavior.R2Alt)==C, ...
           'R2Alt must contain C cell entries.');

    B = Behavior.R2Baseline;

    % [K x Fold x Factor x Session x Direction]
    sz = size(B,1:5);

    assert(sz(1)==NK && sz(2)>=2 && ...
           Behavior.FactorIndex>=1 && ...
           Behavior.FactorIndex<=sz(3), ...
           'Invalid baseline R2 dimensions or factor index.');

    for c = 1:C
        assert(isequal(size(Behavior.R2Alt{c},1:5),sz), ...
            'Alternative R2 dimensions must match baseline.');
    end

    nsB = sz(4);
    ndB = sz(5);

    if ~isfield(Opts,'SessionNames')
        if nsB==2
            Opts.SessionNames = {'REST1','REST2'};
        else
            Opts.SessionNames = arrayfun( ...
                @(i)sprintf('Session %d',i), ...
                1:nsB,'UniformOutput',false);
        end
    end

    if ~isfield(Opts,'DirectionNames')
        if ndB==2
            Opts.DirectionNames = {'Low','High'};
        else
            Opts.DirectionNames = arrayfun( ...
                @(i)sprintf('Direction %d',i), ...
                1:ndB,'UniformOutput',false);
        end
    end

    assert(numel(Opts.SessionNames)==nsB && ...
           numel(Opts.DirectionNames)==ndB, ...
           'Behavior session/direction labels are inconsistent.');

    Figures.Behavior = figure( ...
        'Color','w', ...
        'Visible',Opts.Visible, ...
        'Name',[Opts.TitlePrefix ' - Behavior'], ...
        'Position',[180 180 1100 730]);

    tb = tiledlayout(Figures.Behavior,nsB,ndB, ...
        'TileSpacing','compact','Padding','compact');

    for ss = 1:nsB
        for dd = 1:ndB

            ax = nexttile(tb,(ss-1)*ndB+dd);
            hold(ax,'on');

            % Baseline predictions: [Folds x K]
            YBase = reshape( ...
                B(:,:,Behavior.FactorIndex,ss,dd), ...
                NK,sz(2))';
            
            % Plot paired differences relative to baseline
            for c = 1:C
            
                A = Behavior.R2Alt{c};
            
                YAlt = reshape( ...
                    A(:,:,Behavior.FactorIndex,ss,dd), ...
                    NK,sz(2))';
            
                YDelta = YAlt - YBase;
            
                drawCurve(ax,K,YDelta, ...
                    Opts.Colors(c,:),Opts,false);
            end
            
            % Reference: no change relative to baseline
            yline(ax,0,'k--','LineWidth',1, ...
                'HandleVisibility','off');

            title(ax,[ ...
                char(string(Opts.SessionNames{ss})) ...
                ' | ' ...
                char(string(Opts.DirectionNames{dd}))]);

            xlabel(ax,'Spectral cutoff K');
            ylabel(ax,'\Delta adjusted R^2 (alternative - baseline)');

            xlim(ax,[min(K) max(K)]);

            grid(ax,'on');
            box(ax,'off');

            if isfield(Opts,'BehaviorYLim') && ...
                    ~isempty(Opts.BehaviorYLim)
                ylim(ax,Opts.BehaviorYLim);
            end
        end
    end

    %legend(nexttile(tb,1), ...
        %[names(:)], ...
        %'Location','best','Box','off');

    title(tb,[Opts.TitlePrefix ' | ' ...
        char(string(Behavior.FactorName)) ...
        ' prediction']);
end

end

%% Helper: mean curve and shaded variability

function drawCurve(ax,x,Y,color,Opts,bounded)

% Y: observations x spectral positions

valid = isfinite(Y);
n = sum(valid,1);

Z = Y;
Z(~valid) = 0;

mu = sum(Z,1)./max(n,1);
mu(n==0) = NaN;

D = Y-mu;
D(~valid) = 0;

sd = sqrt(sum(D.^2,1)./max(n-1,1));
sd(n<2) = NaN;

switch lower(Opts.Band)

    case 'sd'
        spread = sd*Opts.BandScale;

    case 'sem'
        spread = (sd./sqrt(n))*Opts.BandScale;

    otherwise
        spread = nan(size(sd));
end

if ~strcmpi(Opts.Band,'none')

    lo = mu-spread;
    hi = mu+spread;

    % Only similarity measures have theoretical [0,1] bounds.
    if bounded
        lo = max(0,lo);
        hi = min(1,hi);
    end

    ok = isfinite(x) & isfinite(lo) & isfinite(hi);

    segments = contiguousSegments(ok);

    for j = 1:size(segments,1)

        idx = segments(j,1):segments(j,2);

        if numel(idx)<2
            continue
        end

        patch(ax, ...
            [x(idx) fliplr(x(idx))], ...
            [lo(idx) fliplr(hi(idx))], ...
            color, ...
            'FaceAlpha',Opts.Alpha, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end
end

plot(ax,x,mu, ...
    'Color',color, ...
    'LineWidth',Opts.LineWidth);

set(ax,'FontName','Arial','FontSize',11,'LineWidth',0.8, ...
                    'GridAlpha',0.12,'Layer','top');
end

%% Helper: contiguous valid segments

function segments = contiguousSegments(mask)

a = diff([false mask false]);

segments = [find(a==1)' find(a==-1)'-1];

end

%% Helper: default option

function Opts = defaultOpt(Opts,key,value)

if ~isfield(Opts,key) || isempty(Opts.(key))
    Opts.(key) = value;
end

end
