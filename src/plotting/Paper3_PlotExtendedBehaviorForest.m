function Fig = Paper3_PlotExtendedBehaviorForest(T)
% Paper3_PlotExtendedBehaviorForest
%
% Syntax
% ------
%   Fig = Paper3_PlotExtendedBehaviorForest(T)
%
% Description
% -----------
%   Generate the extended behavioral forest plot
%   across the seven methodological layers of Paper 3.
%
%   Each configuration is represented by four estimates,
%   corresponding to two filtering directions and two
%   resting-state sessions.
%
% Inputs
% ------
%   T : Extended behavioral forest summary table
%       returned by Paper3_StatisticsIntegrated.
%
%       Expected dimensions:
%       108 rows, corresponding to 27 configurations,
%       two filtering directions and two sessions.
%
% Outputs
% -------
%   Fig : Handle to the generated MATLAB figure.
%
% Notes
% -----
%   Intervals represent corrected-resampled 95%
%   confidence intervals, not Holm-adjusted intervals.
%
%   Square markers identify findings satisfying the
%   predefined cross-session replication and minimum
%   effect magnitude criteria.
%
%   Filled markers represent REST1.
%   Open markers represent REST2.
%
%   Blue markers represent low-pass filtering.
%   Red markers represent high-pass filtering.
%
%   No statistical quantities are recomputed.
%
% Dependencies
% ------------
%   None.
%
% See also
% --------
%   Paper3_StatisticsIntegrated
%   Paper3_PlotIntegratedForest_IQR



    %% 1. Initialization
    
    assert(istable(T) && height(T)==108, ...
        'Expected 108 rows (27 configurations).');
    
    [~,FirstRow] = unique( ...
        string(T.Configuration),'stable');
    
    ConfigNames = string( ...
        T.Configuration(sort(FirstRow)));
    
    N = numel(ConfigNames);
    
    assert(N==27, ...
        'Expected 27 configurations.');
    
    LayerForConfig = zeros(N,1);
    
    for i = 1:N
    
        idx = find( ...
            string(T.Configuration)==ConfigNames(i),1);
    
        LayerForConfig(i) = T.Layer(idx);
    end
    
    
    
    %% 2. Graphical parameters
    
    
    %% 2.1. Vertical configuration positions
    
    YBase = zeros(N,1);
    
    YBase(N) = 1;
    
    for i = N-1:-1:1
    
        YBase(i) = YBase(i+1) + 1.5 + ...
            0.9*(LayerForConfig(i) ~= ...
            LayerForConfig(i+1));
    end
    
    
    %% 2.2. Colors and marker positions
    
    CLow = [53,100,167]/255;
    
    CHigh = [163,42,49]/255;
    
    SessionShift = [0.13,-0.13];
    
    FilterShift = [0.36,-0.36];
    
    
    
    %% 3. Figure initialization
    
    Fig = figure( ...
        'Color','w', ...
        'Position',[100 60 1150 1150]);
    
    ax = axes(Fig);
    
    hold(ax,'on');
    
    ax.FontSize = 10;
    
    ax.YLim = [0,max(YBase)+1];
    
    ax.YDir = 'normal';
    
    ax.Box = 'off';
    
    ax.TickDir = 'out';
    
    grid(ax,'on');
    
    ax.YGrid = 'off';
    
    ax.XGrid = 'off';
    
    
    %% 3.1. Methodological layer separators
    
    for i = 1:N-1
    
        if LayerForConfig(i) ~= LayerForConfig(i+1)
    
            SeparatorY = ...
                (YBase(i)+YBase(i+1))/2;
    
            yline(ax,SeparatorY,':', ...
                'Color',[0.72,0.72,0.72]);
        end
    end
    
    
    %% 3.2. Reference line
    
    xline(ax,0,'k--','LineWidth',1);
    
    
    
    %% 4. Behavioral prediction effects
    
    for i = 1:N
    
    
        %% 4.1. Filtering direction
    
        for f = 1:2
    
            if f == 1
    
                Direction = "Low";
    
                Col = CLow;
    
            else
    
                Direction = "High";
    
                Col = CHigh;
            end
    
            idx = ...
                string(T.Configuration)==ConfigNames(i) & ...
                strcmpi(string(T.Direction),Direction);
    
            Rows = T(idx,:);
    
            assert(height(Rows)==2, ...
                'Expected two sessions per direction.');
    
    
            %% 4.2. Resting-state session
    
            for s = 1:2
    
                RR = Rows(strcmpi( ...
                    string(Rows.Session),"REST"+s),:);
    
                assert(height(RR)==1, ...
                    'Missing session.');
    
                YY = YBase(i) + ...
                    FilterShift(f) + SessionShift(s);
    
                Face = Col;
    
                if s == 2
    
                    Face = 'w';
                end
    
    
                %% 4.2.1. Effect estimate and interval
    
                X = RR.DeltaAUC;
    
                Lo = RR.DeltaAUC_CI_Lower;
    
                Hi = RR.DeltaAUC_CI_Upper;
    
                line(ax,[Lo,Hi],[YY,YY], ...
                    'Color',Col, ...
                    'LineWidth',1.1);
    
                line(ax,[Lo,Lo],[YY-0.075,YY+0.075], ...
                    'Color',Col, ...
                    'LineWidth',1);
    
                line(ax,[Hi,Hi],[YY-0.075,YY+0.075], ...
                    'Color',Col, ...
                    'LineWidth',1);
    
    
                %% 4.2.2. Cross-session finding marker
    
                Flag = RR.RetainInMainText;
    
                if iscell(Flag) || ...
                        isstring(Flag) || ischar(Flag)
    
                    Flag = strcmpi(string(Flag),'true');
                end
    
                if Flag
    
                    Marker = 's';
    
                else
    
                    Marker = 'o';
                end
    
                plot(ax,X,YY,Marker, ...
                    'MarkerSize',5, ...
                    'MarkerFaceColor',Face, ...
                    'MarkerEdgeColor',Col, ...
                    'LineWidth',1+0.5*logical(Flag));
            end
        end
    end
    
    
    
    %% 5. Axis labels and legend
    
    
    %% 5.1. Configuration labels
    
    [YTicks,idx] = sort(YBase);
    
    ax.YTick = YTicks;
    
    ax.YTickLabel = ConfigNames(idx);
    
    ax.TickLabelInterpreter = 'none';
    
    xlabel(ax,'\DeltaAUC (95% corrected CI)');
    
    title(ax, ...
        'Behavioral effects across seven methodological layers');
    
    
    %% 5.2. Legend
    
    HLow = plot(ax,NaN,NaN,'o', ...
        'MarkerFaceColor',CLow, ...
        'MarkerEdgeColor',CLow);
    
    HHigh = plot(ax,NaN,NaN,'o', ...
        'MarkerFaceColor',CHigh, ...
        'MarkerEdgeColor',CHigh);
    
    HREST2 = plot(ax,NaN,NaN,'o', ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k');
    
    HRetain = plot(ax,NaN,NaN,'s', ...
        'MarkerFaceColor','k', ...
        'MarkerEdgeColor','k');
    
    legend(ax,[HLow,HHigh,HREST2,HRetain], ...
        {'Low-pass','High-pass', ...
        'Open: REST2','Square: replicated criterion'}, ...
        'Location','southoutside', ...
        'Orientation','horizontal', ...
        'Box','off');
end