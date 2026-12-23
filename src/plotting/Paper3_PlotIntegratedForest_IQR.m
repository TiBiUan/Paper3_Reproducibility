function Fig = Paper3_PlotIntegratedForest_IQR(T)
% Paper3_PlotIntegratedForest_IQR
%
% Syntax
% ------
%   Fig = Paper3_PlotIntegratedForest_IQR(T)
%
% Description
% -----------
%   Generate the integrated structure-function-behavior
%   forest plot of Paper 3.
%
%   Structural and functional dissimilarities are
%   displayed alongside the corresponding effects
%   on behavioral prediction performance.
%
% Inputs
% ------
%   T : Integrated forest summary table returned by
%       Paper3_StatisticsIntegrated.
%
%       Expected dimensions:
%       56 rows, corresponding to 14 configurations,
%       two filtering directions and two sessions.
%
% Outputs
% -------
%   Fig : Handle to the generated MATLAB figure.
%
% Notes
% -----
%   Structural and functional intervals represent
%   interindividual interquartile ranges.
%
%   Structural and functional means are represented
%   by short vertical strokes.
%
%   Behavioral intervals represent corrected-resampled
%   95% confidence intervals, not Holm-adjusted intervals.
%
%   Square behavioral markers identify findings
%   satisfying the predefined cross-session replication
%   and minimum effect magnitude criteria.
%
%   Filled behavioral markers represent REST1.
%   Open behavioral markers represent REST2.
%
%   Blue markers represent low-pass filtering.
%   Red markers represent high-pass filtering.
%
%   All displayed statistical quantities are retrieved
%   directly from the input summary table.
%
%   No participant-level aggregation or inferential
%   statistical analysis is performed.
%
% Dependencies
% ------------
%   None.
%
% See also
% --------
%   Paper3_StatisticsIntegrated
%   Paper3_PlotExtendedBehaviorForest



    %% 1. Initialization
    
    assert(istable(T) && height(T)==56, ...
        'Expected a 56-row integrated forest table.');
    
    [~,FirstRow] = unique( ...
        string(T.Configuration),'stable');
    
    ConfigNames = string( ...
        T.Configuration(sort(FirstRow)));
    
    N = numel(ConfigNames);
    
    assert(N==14, ...
        'Expected 14 configurations.');
    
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
    
        YBase(i) = YBase(i+1) + 1.55 + ...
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
        'Position',[100 100 1550 780]);
    
    TL = tiledlayout(Fig,1,3, ...
        'TileSpacing','compact', ...
        'Padding','compact');
    
    ax = gobjects(1,3);
    
    for p = 1:3
    
        ax(p) = nexttile(TL,p);
    
        hold(ax(p),'on');
    
        ax(p).FontSize = 10;
    
        ax(p).YLim = [0,max(YBase)+1];
    
        ax(p).YDir = 'normal';
    
        ax(p).Box = 'off';
    
        ax(p).TickDir = 'out';
    
        grid(ax(p),'on');
    
        ax(p).YGrid = 'off';
    
        ax(p).XGrid = 'off';
    end
    
    
    %% 3.1. Methodological layer separators
    
    for i = 1:N-1
    
        if LayerForConfig(i) ~= LayerForConfig(i+1)
    
            SeparatorY = ...
                (YBase(i)+YBase(i+1))/2;
    
            for p = 1:3
    
                yline(ax(p),SeparatorY,':', ...
                    'Color',[0.70,0.70,0.70]);
            end
        end
    end
    
    
    
    %% 4. Integrated structure-function-behavior results
    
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
                'Expected two session rows per direction.');
    
            YS = YBase(i)+FilterShift(f);
    
    
            %% 4.2. Structural dissimilarity
    
            % Interindividual interquartile range.
    
            Q = [Rows.StructuralQ25(1), ...
                 Rows.StructuralQ75(1)];
    
            line(ax(1),Q,[YS,YS], ...
                'Color',Col, ...
                'LineWidth',1.2);
    
            % Mean integrated structural dissimilarity.
    
            X = Rows.StructuralIntegratedDistance(1);
    
            line(ax(1),[X,X],[YS-0.14,YS+0.14], ...
                'Color',Col, ...
                'LineWidth',0.8);
    
    
            %% 4.3. Resting-state session
    
            for s = 1:2
    
                RR = Rows(strcmpi( ...
                    string(Rows.Session),"REST"+s),:);
    
                assert(height(RR)==1, ...
                    'Missing session.');
    
                YY = YS+SessionShift(s);
    
                Face = Col;
    
                if s == 2
    
                    Face = 'w';
                end
    
    
                %% 4.3.1. Functional dissimilarity
    
                % Interindividual interquartile range.
    
                Q = [RR.FunctionalQ25, ...
                     RR.FunctionalQ75];
    
                line(ax(2),Q,[YY,YY], ...
                    'Color',Col, ...
                    'LineWidth',1.2);
    
                % Mean integrated functional dissimilarity.
    
                X = RR.FunctionalIntegratedDistance;
    
                line(ax(2),[X,X], ...
                    [YY-0.095,YY+0.095], ...
                    'Color',Col, ...
                    'LineWidth',0.8);
    
    
                %% 4.3.2. Behavioral prediction effects
    
                % Effect estimate and corrected-resampled
                % 95% confidence interval.
    
                X = RR.DeltaAUC;
    
                Lo = RR.DeltaAUC_CI_Lower;
    
                Hi = RR.DeltaAUC_CI_Upper;
    
                line(ax(3),[Lo,Hi],[YY,YY], ...
                    'Color',Col, ...
                    'LineWidth',1.1);
    
                line(ax(3),[Lo,Lo], ...
                    [YY-0.07,YY+0.07], ...
                    'Color',Col, ...
                    'LineWidth',1);
    
                line(ax(3),[Hi,Hi], ...
                    [YY-0.07,YY+0.07], ...
                    'Color',Col, ...
                    'LineWidth',1);
    
                % Cross-session finding marker.
    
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
    
                plot(ax(3),X,YY,Marker, ...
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
    
    ax(1).YTick = YTicks;
    
    ax(1).YTickLabel = ConfigNames(idx);
    
    ax(1).TickLabelInterpreter = 'none';
    
    for p = 2:3
    
        ax(p).YTick = YTicks;
    
        ax(p).YTickLabel = [];
    end
    
    
    %% 5.2. Axis labels and panel titles
    
    xlabel(ax(1), ...
        'Integrated structural dissimilarity');
    
    xlabel(ax(2), ...
        'Integrated functional dissimilarity');
    
    xlabel(ax(3), ...
        '\DeltaAUC (95% corrected CI)');
    
    title(ax(1),'A  Structure');
    
    title(ax(2),'B  Function');
    
    title(ax(3),'C  Behavior');
    
    xline(ax(3),0,'k--','LineWidth',1);
    
    
    %% 5.3. Legend
    
    HLow = plot(ax(3),NaN,NaN,'o', ...
        'MarkerFaceColor',CLow, ...
        'MarkerEdgeColor',CLow);
    
    HHigh = plot(ax(3),NaN,NaN,'o', ...
        'MarkerFaceColor',CHigh, ...
        'MarkerEdgeColor',CHigh);
    
    HREST2 = plot(ax(3),NaN,NaN,'o', ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k');
    
    HRetain = plot(ax(3),NaN,NaN,'s', ...
        'MarkerFaceColor','k', ...
        'MarkerEdgeColor','k');
    
    legend(ax(3),[HLow,HHigh,HREST2,HRetain], ...
        {'Low-pass','High-pass', ...
        'Open: REST2','Square: qualifying'}, ...
        'Location','southoutside', ...
        'Orientation','horizontal', ...
        'Box','off');
    
    
    %% 5.4. Axis limits
    
    xlim(ax(1),[0,0.9]);
    
    xlim(ax(2),[0,0.9]);
end