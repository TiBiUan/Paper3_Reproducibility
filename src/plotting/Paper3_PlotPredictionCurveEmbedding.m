function Figures = Paper3_PlotPredictionCurveEmbedding(Out)
% Paper3_PlotPredictionCurveEmbedding
%
% Syntax
% ------
%   Figures = Paper3_PlotPredictionCurveEmbedding(Out)
%
% Description
% -----------
%   Plot the saved cross-layer prediction curve embeddings
%   separately for low- and high-pass filtering.
%
%   Historical graphical conventions are preserved.
%   Circles represent REST1, squares represent REST2,
%   and connecting segments link matching configurations.
%
% Inputs
% ------
%   Out : Output of Paper3_EmbedPredictionCurves.
%
% Outputs
% -------
%   Figures : Two figure handles, corresponding to
%             low- and high-pass filtering.
%
% Notes
% -----
%   No distances, embeddings or statistical quantities
%   are recomputed.
%
% Dependencies
% ------------
%   None.
%
% See also
% --------
%   Paper3_EmbedPredictionCurves
%   Paper3_ConsolidatePredictionCurves



    %% 1. Initialization
    
    Figures = gobjects(2,1);
    
    % Historical ColorBrewer Set2 palette.
    
    CM = [ ...
        102,194,165; ...
        252,141, 98; ...
        141,160,203; ...
        231,138,195; ...
        166,216, 84; ...
        255,217, 47; ...
        229,196,148]/255;
    
    
    
    %% 2. Plot each filtering direction
    
    for d = 1:2
    
        D = Out.Direction(d);
    
        M = D.Metadata;
    
        XY = D.XYSession;
    
        NumConfigurations = height(M);
    
        Figures(d) = figure( ...
            'Color','w', ...
            'Name',sprintf('%s MDS - %s', ...
            upper(Out.Method),D.Direction));
    
        ax = axes(Figures(d));
    
        hold(ax,'on');
    
    
        %% 2.1. Connect matching configurations
    
        for c = 1:NumConfigurations
    
            plot(ax, ...
                squeeze(XY(c,1,:)), ...
                squeeze(XY(c,2,:)), ...
                '-', ...
                'Color',[0.7,0.7,0.7], ...
                'LineWidth',0.7, ...
                'HandleVisibility','off');
        end
    
    
        %% 2.2. Plot methodological alternatives
    
        for L = 1:7
    
            idx = find(M.Layer == L & ~M.IsBaseline);
    
            if isempty(idx)
    
                continue
            end
    
            scatter(ax, ...
                XY(idx,1,1),XY(idx,2,1), ...
                48,CM(L,:),'o','filled', ...
                'DisplayName',sprintf('Layer %d',L));
    
            scatter(ax, ...
                XY(idx,1,2),XY(idx,2,2), ...
                48,CM(L,:),'s','filled', ...
                'HandleVisibility','off');
        end
    
    
        %% 2.3. Plot the reference configuration
    
        idx = find(M.IsBaseline);
    
        if ~isempty(idx)
    
            scatter(ax, ...
                XY(idx,1,1),XY(idx,2,1), ...
                48,'k','o','filled', ...
                'DisplayName','Baseline');
    
            scatter(ax, ...
                XY(idx,1,2),XY(idx,2,2), ...
                48,'k','s','filled', ...
                'HandleVisibility','off');
        end
    
    
        %% 2.4. Final graphical settings
    
        scatter(ax,NaN,NaN,48, ...
            [0.4,0.4,0.4],'o','filled', ...
            'DisplayName','REST1 (circle)');
    
        scatter(ax,NaN,NaN,48, ...
            [0.4,0.4,0.4],'s','filled', ...
            'DisplayName','REST2 (square)');
    
        xlabel(ax,'MDS 1');
    
        ylabel(ax,'MDS 2');
    
        title(ax,sprintf( ...
            '%s | %s | Stress %.3f | Positive variance %.1f%%', ...
            upper(Out.Method), ...
            D.Direction, ...
            D.Stress1, ...
            100*D.PositiveVariance2D));
    
        grid(ax,'off');
    
        box(ax,'on');
    
        % legend(ax,'Location','bestoutside');
    end
end