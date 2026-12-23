function [] = GSPTB_PlotPaper3Curves(Results,KValues,Metric,...
    FactorIndex,ErrorType,DisplayName,CurveNames,Colors,YL)

    RibbonAlpha = 0.1;
    LineWidth = 2;

    figure('Color','w','Position',[100 100 1150 750]);
    
    T = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    
    % Number of cases to plot
    n_toplot = numel(Results);

    
    for session = 1:2
        for filter = 1:2
            for c = 1:n_toplot
        
                ax = nexttile(T,(session-1)*2+filter);
                
                hold(ax,'on');
                
                h = gobjects(1,4);
                
                A = Results{c}.(Metric);
                
                Y = reshape(A(:,:,FactorIndex,session,filter),numel(KValues),[]);
                
                mu = mean(Y,2,'omitnan');
                sd = std(Y,0,2,'omitnan');
                n = sum(isfinite(Y),2);
                
                switch lower(ErrorType)
                
                    case 'std'
                        Lower = mu - sd;
                        Upper = mu + sd;
                
                    case 'se'
                        err = sd ./ sqrt(n);
                        Lower = mu - err;
                        Upper = mu + err;
                
                    case 'iqr'
                        Lower = prctile(Y,25,2);
                        Upper = prctile(Y,75,2);
                
                    case 'none'
                        Lower = mu;
                        Upper = mu;
                
                    otherwise
                        error('ErrorType must be STD, SE, IQR, or None.');
                end
                
                % Require at least two valid evaluations for uncertainty ribbons.
                Lower(n<2) = NaN;
                Upper(n<2) = NaN;
                
                valid = isfinite(mu) & isfinite(Lower) & isfinite(Upper);
                
                if any(valid) && ~strcmpi(ErrorType,'None')
                
                    % Contiguous valid segments
                    edges = diff([false;valid;false]);
                
                    starts = find(edges==1);
                    stops = find(edges==-1)-1;
                
                    for j = 1:numel(starts)
                
                        idx = starts(j):stops(j);
                
                        xx = KValues(idx);
                        xx = xx(:);
                
                        fill(ax, ...
                            [xx;flipud(xx)], ...
                            [Lower(idx);flipud(Upper(idx))], ...
                            Colors(c,:), ...
                            'FaceAlpha',RibbonAlpha, ...
                            'EdgeColor','none', ...
                            'HandleVisibility','off');
                
                    end
                end
                
                plot([KValues(1),KValues(end)],[0,0],'k--','LineWidth',1);

                h(c) = plot(ax,KValues,mu,'Color',Colors(c,:), ...
                    'LineWidth',LineWidth,'DisplayName',DisplayName);
                
                if any(n<100)
                    fprintf('%s, REST%d, filter %d: minimum available folds = %d\n', ...
                        DisplayName,session,filter,min(n));
                end
                
                FilterNames = {'Low','High'};
                
                %title(ax,sprintf('REST%d - %s-pass',session,FilterNames{filter}));
                
                %xlabel(ax,'Spectral cutoff K');
                %ylabel(ax,strrep(Metric,'_','\_'));
                
                xlim(ax,[KValues(1),KValues(end)]);
                ylim(YL);
                
                grid(ax,'on'); 
                box(ax,'off');
                
                set(ax,'FontName','Arial','FontSize',11,'LineWidth',0.8, ...
                    'GridAlpha',0.12,'Layer','top');
            end
        end
    end
    
    %legend(CurveNames);

    %FactorNames = {'Mental Health','Cognition','Processing Speed','Substance Use'};
    
    %title(T,sprintf('%s | %s | Mean \pm %s across outer evaluations', ...
        %FactorNames{FactorIndex},strrep(Metric,'_','\_'),upper(ErrorType)), ...
        %'FontWeight','bold');
end