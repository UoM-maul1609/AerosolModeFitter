function lognormal_mode_fitter
% LOGNORMAL_MODE_FITTER Interactive fitting of multiple aerosol lognormal modes.
%
% Input file: two numeric columns
%   column 1: particle diameter
%   column 2: dN/dlog10(D) or dN/dln(D)
%
% Internally, diameter is converted to micrometres and concentration to
% cm^-3. The fit minimizes residuals in log10(dN/dlnD), which usually gives
% a much more balanced fit across a wide dynamic range than linear least
% squares.
%
% Requires Optimization Toolbox (lsqnonlin). Signal Processing Toolbox is
% not required; automatic guesses use a toolbox-free peak finder.

    S = struct();
    S.D_um = [];
    S.y_ln_cm3 = [];
    S.file = '';
    S.fit = [];
    S.preservePlotLimits = true;

    fig = uifigure('Name','Multi-lognormal aerosol mode fitter', ...
        'Position',[80 80 1450 820]);
    root = uigridlayout(fig,[1 2]);
    root.ColumnWidth = {390,'1x'};
    root.Padding = [8 8 8 8];
    root.ColumnSpacing = 8;

    left = uipanel(root,'Title','Controls');
    left.Layout.Row = 1; left.Layout.Column = 1;
    gl = uigridlayout(left,[18 2]);
    gl.RowHeight = {30,30,30,30,30,30,30,30,30,30,'1x',30,30,30,30,30,30,30};
    gl.ColumnWidth = {150,'1x'};
    gl.Padding = [8 8 8 8];

    bLoad = uibutton(gl,'Text','Load CSV / text file','ButtonPushedFcn',@loadFile);
    bLoad.Layout.Row = 1; bLoad.Layout.Column = [1 2];

    lab = uilabel(gl,'Text','Diameter unit'); lab.Layout.Row = 2; lab.Layout.Column = 1;
    ddD = uidropdown(gl,'Items',{'nm','um','mm','m'},'Value','um');
    ddD.Layout.Row = 2; ddD.Layout.Column = 2;

    lab = uilabel(gl,'Text','Concentration unit'); lab.Layout.Row = 3; lab.Layout.Column = 1;
    ddC = uidropdown(gl,'Items',{'cm^-3','m^-3'},'Value','cm^-3');
    ddC.Layout.Row = 3; ddC.Layout.Column = 2;

    lab = uilabel(gl,'Text','Input distribution'); lab.Layout.Row = 4; lab.Layout.Column = 1;
    ddLog = uidropdown(gl,'Items',{'dN/dlog10D','dN/dlnD'},'Value','dN/dlog10D');
    ddLog.Layout.Row = 4; ddLog.Layout.Column = 2;

    lab = uilabel(gl,'Text','Number of modes'); lab.Layout.Row = 5; lab.Layout.Column = 1;
    spModes = uispinner(gl,'Limits',[1 12],'RoundFractionalValues','on','Value',3, ...
        'ValueChangedFcn',@modeCountChanged);
    spModes.Layout.Row = 5; spModes.Layout.Column = 2;

    bGuess = uibutton(gl,'Text','Automatic initial guesses','ButtonPushedFcn',@autoGuess);
    bGuess.Layout.Row = 6; bGuess.Layout.Column = [1 2];

    lab = uilabel(gl,'Text','Random starts'); lab.Layout.Row = 7; lab.Layout.Column = 1;
    spStarts = uispinner(gl,'Limits',[1 200],'RoundFractionalValues','on','Value',25);
    spStarts.Layout.Row = 7; spStarts.Layout.Column = 2;

    lab = uilabel(gl,'Text','Fit floor (fraction max)'); lab.Layout.Row = 8; lab.Layout.Column = 1;
    efFloor = uieditfield(gl,'numeric','Limits',[1e-12 0.5],'Value',1e-6);
    efFloor.Layout.Row = 8; efFloor.Layout.Column = 2;

    cbWeight = uicheckbox(gl,'Text','Weight approximately by log-bin spacing','Value',true);
    cbWeight.Layout.Row = 9; cbWeight.Layout.Column = [1 2];

    lab = uilabel(gl,'Text','Mode parameters and bounds','FontWeight','bold');
    lab.Layout.Row = 10; lab.Layout.Column = [1 2];

    tbl = uitable(gl);
    tbl.Layout.Row = 11; tbl.Layout.Column = [1 2];
    tbl.ColumnName = {'N guess','N lower','N upper','Dg guess (um)','Dg lower','Dg upper','sigma guess','sigma lower','sigma upper'};
    tbl.ColumnEditable = true(1,9);
    tbl.ColumnWidth = {72 72 72 90 78 78 82 78 78};

    bFit = uibutton(gl,'Text','FIT','FontWeight','bold','ButtonPushedFcn',@runFit);
    bFit.Layout.Row = 12; bFit.Layout.Column = [1 2];

    bExport = uibutton(gl,'Text','Export fitted modes CSV','Enable','off','ButtonPushedFcn',@exportFit);
    bExport.Layout.Row = 13; bExport.Layout.Column = [1 2];

    cbComponents = uicheckbox(gl,'Text','Show individual modes','Value',true,'ValueChangedFcn',@refreshPlot);
    cbComponents.Layout.Row = 14; cbComponents.Layout.Column = [1 2];

    cbVolume = uicheckbox(gl,'Text','Show volume distribution panel','Value',true,'ValueChangedFcn',@refreshPlot);
    cbVolume.Layout.Row = 15; cbVolume.Layout.Column = [1 2];

    status = uilabel(gl,'Text','Load a two-column file to begin.','WordWrap','on');
    status.Layout.Row = [16 18]; status.Layout.Column = [1 2];

    right = uipanel(root,'Title','Data and fit');
    right.Layout.Row = 1; right.Layout.Column = 2;
    rg = uigridlayout(right,[2 1]);
    rg.RowHeight = {'2x','1x'};
    axN = uiaxes(rg); axN.Layout.Row = 1;
    axV = uiaxes(rg); axV.Layout.Row = 2;
    setupAxes();

    setModeTable(3);

    function setupAxes
        title(axN,'Number size distribution');
        xlabel(axN,'Diameter (um)'); ylabel(axN,'dN/dlnD (cm^{-3})');
        axN.XScale = 'log'; axN.YScale = 'log'; grid(axN,'on');
        title(axV,'Volume size distribution (spherical particles)');
        xlabel(axV,'Diameter (um)'); ylabel(axV,'dV/dlnD (um^3 cm^{-3})');
        axV.XScale = 'log'; axV.YScale = 'log'; grid(axV,'on');
    end

    function setModeTable(n)
        old = tbl.Data;
        d = zeros(n,9);
        defaultD = logspace(-2,0,n)';
        for k = 1:n
            d(k,:) = [1e3, 1e-6, 1e12, defaultD(k), 1e-5, 1e3, 1.6, 1.01, 5.0];
        end
        if ~isempty(old)
            m = min(size(old,1),n);
            d(1:m,:) = old(1:m,:);
        end
        tbl.Data = d;
        tbl.RowName = compose('Mode %d',1:n);
    end

    function modeCountChanged(~,~)
        setModeTable(spModes.Value);
        if ~isempty(S.D_um), autoGuess([],[]); end
    end

    function loadFile(~,~)
        [f,p] = uigetfile({'*.csv;*.txt;*.dat','Numeric data (*.csv,*.txt,*.dat)';'*.*','All files'});
        if isequal(f,0), return; end
        full = fullfile(p,f);
        try
            A = readmatrix(full);
            A = A(:,1:2);
            good = all(isfinite(A),2) & A(:,1)>0 & A(:,2)>0;
            A = A(good,:);
            if size(A,1) < 6
                error('The file must contain at least six positive numeric rows in its first two columns.');
            end
            [D,y] = convertInput(A(:,1),A(:,2));
            [D,ix] = sort(D); y = y(ix);
            [D,iu] = unique(D,'stable'); y = y(iu);
            S.D_um = D(:); S.y_ln_cm3 = y(:); S.file = full; S.fit = [];
            bExport.Enable = 'off';
            autoGuess([],[]);
            S.preservePlotLimits = false; % autoscale for newly loaded data
            refreshPlot();
            S.preservePlotLimits = true;
            status.Text = sprintf('Loaded %s (%d valid points).',f,numel(D));
        catch ME
            uialert(fig,ME.message,'Could not load file');
        end
    end

    function [Dum,yln] = convertInput(D,y)
        switch ddD.Value
            case 'nm', Dum = D*1e-3;
            case 'um', Dum = D;
            case 'mm', Dum = D*1e3;
            case 'm',  Dum = D*1e6;
        end
        switch ddC.Value
            case 'cm^-3', ycm = y;
            case 'm^-3',  ycm = y/1e6;
        end
        if strcmp(ddLog.Value,'dN/dlog10D')
            yln = ycm/log(10); % dN/dlnD = dN/dlog10D / ln(10)
        else
            yln = ycm;
        end
    end

    function autoGuess(~,~)
        if isempty(S.D_um), return; end
        n = spModes.Value;
        x = log(S.D_um);
        yy = log(max(S.y_ln_cm3, max(S.y_ln_cm3)*1e-12));
        ys = smoothLocal(yy,max(3,2*floor(numel(yy)/80)+1));
        peaks = localMaxima(ys);
        [~,ord] = sort(ys(peaks),'descend');
        peaks = peaks(ord);
        chosen = [];
        minSep = max(2,round(numel(x)/(3*n)));
        for q = peaks(:)'
            if isempty(chosen) || all(abs(q-chosen)>=minSep)
                chosen(end+1) = q; %#ok<AGROW>
                if numel(chosen)==n, break; end
            end
        end
        if numel(chosen)<n
            target = round(linspace(1,numel(x),n+2)); target=target(2:end-1);
            for q=target
                if numel(chosen)==n, break; end
                if isempty(chosen) || all(abs(q-chosen)>=2), chosen(end+1)=q; end %#ok<AGROW>
            end
        end
        chosen = sort(chosen(1:n));
        edges = [1, round((chosen(1:end-1)+chosen(2:end))/2), numel(x)];
        data = tbl.Data;
        for k=1:n
            ii = edges(k):edges(k+1);
            areaN = max(trapz(x(ii),S.y_ln_cm3(ii)),eps);
            Dg = S.D_um(chosen(k));
            ww = S.y_ln_cm3(ii); xx = x(ii);
            xm = sum(ww.*xx)/sum(ww);
            spread = max(sqrt(sum(ww.*(xx-xm).^2)/sum(ww)),log(1.15));
            sig = min(max(exp(spread),1.15),2.5);
            data(k,:) = [areaN,max(areaN*1e-5,1e-12),areaN*1e5, ...
                Dg,max(min(S.D_um)*0.2,1e-8),max(S.D_um)*5, ...
                sig,1.01,5.0];
        end
        tbl.Data = data;
        status.Text = 'Initial guesses estimated from smoothed peaks and local integrated number.';
    end

    function runFit(~,~)
        if isempty(S.D_um)
            uialert(fig,'Load a data file first.','No data'); return
        end
        if exist('lsqnonlin','file')~=2
            uialert(fig,'This program requires MATLAB Optimization Toolbox (lsqnonlin).','Missing toolbox'); return
        end
        try
            T = validateTable(tbl.Data);
            n = size(T,1);
            % Optimize transformed variables: log(N), log(Dg), log(sigma_g-1).
            p0 = pack(T(:,1),T(:,4),T(:,7));
            lb = pack(T(:,2),T(:,5),T(:,8));
            ub = pack(T(:,3),T(:,6),T(:,9));
            if any(p0<=lb | p0>=ub)
                p0 = min(max(p0,lb+1e-8),ub-1e-8);
            end
            D = S.D_um; y = S.y_ln_cm3;
            floorY = max(y)*efFloor.Value;
            keep = isfinite(y) & y>floorY;
            Df = D(keep); yf = y(keep);
            if numel(Df) < max(8,3*n+1)
                error('Too few points remain above the selected fitting floor.');
            end
            w = ones(size(Df));
            if cbWeight.Value && numel(Df)>2
                xd = log(Df);
                dx = gradient(xd);
                w = sqrt(dx/median(dx));
                w = min(max(w,0.25),4);
            end
            fun = @(p) w.*(log10(max(modelFromP(p,Df),realmin))-log10(yf));
            opts = optimoptions('lsqnonlin','Display','off','Algorithm','trust-region-reflective', ...
                'MaxIterations',3000,'MaxFunctionEvaluations',100000, ...
                'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-9);

            best.resnorm = inf; best.p = p0; best.exitflag = NaN;
            rng('shuffle');
            for s=1:spStarts.Value
                if s==1
                    ps = p0;
                else
                    z = rand(size(p0));
                    ps = lb + z.*(ub-lb);
                    % Half the starts remain near the user's guess.
                    if mod(s,2)==0
                        ps = min(max(p0 + 0.25*randn(size(p0)).*(ub-lb),lb+1e-10),ub-1e-10);
                    end
                end
                [pf,rn,~,ef] = lsqnonlin(fun,ps,lb,ub,opts);
                if rn < best.resnorm
                    best = struct('p',pf,'resnorm',rn,'exitflag',ef);
                end
                status.Text = sprintf('Fitting start %d of %d; best SSE = %.4g',s,spStarts.Value,best.resnorm);
                drawnow limitrate
            end
            [N,Dg,sig] = unpack(best.p);
            [Dg,ord] = sort(Dg); N=N(ord); sig=sig(ord);
            yhat = lognormalSum(D,N,Dg,sig);
            r = log10(max(yhat(keep),realmin))-log10(y(keep));
            kpar = 3*n; m = numel(r);
            rss = sum(r.^2);
            aic = m*log(max(rss/m,realmin))+2*kpar;
            bic = m*log(max(rss/m,realmin))+kpar*log(m);
            S.fit = struct('N',N,'Dg_um',Dg,'sigma_g',sig,'yhat',yhat, ...
                'rss_log10',rss,'rmse_log10',sqrt(mean(r.^2)),'AIC',aic,'BIC',bic,'exitflag',best.exitflag);
            out = tbl.Data;
            out(:,1)=N; out(:,4)=Dg; out(:,7)=sig; tbl.Data=out;
            bExport.Enable = 'on';
            refreshPlot();
            status.Text = sprintf(['Fit complete: RMSE(log10)=%.4g, AIC=%.3f, BIC=%.3f. ' ...
                'Modes are sorted by Dg.'],S.fit.rmse_log10,aic,bic);
        catch ME
            uialert(fig,ME.message,'Fit failed');
            status.Text = ['Fit failed: ' ME.message];
        end
    end

    function T = validateTable(T)
        T = double(T);
        if size(T,2)~=9 || any(~isfinite(T),'all') || any(T<=0,'all')
            error('Every table entry must be finite and greater than zero.');
        end
        if any(T(:,2)>=T(:,3)) || any(T(:,5)>=T(:,6)) || any(T(:,8)>=T(:,9))
            error('Each lower bound must be smaller than its upper bound.');
        end
        if any(T(:,7)<=1 | T(:,8)<=1)
            error('Geometric standard deviations and their lower bounds must exceed 1.');
        end
    end

    function p = pack(N,Dg,sig)
        p = [log(N(:)); log(Dg(:)); log(sig(:)-1)];
    end

    function [N,Dg,sig] = unpack(p)
        n = numel(p)/3;
        N = exp(p(1:n)); Dg = exp(p(n+1:2*n)); sig = 1+exp(p(2*n+1:3*n));
    end

    function y = modelFromP(p,D)
        [N,Dg,sig] = unpack(p);
        y = lognormalSum(D,N,Dg,sig);
    end

    function y = lognormalSum(D,N,Dg,sig)
        y = zeros(size(D));
        for j=1:numel(N)
            ls = log(sig(j));
            y = y + N(j)/(sqrt(2*pi)*ls).*exp(-(log(D./Dg(j))).^2/(2*ls^2));
        end
    end

    function refreshPlot(~,~)
        % Preserve the current view when redrawing a fit or toggling modes.
        % A newly loaded dataset deliberately autoscales once.
        keepN = S.preservePlotLimits && ~isempty(axN.Children);
        keepV = S.preservePlotLimits && ~isempty(axV.Children);
        if keepN
            oldN.XLim = axN.XLim;
            oldN.YLim = axN.YLim;
        end
        if keepV
            oldV.XLim = axV.XLim;
            oldV.YLim = axV.YLim;
        end

        cla(axN); cla(axV); setupAxes();
        if isempty(S.D_um), return; end
        D=S.D_um; y=S.y_ln_cm3;
        loglog(axN,D,y,'o','DisplayName','data'); hold(axN,'on');
        V=y.*(pi/6).*D.^3;
        loglog(axV,D,V,'o','DisplayName','data'); hold(axV,'on');
        if ~isempty(S.fit)
            DD=logspace(log10(min(D)),log10(max(D)),600)';
            total=lognormalSum(DD,S.fit.N,S.fit.Dg_um,S.fit.sigma_g);
            loglog(axN,DD,total,'-','LineWidth',2,'DisplayName','total fit');
            loglog(axV,DD,total.*pi/6.*DD.^3,'-','LineWidth',2,'DisplayName','total fit');
            if cbComponents.Value
                for j=1:numel(S.fit.N)
                    one=lognormalSum(DD,S.fit.N(j),S.fit.Dg_um(j),S.fit.sigma_g(j));
                    loglog(axN,DD,one,'--','DisplayName',sprintf('mode %d',j));
                    loglog(axV,DD,one.*pi/6.*DD.^3,'--','DisplayName',sprintf('mode %d',j));
                end
            end
            legend(axN,'Location','best'); legend(axV,'Location','best');
        end
        if keepN
            axN.XLim = oldN.XLim;
            axN.YLim = oldN.YLim;
        end
        if keepV
            axV.XLim = oldV.XLim;
            axV.YLim = oldV.YLim;
        end
        if cbVolume.Value, axV.Visible = 'on'; else, axV.Visible = 'off'; end
    end

    function exportFit(~,~)
        if isempty(S.fit), return; end
        [f,p] = uiputfile('fitted_lognormal_modes.csv');
        if isequal(f,0), return; end
        mode=(1:numel(S.fit.N))';
        R=table(mode,S.fit.N(:),S.fit.Dg_um(:),S.fit.sigma_g(:), ...
            'VariableNames',{'mode','N_cm_3','Dg_um','sigma_g'});
        writetable(R,fullfile(p,f));
        status.Text = ['Exported ' fullfile(p,f)];
    end

    function z = smoothLocal(y,w)
        w=max(1,round(w)); if mod(w,2)==0, w=w+1; end
        z=movmean(y,w,'Endpoints','shrink');
    end

    function idx = localMaxima(y)
        idx=find(y(2:end-1)>=y(1:end-2) & y(2:end-1)>y(3:end))+1;
        if isempty(idx), [~,idx]=max(y); end
    end
end
