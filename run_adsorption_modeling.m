function results = run_adsorption_modeling(configFile)
%RUN_ADSORPTION_MODELING Fit equilibrium adsorption models to Ce-qe data.
%   RESULTS = RUN_ADSORPTION_MODELING() reads config.m and the configured
%   CSV/XLSX dataset, fits the selected nonlinear isotherm models, ranks
%   them, and exports tables and publication-ready figures.
%
%   Required input columns: Ce, qe
%   Optional input column:   qe_sd (used for error bars only)

clc;

if nargin < 1 || strlength(string(configFile)) == 0
    configFile = fullfile(fileparts(mfilename('fullpath')), 'config.m');
end

cfg = load_config(configFile);
rng(cfg.random_seed, 'twister');
if ~isfolder(cfg.output_dir), mkdir(cfg.output_dir); end

data = readtable(cfg.data_file, 'VariableNamingRule', 'preserve');
[Ce, qe, qeSD] = validate_data(data);
[Ce, idx] = sort(Ce); qe = qe(idx);
if ~isempty(qeSD), qeSD = qeSD(idx); end

registry = model_registry(Ce, qe, cfg);
selected = string(cfg.models);
unknown = setdiff(selected, string({registry.name}));
if ~isempty(unknown)
    error('Unknown model(s): %s', strjoin(unknown, ', '));
end

fits = repmat(empty_fit(), numel(selected), 1);
for i = 1:numel(selected)
    m = registry(strcmp({registry.name}, selected(i)));
    fits(i) = fit_one_model(m, Ce, qe, cfg);
end

results = build_results_table(fits, numel(qe));
results = sortrows(results, {'ValidFit','AICc','RMSE'}, {'descend','ascend','ascend'});
results.Rank = (1:height(results))';
results = movevars(results, 'Rank', 'Before', 1);

writetable(results, fullfile(cfg.output_dir, 'model_ranking.csv'));
writetable(results, fullfile(cfg.output_dir, 'model_ranking.xlsx'));
write_predictions(fits, Ce, qe, cfg.output_dir);
write_parameters(fits, cfg.output_dir);
make_combined_figure(fits, Ce, qe, qeSD, results, cfg);
make_individual_figures(fits, Ce, qe, qeSD, cfg);

save(fullfile(cfg.output_dir, 'fit_workspace.mat'), 'fits', 'results', 'Ce', 'qe', 'qeSD', 'cfg');
firstValid = find(results.ValidFit,1);
if isempty(firstValid)
    warning('No model produced a valid real-valued fit. Review data, settings, and bounds.');
else
    fprintf('\nAdsorption modeling complete. Best valid model: %s (R2 = %.5f, AICc = %.3f)\n', ...
        results.Model(firstValid), results.R2(firstValid), results.AICc(firstValid));
end
fprintf('Outputs: %s\n', cfg.output_dir);
end

function cfg = load_config(configFile)
if ~isfile(configFile), error('Configuration file not found: %s', configFile); end
run(configFile);
required = {'data_file','output_dir','models','random_seed','multistart_runs', ...
    'figure_format','figure_dpi','show_all_models','best_line_width','other_line_width', ...
    'temperature_K','solubility_mg_L'};
for i = 1:numel(required)
    if ~exist(required{i}, 'var'), error('Missing setting in config.m: %s', required{i}); end
    cfg.(required{i}) = eval(required{i});
end
end

function [Ce, qe, qeSD] = validate_data(t)
names = string(t.Properties.VariableNames);
iCe = find(strcmpi(names, 'Ce'), 1); iqe = find(strcmpi(names, 'qe'), 1);
if isempty(iCe) || isempty(iqe), error('Input must contain columns named Ce and qe.'); end
Ce = double(t{:,iCe}); qe = double(t{:,iqe});
iSD = find(strcmpi(names, 'qe_sd'), 1);
if isempty(iSD), qeSD = []; else, qeSD = double(t{:,iSD}); end
valid = isfinite(Ce) & isfinite(qe) & Ce > 0 & qe >= 0;
Ce = Ce(valid); qe = qe(valid);
if ~isempty(qeSD), qeSD = qeSD(valid); end
if numel(Ce) < 5, error('At least five valid Ce-qe observations are required.'); end
if numel(unique(Ce)) < 4, error('At least four distinct Ce values are required.'); end
end

function reg = model_registry(Ce, qe, cfg)
qmax = max(qe); cmax = max(Ce); cmin = min(Ce);
eps0 = 1e-9;
reg = [ ...
 mdl('Henry', {'KHE'}, @(p,x) p(1).*x, qmax/cmax, eps0, 1e4*qmax/cmin);
 mdl('Hill-DeBoer', {'qm','K1','K2'}, @(p,x) coverage_model(p,x,cfg.temperature_K,'hilldeboer'), [1.2*qmax,1/median(Ce),1e3], [1.001*qmax,eps0,-1e5], [100*qmax,1e4/cmin,1e5]);
 mdl('Langmuir', {'qm','KL'}, @(p,x) p(1).*p(2).*x./(1+p(2).*x), [qmax,1/median(Ce)], [eps0,eps0], [100*qmax,1e4/cmin]);
 mdl('Freundlich', {'KF','n'}, @(p,x) p(1).*x.^(1./p(2)), [qmax/cmax^.5,2], [eps0,.05], [1e4*qmax,100]);
 mdl('Langmuir-Freundlich-Hybrid', {'qs','KL','m'}, @(p,x) p(1).*(p(2).*x).^p(3)./(1+(p(2).*x).^p(3)), [qmax,1/median(Ce),1], [eps0,eps0,.05], [100*qmax,1e4/cmin,10]);
 mdl('BET', {'qm','CBET','Cs'}, @(p,x) p(1).*p(2).*x./((p(3)-x).*(1+(p(2)-1).*x./p(3))), [qmax,10,max(2*cmax,cfg.solubility_mg_L)], [eps0,eps0,1.001*cmax], [100*qmax,1e5,100*cmax]);
 mdl('Fowler-Guggenheim', {'qm','KFG','w'}, @(p,x) coverage_model(p,x,cfg.temperature_K,'fowler'), [1.2*qmax,1/median(Ce),0], [1.001*qmax,eps0,-1e5], [100*qmax,1e4/cmin,1e5]);
 mdl('Temkin', {'KT','b'}, @(p,x) (8.314.*cfg.temperature_K./p(2)).*log(p(1).*x), [1/median(Ce),100], [1.001/cmin,eps0], [1e5/cmin,1e7]);
 mdl('Kiselev', {'qm','Ki','Kn'}, @(p,x) coverage_model(p,x,cfg.temperature_K,'kiselev'), [1.2*qmax,1/median(Ce),1], [1.001*qmax,eps0,eps0], [100*qmax,1e4/cmin,1e4]);
 mdl('Flory-Huggins', {'qm','KFH','n'}, @(p,x) coverage_model(p,x,cfg.temperature_K,'flory'), [1.2*qmax,1/median(Ce),1], [1.001*qmax,eps0,.01], [100*qmax,1e4/cmin,20]);
 mdl('Dubinin-Radushkevich', {'qm','beta'}, @(p,x) p(1).*exp(-p(2).*(8.314.*cfg.temperature_K.*log(1+1./x)).^2), [qmax,1e-8], [eps0,eps0], [100*qmax,1]);
 mdl('Harkins-Jura', {'AHJ','BHJ'}, @(p,x) sqrt(p(1)./max(p(2)-log10(x),eps)), [qmax^2,log10(cmax)+1], [eps0,log10(cmax)+eps0], [1e6*qmax^2,log10(cmax)+1e5]);
 mdl('Hill', {'qH','KD','nH'}, @(p,x) p(1).*x.^p(3)./(p(2)+x.^p(3)), [qmax,median(Ce),1], [eps0,eps0,.01], [100*qmax,1e8,20]);
 mdl('Halsey', {'KH','nH'}, @(p,x) (p(1)./x).^(1./p(2)), [median(Ce)*median(qe)^2,2], [eps0,.05], [1e12*max(1,qmax),100]);
 mdl('Jovanovic', {'qmax','KJ'}, @(p,x) p(1).*exp(-p(2).*x), [qmax,.001], [eps0,eps0], [100*qmax,1e4/cmin]);
 mdl('Elovich', {'qm','KE'}, @(p,x) elovich_prediction(p,x), [1.5*qmax,.1/(exp(1)*cmax)], [1.001*qmax,eps0], [100*qmax,.999/(exp(1)*cmax)]);
 mdl('Sips', {'qm','KS','n'}, @(p,x) p(1).*(p(2).*x).^(1./p(3))./(1+(p(2).*x).^(1./p(3))), [qmax,1/median(Ce),1], [eps0,eps0,.05], [100*qmax,1e4/cmin,100]);
 mdl('Toth', {'qm','KT','t'}, @(p,x) p(1).*p(2).*x./((1+(p(2).*x).^p(3)).^(1./p(3))), [qmax,1/median(Ce),1], [eps0,eps0,.05], [100*qmax,1e4/cmin,100]);
 mdl('Redlich-Peterson', {'KR','aR','beta'}, @(p,x) p(1).*x./(1+p(2).*x.^p(3)), [qmax/cmax,1/median(Ce),.8], [eps0,eps0,.01], [1e4*qmax,1e4/cmin,1]);
 mdl('Koble-Carrigan', {'A','B','p'}, @(z,x) z(1).*x.^z(3)./(1+z(2).*x.^z(3)), [qmax/cmax,1/median(Ce),1], [eps0,eps0,1], [1e5*qmax,1e5/cmin,20]);
 mdl('Radke-Prausnitz', {'qm','KRP','MRP'}, @(p,x) p(1).*p(2).*x./(1+p(2).*x).^p(3), [qmax,1/median(Ce),.5], [eps0,eps0,.01], [100*qmax,1e5/cmin,20]);
 mdl('Khan', {'qm','bKH','aKH'}, @(p,x) p(1).*p(2).*x./(1+p(2).*x).^p(3), [qmax,1/median(Ce),1], [eps0,eps0,.01], [100*qmax,1e5/cmin,20]);
 mdl('Jossens', {'H','F','p'}, @(z,x) jossens_prediction(z,x), [qmax/cmax,.001,1], [eps0,eps0,.05], [1e5*qmax/cmin,1e3,20]);
 mdl('Modified-Langmuir-Freundlich', {'Qm','ka','n'}, @(p,x) p(1).*(p(2).*x).^p(3)./(1+(p(2).*x).^p(3)), [qmax,1/median(Ce),1], [eps0,eps0,.01], [100*qmax,1e5/cmin,20]);
 mdl('Weber-Van-Vliet', {'p1','p2','p3','p4'}, @(p,x) weber_prediction(p,x,qmax), [1,.01,1,1], [eps0,eps0,.01,eps0], [1e6,1e6,20,1e6]);
 mdl('Marczewski-Jaroniec', {'qm','KMJ','nMJ','mMJ'}, @(p,x) p(1).*((p(2).*x).^p(3)./(1+(p(2).*x).^p(3))).^(p(4)./p(3)), [qmax,1/median(Ce),1,1], [eps0,eps0,.05,.05], [100*qmax,1e5/cmin,20,20]);
 mdl('Fritz-Schlunder-4', {'qmFS','KFS','qm','MFS'}, @(p,x) p(1).*p(2).*x./(1+p(3).*x.^p(4)), [qmax,1/median(Ce),1,1], [eps0,eps0,eps0,.01], [100*qmax,1e5/cmin,1e6,20]);
 mdl('Polanyi-Potential', {'qm','E','n','Cs'}, @(p,x) p(1).*exp(-(8.314.*cfg.temperature_K.*log(p(4)./x)./p(2)).^p(3)), [qmax,1e4,2,max(2*cmax,cfg.solubility_mg_L)], [eps0,eps0,.1,1.001*cmax], [100*qmax,1e8,10,100*cmax]);
 mdl('Baudu', {'qm','b0','x','y'}, @(p,c) p(1).*p(2).*c.^(1+p(3)+p(4))./(1+p(2).*c.^(1+p(3))), [qmax,1/median(Ce),.1,.1], [eps0,eps0,-.99,-10], [100*qmax,1e5/cmin,10,10]);
 mdl('Fritz-Schlunder-5', {'qmFS5','K1','K2','alpha','beta'}, @(p,x) p(1).*p(2).*x.^p(4)./(1+p(3).*x.^p(5)), [qmax,1/median(Ce),1,1,1], [eps0,eps0,eps0,.01,.01], [100*qmax,1e5/cmin,1e6,20,20]) ...
 ];
end

function q = coverage_model(p,Ce,T,kind)
qm=p(1); q=zeros(size(Ce)); R=8.314;
for i=1:numel(Ce)
    target=Ce(i);
    switch kind
        case 'hilldeboer'
            cfun=@(th) th./(1-th).*exp(th./(1-th))./p(2).*exp(-p(3).*th./(R*T));
        case 'fowler'
            cfun=@(th) th./(p(2).*(1-th)).*exp(2*p(3).*th./(R*T));
        case 'kiselev'
            cfun=@(th) th./(p(2).*(1-th).*(1+p(3).*th));
        otherwise
            cfun=@(th) th./(p(2).*(1-th).^p(3));
    end
    q(i)=qm*bounded_root(cfun,target);
end
end

function q = elovich_prediction(p,Ce)
q=zeros(size(Ce));
for i=1:numel(Ce)
    f=@(th) th-p(2).*Ce(i).*exp(th);
    q(i)=p(1)*bounded_zero(f);
end
end

function q = jossens_prediction(p,Ce)
q=zeros(size(Ce));
for i=1:numel(Ce)
    f=@(v) v./p(1).*exp(p(2).*v.^p(3))-Ce(i);
    hi=max(1,Ce(i)*p(1));
    while f(hi)<0 && hi<1e12, hi=hi*2; end
    try, q(i)=fzero(f,[0 hi]); catch, q(i)=NaN; end
end
end

function q = weber_prediction(p,Ce,qscale)
q=zeros(size(Ce));
for i=1:numel(Ce)
    f=@(v) p(1).*v.^p(3).*(p(2).*v+p(4))-Ce(i);
    hi=max(qscale,1);
    while f(hi)<0 && hi<1e12, hi=hi*2; end
    try, q(i)=fzero(f,[0 hi]); catch, q(i)=NaN; end
end
end

function th = bounded_root(cfun,target)
f=@(z) cfun(z)-target;
try, th=fzero(f,[1e-10,1-1e-10]); catch, th=NaN; end
end
function th = bounded_zero(f)
try, th=fzero(f,[1e-12,1-1e-10]); catch, th=NaN; end
end

function m = mdl(name, pnames, fun, p0, lb, ub)
m = struct('name',name,'parameter_names',{pnames},'fun',fun,'p0',p0,'lb',lb,'ub',ub);
end

function out = empty_fit()
out = struct('name','','parameter_names',{{}},'parameters',[],'prediction',[], ...
    'SSE',Inf,'RMSE',Inf,'R2',NaN,'AdjR2',NaN,'AIC',Inf,'AICc',Inf,'BIC',Inf, ...
    'converged',false,'valid',false);
end

function out = fit_one_model(m, x, y, cfg)
bestSSE = Inf; bestP = m.p0; converged = false;
hasLSQ = exist('lsqcurvefit','file') == 2;
for j = 1:max(1,cfg.multistart_runs)
    if j == 1
        p0 = m.p0;
    else
        p0 = zeros(size(m.lb));
        positive = m.lb > 0;
        p0(positive) = exp(log(m.lb(positive)) + rand(size(m.lb(positive))).*(log(m.ub(positive))-log(m.lb(positive))));
        p0(~positive) = m.lb(~positive) + rand(size(m.lb(~positive))).*(m.ub(~positive)-m.lb(~positive));
    end
    try
        if hasLSQ
            opts = optimoptions('lsqcurvefit','Display','off','MaxFunctionEvaluations',2e4,'MaxIterations',3e3);
            [p,~,resid,exitflag] = lsqcurvefit(m.fun,p0,x,y,m.lb,m.ub,opts);
            sse = sum(resid.^2); ok = exitflag > 0;
        else
            z0 = p_to_z(p0,m.lb,m.ub);
            obj = @(z) safe_sse(m.fun,z_to_p(z,m.lb,m.ub),x,y);
            [z,sse,exitflag] = fminsearch(obj,z0,optimset('Display','off','MaxFunEvals',2e4,'MaxIter',3e3));
            p = z_to_p(z,m.lb,m.ub); ok = exitflag > 0;
        end
        if isfinite(sse) && sse < bestSSE
            bestSSE = sse; bestP = p; converged = ok;
        end
    catch
        % Continue to the next start; failure is reported in the output.
    end
end
yhat = m.fun(bestP,x); n = numel(y); k = numel(bestP);
valid = bestSSE < Inf && isreal(yhat) && all(isfinite(yhat)) && all(yhat >= 0);
if ~valid
    yhat = NaN(size(y)); sse = Inf; r2 = NaN; rmse = Inf; adjr2 = NaN;
    aic = Inf; aicc = Inf; bic = Inf; converged = false;
    out = struct('name',m.name,'parameter_names',{m.parameter_names},'parameters',bestP, ...
        'prediction',yhat,'SSE',sse,'RMSE',rmse,'R2',r2,'AdjR2',adjr2,'AIC',aic, ...
        'AICc',aicc,'BIC',bic,'converged',converged,'valid',false);
    return
end
sse = sum((y-yhat).^2);
sst = sum((y-mean(y)).^2); r2 = 1-sse/max(sst,eps);
rmse = sqrt(sse/n); adjr2 = 1-(1-r2)*(n-1)/max(n-k-1,1);
aic = n*log(max(sse/n,realmin))+2*k;
if n > k+1, aicc = aic + 2*k*(k+1)/(n-k-1); else, aicc = Inf; end
bic = n*log(max(sse/n,realmin))+k*log(n);
out = struct('name',m.name,'parameter_names',{m.parameter_names},'parameters',bestP, ...
    'prediction',yhat,'SSE',sse,'RMSE',rmse,'R2',r2,'AdjR2',adjr2,'AIC',aic, ...
    'AICc',aicc,'BIC',bic,'converged',converged,'valid',true);
end

function v = safe_sse(fun,p,x,y)
yp = fun(p,x);
if any(~isfinite(yp)) || any(~isreal(yp)), v = realmax/1e100; else, v = sum((y-yp).^2); end
end
function z = p_to_z(p,lb,ub), r = (p-lb)./(ub-lb); r=min(max(r,1e-9),1-1e-9); z=log(r./(1-r)); end
function p = z_to_p(z,lb,ub), p = lb+(ub-lb)./(1+exp(-z)); end

function t = build_results_table(fits,n)
model = string({fits.name})'; np = arrayfun(@(f)numel(f.parameters),fits);
t = table(model,np(:),[fits.converged]',[fits.R2]',[fits.AdjR2]',[fits.SSE]',[fits.RMSE]', ...
    [fits.AIC]',[fits.AICc]',[fits.BIC]','VariableNames', ...
    {'Model','Parameters','Converged','R2','Adjusted_R2','SSE','RMSE','AIC','AICc','BIC'});
t.ValidFit = [fits.valid]';
valid = t.ValidFit & isfinite(t.AICc);
t.Delta_AICc = Inf(height(t),1); t.Akaike_weight = zeros(height(t),1);
if any(valid)
    t.Delta_AICc(valid) = t.AICc(valid)-min(t.AICc(valid));
    w=exp(-.5*t.Delta_AICc(valid)); t.Akaike_weight(valid)=w/sum(w);
end
if n <= max(t.Parameters)+1, warning('AICc is undefined for at least one model because the dataset is too small.'); end
end

function write_parameters(fits,outdir)
rows = {};
for i=1:numel(fits)
    for j=1:numel(fits(i).parameters)
        rows(end+1,:) = {fits(i).name,fits(i).parameter_names{j},fits(i).parameters(j),fits(i).valid}; %#ok<AGROW>
    end
end
t=cell2table(rows,'VariableNames',{'Model','Parameter','Estimate','ValidFit'});
writetable(t,fullfile(outdir,'fitted_parameters.csv'));
writetable(t,fullfile(outdir,'fitted_parameters.xlsx'));
end

function write_predictions(fits,Ce,qe,outdir)
t=table(Ce,qe,'VariableNames',{'Ce','qe_observed'});
for i=1:numel(fits), t.(matlab.lang.makeValidName(fits(i).name))=fits(i).prediction; end
writetable(t,fullfile(outdir,'model_predictions.csv'));
end

function make_combined_figure(fits,Ce,qe,qeSD,ranking,cfg)
fig=figure('Color','w','Position',[100 100 900 650]); hold on;
if isempty(qeSD), hdata=scatter(Ce,qe,56,'o','filled','MarkerFaceColor',[.1 .1 .1]);
else, hdata=errorbar(Ce,qe,qeSD,'o','Color',[.1 .1 .1],'MarkerFaceColor',[.1 .1 .1],'LineStyle','none'); end
xg=linspace(max(min(Ce)*0.01,eps),max(Ce),500)'; colors=lines(numel(fits));
names={'Experimental'}; handles=hdata;
for r=1:height(ranking)
    if ~ranking.ValidFit(r) || ~isfinite(ranking.R2(r)) || ranking.R2(r) < 0, continue; end
    i=find(strcmp({fits.name},ranking.Model(r)),1); reg=model_registry(Ce,qe,cfg); m=reg(strcmp({reg.name},fits(i).name));
    lw=cfg.other_line_width; if r==1, lw=cfg.best_line_width; end
    yg=safe_plot_prediction(m.fun,fits(i).parameters,xg);
    if all(isnan(yg)), continue; end
    handles(end+1)=plot(xg,yg,'LineWidth',lw,'Color',colors(i,:)); %#ok<AGROW>
    names{end+1}=fits(i).name; %#ok<AGROW>
end
xlabel('C_e (mg L^{-1})'); ylabel('q_e (mg g^{-1})'); box on; grid off;
legend(handles,names,'Location','best','Box','off'); set(gca,'FontName','Arial','FontSize',12,'LineWidth',1);
export_figure(fig,fullfile(cfg.output_dir,'all_model_fits'),cfg); close(fig);
end

function make_individual_figures(fits,Ce,qe,qeSD,cfg)
reg=model_registry(Ce,qe,cfg); xg=linspace(max(min(Ce)*0.01,eps),max(Ce),500)';
for i=1:numel(fits)
    if ~fits(i).valid, continue; end
    fig=figure('Visible','off','Color','w','Position',[100 100 720 540]); hold on;
    if isempty(qeSD), scatter(Ce,qe,52,'o','filled','MarkerFaceColor',[.1 .1 .1]);
    else, errorbar(Ce,qe,qeSD,'o','Color',[.1 .1 .1],'MarkerFaceColor',[.1 .1 .1],'LineStyle','none'); end
    m=reg(strcmp({reg.name},fits(i).name)); yg=safe_plot_prediction(m.fun,fits(i).parameters,xg);
    plot(xg,yg,'LineWidth',2.2,'Color',[0 .35 .70]);
    xlabel('C_e (mg L^{-1})'); ylabel('q_e (mg g^{-1})'); box on;
    title(sprintf('%s: R^2 = %.5f, RMSE = %.4g',fits(i).name,fits(i).R2,fits(i).RMSE));
    set(gca,'FontName','Arial','FontSize',12,'LineWidth',1);
    export_figure(fig,fullfile(cfg.output_dir,['fit_' matlab.lang.makeValidName(fits(i).name)]),cfg); close(fig);
end
end

function y = safe_plot_prediction(fun,p,x)
try, y=fun(p,x); catch, y=NaN(size(x)); end
bad = ~isfinite(y) | ~isreal(y) | real(y)<0;
y = real(y); y(bad)=NaN;
end

function export_figure(fig,base,cfg)
savefig(fig,[base '.fig']);
exportgraphics(fig,[base '.' cfg.figure_format],'Resolution',cfg.figure_dpi);
end
