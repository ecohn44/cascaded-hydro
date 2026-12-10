%% ========================================================================
% REPRODUCE: HEADLINE GRID
% ========================================================================
%
% Revision headline grid: the paper's chosen theta = 400, DDU vs DIU across
% epsilon under both Bonferroni and SSH.
%
%   Run it:  >> headlineGrid
%
% Produces tag BPA_HL2_R4_TH0000400 and, when complete, compares its SSH
% headline metrics with the originally reported BPA_HL2_TH0000400 rows.
%
% Settings are the locked paper configuration, listed verbatim below rather
% than pulled from a shared defaults file, so that what produced the
% published numbers is readable in one place. See README section 6.
%
%   Price   : BPA PF-24 Load Shaping rate, as published, no rescaling.
%             Schedule PF-24 section 2.1.3.1, FY2024-2025, FERC-approved.
%             data/bpa_pf24_lmp_wy2024.csv, annual mean $39.64/MWh.
%   Sigma   : ARCH-X, data/archx_params.csv.
%   Guard   : two-sided water-value guard, one-sided chance constraint, P20.
%   Noise   : PriceNoiseSigma 0.30, rho 0.80. Scoring only -- priceNoiseChecks
%             proves dispatch is bit-identical to sigma = 0 and only
%             revenue_usd moves. revenue_sched_usd is revenue at the
%             published tariff. The seed comes from the scenario seed, so
%             DIU and DDU in a scenario settle against the SAME realised
%             path and stay paired.
%   Kappa   : PolicyKappa = 1, WorldKappa = 1, Kappa = 1, so DDU carries the
%             fitted conditional sigma and the world is the fitted model.
%
% RUNTIME. The 96 jobs take roughly 4.5 h on 7 workers. runSweep is resumable
% under the same tag: it skips completed jobs.
%
% DO NOT change a physics setting under an existing Tag. Mixed settings in
% one tag folder cannot be told apart afterwards.

clear; clc;

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root,'functions'));

base = { ...
    'Horizon',24, 'Year',2024, ...
    'PowerModel','mccormick', ...
    'ChanceMode','on', 'ChanceSides','lower', ...
    'TrackSide','both', 'TrackBand',0, 'FloorPct',0.20, ...
    'PriceMode','bpa', 'PriceFlatten',0, ...
    'PriceNoiseSigma',0.30, 'PriceNoiseRho',0.80, ...
    'WorldKappa',1, 'Kappa',1, 'PolicyKappa',1, ...
    'Workers',7 };

EPS    = [0.01 0.05 0.10 0.15 0.20 0.25];
SCEN   = 1:4;
THETA  = 400;
TAG    = 'BPA_HL2_R4_TH0000400';
OLDTAG = 'BPA_HL2_TH0000400';

fprintf('revision headline grid: %d jobs\n', numel(EPS)*2*2*numel(SCEN));
fprintf('  eps    : %s\n', mat2str(EPS));
fprintf('  theta  : %d\n', THETA);
fprintf('  scen   : %s\n', mat2str(SCEN));
fprintf('  price  : bpa (full year, expect price_mean = 39.64 every row)\n\n');

Tnew = runSweep('Tag',TAG, base{:}, ...
    'Theta',THETA, ...
    'Scenarios',SCEN, 'Epsilon',EPS, ...
    'Methods',{'BON','SSH'}, ...
    'MaxHours',8760, ...
    'SaveTrajEpsilon',0.05, 'SaveTrajKappa',[0 1]);

%% Compare the SSH metrics that feed the manuscript headline table
oldFile = fullfile(root,'results','runs',OLDTAG,['summary_' OLDTAG '.csv']);
assert(isfile(oldFile), 'missing original headline summary: %s', oldFile);
Told = readtable(oldFile);
Snew = Tnew(strcmpi(string(Tnew.method),'SSH'),:);
Sold = Told(strcmpi(string(Told.method),'SSH'),:);
assert(all(abs(Tnew.price_mean-39.64)<0.05), ...
    'revision run price_mean differs from the published BPA tariff');

rows = {};
policies = {'DIU','DDU'};
for q = 1:numel(EPS)
    for p = 1:numel(policies)
        a = Sold(abs(Sold.eps-EPS(q))<1e-12 & ...
            strcmpi(string(Sold.policy),policies{p}),:);
        b = Snew(abs(Snew.eps-EPS(q))<1e-12 & ...
            strcmpi(string(Snew.policy),policies{p}),:);
        assert(height(a)==numel(SCEN) && height(b)==numel(SCEN), ...
            'incomplete SSH comparison at eps %.2f %s',EPS(q),policies{p});
        oldEnergy=mean(a.energy_MWh)/1e3; newEnergy=mean(b.energy_MWh)/1e3;
        oldIvi=mean(a.lower_ivi_kaf);     newIvi=mean(b.lower_ivi_kaf);
        oldRevenue=mean(a.revenue_sched_usd)/1e6;
        newRevenue=mean(b.revenue_sched_usd)/1e6;
        oldCurtail=mean(a.curtail_MWh);   newCurtail=mean(b.curtail_MWh);
        rows(end+1,:) = {EPS(q),policies{p}, ... %#ok<SAGROW>
            oldEnergy,newEnergy,pct(newEnergy,oldEnergy), ...
            oldIvi,newIvi,pct(newIvi,oldIvi), ...
            oldRevenue,newRevenue,pct(newRevenue,oldRevenue), ...
            oldCurtail,newCurtail,pct(newCurtail,oldCurtail), ...
            sum(b.tot_raw_neg_hrs),sum(b.tot_real_neg_hrs), ...
            min(b.tot_raw_min_kcfs)};
    end
end
C = cell2table(rows,'VariableNames',{ ...
    'eps','policy','old_energy_GWh','new_energy_GWh','energy_change_pct', ...
    'old_lower_ivi_kaf','new_lower_ivi_kaf','lower_ivi_change_pct', ...
    'old_revenue_Musd','new_revenue_Musd','revenue_change_pct', ...
    'old_curtail_MWh','new_curtail_MWh','curtail_change_pct', ...
    'new_raw_negative_hours','new_real_negative_hours','new_raw_min_kcfs'});
comparisonFile = fullfile(root,'results','runs',TAG,'headline_ssh_comparison.csv');
writetable(C,comparisonFile);

%% Visual safeguard: one paired headline trajectory, all four projects
trajFile = fullfile(root,'results','runs',TAG,'jobs','s01_e050_DDU_k100_SSH.mat');
assert(isfile(trajFile), 'missing saved trajectory: %s', trajFile);
R = load(trajFile);
assert(isfield(R,'traj') && isfield(R.traj,'total_inflow_raw'), ...
    'saved trajectory does not contain total_inflow_raw');
q = R.traj.total_inflow_raw;
dates = datetime(2023,10,1,0,0,0) + hours(0:size(q,1)-1);
f = figure('Color','w','Position',[100 100 1200 800]);
tl = tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
for i=1:4
    nexttile; plot(dates,q(:,i),'LineWidth',0.7); yline(0,'k--');
    ylabel(sprintf('%s (kcfs)',R.traj.units{i})); grid on;
end
xlabel(tl,'Water year 2024');
title(tl,'Simulated total inflow: fitted six-hour release-and-ramp ARCH-X model');
plotFile = fullfile(root,'results','runs',TAG,'annual_inflow_s01_e050_DDU_SSH.png');
exportgraphics(f,plotFile,'Resolution',180); close(f);

fprintf('\nDone: %s\n', fullfile(root,'results','runs',TAG));
fprintf('SSH comparison: %s\n\n', comparisonFile);
fprintf('Annual inflow safeguard: %s\n\n', plotFile);
disp(C);

function value = pct(newValue, oldValue)
value = 100*(newValue-oldValue)/max(abs(oldValue),1e-12);
end
