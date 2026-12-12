%% ========================================================================
% REPRODUCE: BPA TARIFF VS FLAT PRICE, BONFERRONI, FULL YEAR
% ========================================================================
%
%   Run it:  >> priceComparison
%
% 1. Runs 4 tags: price {bpa, flat} x theta {400, 100}, Bonferroni,
%    scenarios 1-4, six epsilon, DIU and DDU (kappa 1). 192 jobs, about
%    2.5 h on 7 workers. Resumable: rerun to pick up where it stopped.
%      bpa  : BPA BP-24 Table C heavy/light-load tariff, mean $39.64/MWh
%      flat : constant $43.06/MWh, the mean of lmp_2024
%    All other settings are copied from reproduce/headlineGrid.m.
% 2. Prints generation (GWh) and IVI (10^6 m^3), averaged over scenarios,
%    and writes results/price_comparison_tablec_bon.csv.

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root,'functions'));
runs = fullfile(root,'results','runs');

PRICES = {'bpa','flat'};
THETAS = [400 100];
base = { ...
    'Horizon',24, 'Year',2024, 'MaxHours',8760, ...
    'Scenarios',1:4, 'Epsilon',[0.01 0.05 0.10 0.15 0.20 0.25], ...
    'Methods',{'BON'}, 'Kappa',1, 'PolicyKappa',1, 'WorldKappa',1, ...
    'PowerModel','mccormick', ...
    'ChanceMode','on', 'ChanceSides','lower', ...
    'TrackSide','both', 'TrackBand',0, 'FloorPct',0.20, ...
    'PriceFlatten',0, 'PriceNoiseSigma',0, ...
    'SaveTrajEpsilon',0.05, 'SaveTrajKappa',[0 1], ...
    'Workers',7 };

tag  = @(price,th) sprintf('%s_PC_TABLEC_TH%07d', upper(price), th);
load_ = @(t) readtable(fullfile(runs, t, ['summary_' t '.csv']));

%% 1. Run
for p = 1:numel(PRICES)
    for th = THETAS
        runSweep('Tag',tag(PRICES{p},th), base{:}, 'PriceMode',PRICES{p}, 'Theta',th);
    end
end

%% 2. Checks
fprintf('\n=== Run health ===\n');
for p = 1:numel(PRICES)
    for th = THETAS
        T = load_(tag(PRICES{p},th));
        fprintf('  %-18s rows %d/48, emergency %d, price_mean %.2f\n', ...
            tag(PRICES{p},th), height(T), sum(T.emergency), mean(T.price_mean));
    end
end

%% 3. Results: scenario means
R = table();
for p = 1:numel(PRICES)
    for th = THETAS
        G = groupsummary(load_(tag(PRICES{p},th)), {'policy','eps'}, 'mean', ...
            {'energy_MWh','lower_ivi_kaf'});
        G.price = repmat(string(PRICES{p}), height(G), 1);
        G.theta = repmat(th, height(G), 1);
        R = [R; G]; %#ok<AGROW>
    end
end
R.gen_GWh = R.mean_energy_MWh / 1e3;
R.ivi_Mm3 = R.mean_lower_ivi_kaf * 1.23348;      % kaf -> 10^6 m^3
R = sortrows(R(:,{'theta','policy','eps','price','gen_GWh','ivi_Mm3'}), ...
    {'theta','policy','eps','price'});
writetable(R, fullfile(root,'results','price_comparison_tablec_bon.csv'));

fprintf('\n=== Generation (GWh) and IVI (10^6 m^3), mean of scenarios 1-4 ===\n');
disp(unstack(R, {'gen_GWh','ivi_Mm3'}, 'price'));
fprintf('Saved results/price_comparison_tablec_bon.csv\n');
