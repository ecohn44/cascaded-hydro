%% ========================================================================
% TEST: SIMULATED TOTAL INFLOW (Reviewer 2.1c)
% ========================================================================
%
% Does the simulated world ever produce negative TOTAL inflow
% (routed upstream release + local inflow) to a reservoir?
%
%   Run it:  >> inflowCheck        (script, about 18 minutes on 7 workers)
%
% Settings are the headline grid's (reproduce/headlineGrid.m) at theta = 400
% and eps = 0.05, BON only, all 10 scenarios of the paired bank. runSweep
% always adds the DIU arm next to DDU, so this is 20 full-year jobs at about
% 320 s each. Nothing in dispatch or the world changes: realtimeSimulation
% only RECORDS total inflow before and after the storage projection
% (realtimeSimulation.m, after line 658), and collectResults writes the new
% columns:
%
%   tot_raw_neg_hrs    project-hours with routed + raw local inflow < 0
%                      (before the projection that keeps storage >= 0)
%   tot_real_neg_hrs   the same after the projection
%   tot_raw_min_kcfs   minimum total inflow before the projection
%   tot_real_min_kcfs  minimum total inflow after the projection
%   local_neg_hrs      project-hours with negative local inflow
%   inflow_proj_hrs    project-hours where the storage projection fired
%
% Full trajectories (total_inflow_raw, total_inflow_real, routed) are saved
% in results/runs/BPA_INFLOW_TH0000400/jobs/*.mat under traj.
%
% Regression check: scenarios 1-4 must reproduce energy and lower IVI of the
% published BPA_HL2_TH0000400 rows at eps = 0.05. A mismatch means the code
% has drifted since those runs (check tests/verifyParity.m), not that the
% recording changed the simulation.

clear; clc;

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root,'functions'));

TAG = 'BPA_INFLOW_TH0000400';

base = { ...
    'Horizon',24, 'Year',2024, ...
    'SigmaModel','archx', 'PowerModel','mccormick', ...
    'ChanceMode','on', 'ChanceSides','lower', ...
    'TrackSide','both', 'TrackBand',0, 'FloorPct',0.20, ...
    'PriceMode','bpa', 'PriceFlatten',0, ...
    'PriceNoiseSigma',0.30, 'PriceNoiseRho',0.80, ...
    'WorldKappa',1, 'Kappa',1, 'PolicyKappa',1, ...
    'Workers',7 };

fprintf('[%s] inflowCheck: %s, 10 scenarios x {DIU, DDU}, BON, eps 0.05\n', ...
    datestr(now,'HH:MM'), TAG);

%% 1. Run (resumable under the same Tag)
T = runSweep('Tag',TAG, base{:}, ...
    'Theta',400, 'Scenarios',1:10, 'Epsilon',0.05, ...
    'Methods',{'BON'}, 'MaxHours',8760, ...
    'SaveTrajEpsilon',0.05, 'SaveTrajKappa',[0 1]);

%% 2. Total-inflow results
cols = {'scen','policy','method','tot_raw_neg_hrs','tot_real_neg_hrs', ...
        'tot_raw_min_kcfs','tot_real_min_kcfs','local_neg_hrs','inflow_proj_hrs'};
fprintf('\nTotal inflow per job (kcfs; 1 kcfs = 28.3168 m^3/s):\n');
disp(T(:,cols));
for pol = ["DIU","DDU"]
    s = T(T.policy==pol,:);
    fprintf(['%s: negative total inflow before projection in %d project-hours ' ...
             '(%d of %d scenarios); after projection %d; min %.1f kcfs = %.0f m^3/s\n'], ...
        pol, sum(s.tot_raw_neg_hrs), nnz(s.tot_raw_neg_hrs>0), height(s), ...
        sum(s.tot_real_neg_hrs), min(s.tot_raw_min_kcfs), 28.3168*min(s.tot_raw_min_kcfs));
end

%% 3. Regression against the published headline rows
refFile = fullfile(root,'results','runs','BPA_HL2_TH0000400', ...
    'summary_BPA_HL2_TH0000400.csv');
ref = readtable(refFile, 'TextType','string');
nOK = 0; nCmp = 0;
for r = 1:height(T)
    if T.scen(r) > 4, continue; end
    k = find(ref.scen==T.scen(r) & abs(ref.eps-0.05)<1e-9 & ...
             ref.policy==T.policy(r) & ref.method=="BON" & ...
             abs(ref.kappa-T.kappa(r))<1e-9, 1);
    if isempty(k), continue; end
    nCmp = nCmp + 1;
    dE = abs(T.energy_MWh(r)-ref.energy_MWh(k)) / max(abs(ref.energy_MWh(k)),1);
    dI = abs(T.lower_ivi_kaf(r)-ref.lower_ivi_kaf(k)) / max(abs(ref.lower_ivi_kaf(k)),1);
    if dE < 1e-9 && dI < 1e-9
        nOK = nOK + 1;
    else
        fprintf('  MISMATCH s%d %s: energy rel diff %.2e, IVI rel diff %.2e\n', ...
            T.scen(r), T.policy(r), dE, dI);
    end
end
fprintf('\nRegression vs BPA_HL2_TH0000400: %d of %d rows identical.\n', nOK, nCmp);
fprintf('[%s] inflowCheck done.\n', datestr(now,'HH:MM'));
