%% ========================================================================
% TEST: NONNEGATIVE TOTAL INFLOW (Reviewer 2.1c)
% ========================================================================
%
%   Run it: >> run('tests/inflowCheck.m')
%
% Test the published theta=400, epsilon=0.05 setting with the
% nonnegative total-inflow clamp. Keep the original local AR(1), ARCH-X,
% routing, seasonal floor, and paired shocks. Use a separate tag so the
% original paper results remain available for comparison.
%
% The default is a quick full-year BON check for one paired scenario.
% Set SCENARIOS=1:4 and METHOD='SSH' for the Table IV comparison.

clear; clc;

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root,'functions'));

SCENARIOS = 1;
METHOD = 'BON';
TAG = 'BPA_INFLOW_CLAMP_RAWSTATE_TH0000400';
referenceTag = 'BPA_HL2_TH0000400';
referenceDir = fullfile(root,'results','runs',referenceTag);
saved = load(fullfile(referenceDir,'sweep_config.mat'),'cfg');
cfg = saved.cfg;
assert(strcmp(cfg.SigmaModel,'archx'),'Expected the original ARCH-X model.');
cfg.BankFile = fullfile(root,'data','scenario_bank_WY2024_N10_seed20260920_T8760.mat');
cfg.Tag = TAG;
cfg.Scenarios = SCENARIOS;
cfg.Epsilon = 0.05;
cfg.Methods = {METHOD};
cfg.Workers = min(cfg.Workers,2*numel(SCENARIOS));
cfg.SaveTrajEpsilon = cfg.Epsilon;
cfg.SaveTrajKappa = [0 1];
cfg.ClampTotalInflow = true;
cfg.PlanOnly = false;

%% 1. Run the paired comparison (resumable under the new tag)
args = reshape([fieldnames(cfg),struct2cell(cfg)].',1,[]);
T = runSweep(args{:});
T = T(ismember(T.scen,SCENARIOS) & T.method==string(METHOD) & abs(T.eps-0.05)<1e-9,:);
assert(height(T)==2*numel(SCENARIOS) && all(T.hours==cfg.MaxHours), ...
    'Incomplete clamp check. Inspect failed jobs and rerun to resume.');

%% 2. Count negative draws and the actual mass-balance correction
KAF = 0.0826446;   % kaf per kcfs-hour, as in dataload.m
n = height(T);
negativeHours = zeros(n,1);
negativeDraws = zeros(n,1);
projectHours = zeros(n,1);
correctedKaf = zeros(n,1);
realizedKaf = zeros(n,1);
for r = 1:n
    file = sprintf('s%02d_e050_%s_k%03d_%s.mat', ...
        T.scen(r),char(T.policy(r)),round(100*T.kappa(r)),METHOD);
    S = load(fullfile(root,'results','runs',TAG,'jobs',file),'summary','traj');
    raw = S.traj.total_inflow_raw;
    realized = S.traj.total_inflow_real;
    assert(S.summary.clamp_total_inflow && isequal(realized,max(raw,0)), ...
        'Run does not use the expected total-inflow clamp: %s',file);
    negativeHours(r) = nnz(any(raw<0,2));
    negativeDraws(r) = nnz(raw<0);
    projectHours(r) = numel(raw);
    correctedKaf(r) = KAF*sum(realized-raw,'all');
    realizedKaf(r) = KAF*sum(realized,'all');
end

disp(table(T.scen,T.policy,negativeHours,negativeDraws,correctedKaf, ...
    100*correctedKaf./realizedKaf,'VariableNames', ...
    {'scenario','policy','negative_hours','negative_project_hours','corrected_kaf','correction_pct'}));
fprintf('\nHours with any negative draw: %d / %d (%.4f%%)\n', ...
    sum(negativeHours),sum(T.hours),100*sum(negativeHours)/sum(T.hours));
fprintf('Negative project-hours: %d / %d (%.4f%%)\n', ...
    sum(negativeDraws),sum(projectHours),100*sum(negativeDraws)/sum(projectHours));
fprintf('Negative draws per simulated hour (previous audit convention): %.4f%%\n', ...
    100*sum(negativeDraws)/sum(T.hours));
fprintf('Correction: %.4f kaf / %.4f kaf realized inflow (%.6f%%)\n', ...
    sum(correctedKaf),sum(realizedKaf),100*sum(correctedKaf)/sum(realizedKaf));
assert(all(T.tot_real_neg_hrs==0),'Negative realized total inflow remains.');

%% 3. Compare with the same original headline scenarios
ref = readtable(fullfile(referenceDir,['summary_' referenceTag '.csv']), ...
    'TextType','string');
ref = ref(ismember(ref.scen,SCENARIOS) & ref.method==string(METHOD) & abs(ref.eps-0.05)<1e-9,:);
fprintf('\nOriginal versus clamped dispatch (same scenarios):\n');
for policy = ["DIU","DDU"]
    original = ref(ref.policy==policy,:);
    clamped = T(T.policy==policy,:);
    assert(isequal(sort(original.scen),sort(clamped.scen)), ...
        'Original and clamped scenario sets differ.');
    fprintf('%s: generation %.3f -> %.3f GWh, IVI %.3f -> %.3f Mm^3, revenue %.3f -> %.3f M$\n', ...
        policy,mean(original.energy_MWh)/1000,mean(clamped.energy_MWh)/1000, ...
        1.23348*mean(original.lower_ivi_kaf),1.23348*mean(clamped.lower_ivi_kaf), ...
        mean(original.revenue_sched_usd)/1e6,mean(clamped.revenue_sched_usd)/1e6);
end
