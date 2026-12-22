% Extend manuscript Fig. 7 with theta=1600 and 3200 using the original SSH grid.
% The existing BON tracking jobs at these weights can remain in the same tags.

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);

saved = load(fullfile(root,'results','runs','BPA_HL2_TH0000400', ...
    'sweep_config.mat'),'cfg');
cfg = saved.cfg;
assert(strcmp(cfg.SigmaModel,'archx'), 'Expected the original ARCH-X run.');
cfg.BankFile = fullfile(root,'data','scenario_bank_WY2024_N10_seed20260920_T8760.mat');
cfg.Methods = {'SSH'};
cfg.Workers = 7;
cfg.PlanOnly = false;

% runSweep uses the existing pool when one is open. Match the configured
% worker count so a prior two-worker tracking run does not slow this grid.
pool = gcp('nocreate');
if ~isempty(pool) && pool.NumWorkers ~= cfg.Workers
    delete(pool);
end

expected = 2*numel(cfg.Scenarios)*numel(cfg.Epsilon);
for theta = [1600 3200]
    cfg.Theta = theta;
    cfg.Tag = sprintf('BPA_HL2_TH%07d',theta);
    args = reshape([fieldnames(cfg),struct2cell(cfg)].',1,[]);
    T = runSweep(args{:});
    ssh = T(T.method == "SSH",:);
    assert(height(ssh)==expected && all(ssh.hours==cfg.MaxHours), ...
        'Incomplete theta=%d SSH grid. Check failed jobs and rerun to resume.',theta);
end
