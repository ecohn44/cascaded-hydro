% Extend the original manuscript Fig. 6 with three higher tracking weights.
% Use the saved headline configuration and the same scenario/epsilon/BON
% setting as figures/make_tracking_figure.m.

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);

saved = load(fullfile(root,'results','runs','BPA_HL2_TH0000400', ...
    'sweep_config.mat'),'cfg');
cfg = saved.cfg;
assert(strcmp(cfg.SigmaModel,'archx'), 'Expected the original ARCH-X run.');
cfg.BankFile = fullfile(root,'data','scenario_bank_WY2024_N10_seed20260920_T8760.mat');
cfg.Scenarios = 1;
cfg.Epsilon = 0.01;
cfg.Methods = {'BON'};
cfg.Workers = 2;
cfg.SaveTrajEpsilon = cfg.Epsilon;
cfg.PlanOnly = false;

for theta = [1600 3200 6400]
    cfg.Theta = theta;
    cfg.Tag = sprintf('BPA_HL2_TH%07d',theta);
    args = reshape([fieldnames(cfg),struct2cell(cfg)].',1,[]);
    T = runSweep(args{:});
    if height(T) ~= 2 || any(T.hours ~= cfg.MaxHours)
        warning('trackingFigureExtension:Incomplete','Incomplete run: %s.',cfg.Tag);
    end
end
