%% PDF of tetrad doubling times
% Uses GetDoublingTimes (snapshot resolution, see TetradDoublingAnalysis.m)
out_folder = '/home/dante/Datasets/Stdecay projects/Tetrads/Re180_HIT_MLS_beta-1_20261204_103300';

D  = GetDoublingTimes(out_folder);
ok = ~isnan(D.T_double);
T2 = D.T_double(ok);
fprintf('%d of %d tetrads doubled by timestep %d\n', nnz(ok), numel(ok), D.last_step);
fprintf('Mean doubling time %.4g, median %.4g\n', mean(T2), median(T2));

% Tetrads born late had less time to double, which biases the PDF towards
% short times. Also show only tetrads born at least max_wait steps before the end.
max_wait = 200;
early    = D.birth <= D.last_step - max_wait;
T2_early = D.T_double(early & ok);
fprintf('Born >= %d steps before the end: %d tetrads, %.2f%% never doubled\n', ...
    max_wait, nnz(early), 100*mean(~ok(early)));

%% Get some stats
root_folder = '/home/dante/Datasets/Stdecay projects';
run1 = '/Re180_HIT_MLS';
folder = [root_folder,run1];
set(0,'DefaultFigureWindowStyle','docked')
list  = GetFileList(folder,'*.h5');

% Load some stats
stats = GetBasicStats(folder);
time  = stats{1,2};
eta   = stats{11,2};
t_eta = stats{8,2};

%% PDF
T_2_eta = T2 / mean(t_eta);
n_bins = 60;
edges  = linspace(0, max(T_2_eta), n_bins + 1);
ctrs   = (edges(1:end-1) + edges(2:end)) / 2;
p_all   = histcounts(T_2_eta,       edges, 'Normalization', 'pdf');

figure('Color', 'w');
semilogy(ctrs, p_all, 'o-', 'LineWidth', 1.2, 'MarkerSize', 4); hold on
xlabel('$T_2(\langle \tau_\eta \rangle)$', 'Interpreter', 'latex');
ylabel('PDF$(T_2)$', 'Interpreter', 'latex');
legend({'$\beta$=0'}, ...
    'Interpreter', 'latex', 'Location', 'northeast');
title(sprintf('Doubling times'), 'Interpreter', 'latex');
set(gca, 'FontSize', 32, 'TickLabelInterpreter', 'latex');
grid on; box on

% Mean doubling time
T2_mean = mean(T_2_eta);
xline(T2_mean, '--k', sprintf('$\\langle T_2 \\rangle = %.4f \\langle \\tau_{\\eta} \\rangle$', T2_mean), ...
    'LineWidth', 1.2, 'Interpreter', 'latex', 'FontSize', 24, ...
    'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'right', ...
    'LabelOrientation', 'horizontal', 'HandleVisibility', 'off');
savefig("T2_scaled")
