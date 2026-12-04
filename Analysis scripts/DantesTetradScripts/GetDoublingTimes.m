function D = GetDoublingTimes(out_folder)
% Doubling time of every tetrad in a run written by hub.m. Reads only the
% bookkeeping in the step files (no R histories), so it is quick.
%
%   D = GetDoublingTimes(out_folder)
%
% D.birth         (M x 1) timestep index at which tetrad id = 1..M was found
% D.doubled_step  (M x 1) first timestep with R >= grow_factor * R(birth),
%                 NaN if it had not happened by the last timestep on disk
% D.T_double      (M x 1) time(doubled_step) - time(birth), NaN if not doubled
% D.last_step     last timestep on disk (undoubled tetrads were followed until then)
% D.meta          contents of meta.mat (time, eta, factors, ...)
%
% Doubling times are at snapshot resolution. Tetrads born near the end of
% the run had less time to double, so averaging only the doubled ones
% under-weights slow tetrads; compare against tetrads born early enough.

D.meta = load(fullfile(out_folder, 'meta.mat'));

n_steps = 0;
while isfile(fullfile(out_folder, sprintf('step_%05d.mat', n_steps + 1)))
    n_steps = n_steps + 1;
end

births = cell(n_steps, 1);
dbl    = cell(n_steps, 1);
n_seen = 0;
for t = 1:n_steps
    S = load(fullfile(out_folder, sprintf('step_%05d.mat', t)), ...
             'doubled_ids', 'new_first_id', 'new_R');
    if double(S.new_first_id) ~= n_seen + 1
        error('step_%05d.mat: ids do not follow on from the previous steps.', t);
    end
    n_new     = numel(S.new_R);
    births{t} = repmat(t, n_new, 1);
    dbl{t}    = double(S.doubled_ids(:));
    n_seen    = n_seen + n_new;
end

D.birth        = vertcat(zeros(0,1), births{:});
D.doubled_step = nan(n_seen, 1);
for t = 1:n_steps
    D.doubled_step(dbl{t}) = t;
end
D.T_double = nan(n_seen, 1);
ok = ~isnan(D.doubled_step);
D.T_double(ok) = D.meta.time(D.doubled_step(ok)) - D.meta.time(D.birth(ok));
D.last_step = n_steps;
end
