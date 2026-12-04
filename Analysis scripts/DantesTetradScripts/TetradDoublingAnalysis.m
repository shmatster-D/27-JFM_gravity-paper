%% Mean tetrad doubling time
% out_folder: the output folder of a run of hub.m (printed when it starts)
out_folder = '';

%% Quick: doubling times at snapshot resolution, without reading R histories
D  = GetDoublingTimes(out_folder);
ok = ~isnan(D.T_double);
fprintf('%d of %d tetrads doubled by timestep %d\n', nnz(ok), numel(ok), D.last_step);
fprintf('Mean doubling time %.4g, median %.4g\n', mean(D.T_double(ok)), median(D.T_double(ok)));

% Tetrads born late had less time to double, so the mean over doubled ones
% leans short. One check: only use tetrads born at least max_wait steps
% before the end, and see how many of those never doubled.
max_wait = 200;
early    = D.birth <= D.last_step - max_wait;
fprintf('Born >= %d steps before the end: %d tetrads, %.2f%% never doubled, mean %.4g\n', ...
    max_wait, nnz(early), 100*mean(isnan(D.T_double(early))), mean(D.T_double(early & ok)));

%% General: loop over every tetrad
% Build the per-tetrad files once per run (later calls can skip this line)
BuildTetradTrackFiles(out_folder);

% Example: doubling time with linear interpolation of R between the last
% two snapshots, instead of snapshot resolution
grow_factor = D.meta.grow_factor;
[T_interp, ids] = ForEachTetrad(out_folder, @(tr) InterpDoublingTime(tr, grow_factor));
fprintf('Mean interpolated doubling time %.4g\n', mean(T_interp, 'omitnan'));


function T = InterpDoublingTime(tr, grow_factor)
    % Time from birth until R first reaches grow_factor * R(birth), with
    % linear interpolation between the last two snapshots. NaN if never.
    T = NaN;
    if ~tr.doubled
        return
    end
    R_target = grow_factor * tr.R(1);
    t1 = tr.t(end-1);  t2 = tr.t(end);
    R1 = tr.R(end-1);  R2 = tr.R(end);
    T  = t1 + (R_target - R1) * (t2 - t1) / (R2 - R1) - tr.t(1);
end
