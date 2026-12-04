function [out, ids] = ForEachTetrad(out_folder, fn)
% Calls fn once for every tetrad of a run and collects the results.
% Needs the per-tetrad files from BuildTetradTrackFiles(out_folder).
%
%   [out, ids] = ForEachTetrad(out_folder, @fn)
%
% fn receives one struct per tetrad with fields
%   id       track id
%   inds     (1 x 4) particle indices
%   birth    timestep index at birth
%   doubled  true if R reached grow_factor * R(birth) (the last R is the first that did)
%   steps    (k x 1) timestep indices, birth to last recorded step
%   t        (k x 1) times at those steps
%   eta      (k x 1) Kolmogorov length at those steps
%   R        (k x 1) R at those steps
% out(q) is fn's result for tetrad ids(q): a column vector if every result
% is a numeric or logical scalar, otherwise a cell array.
% Files are processed in parallel when a parallel pool is available.

meta = load(fullfile(out_folder, 'meta.mat'));
time = meta.time(:);
eta  = meta.eta(:);
d    = dir(fullfile(out_folder, 'tracks', 'tracks_*.mat'));
if isempty(d)
    error('No track files in %s. Run BuildTetradTrackFiles first.', fullfile(out_folder, 'tracks'));
end
names = sort({d.name});

outs = cell(numel(names), 1);
idc  = cell(numel(names), 1);
parfor f = 1:numel(names)
    L   = load(fullfile(out_folder, 'tracks', names{f}));
    n   = numel(L.len);
    off = [0; cumsum(double(L.len))];
    o   = cell(n, 1);
    for q = 1:n
        steps = double(L.birth(q)) + (0:double(L.len(q))-1).';
        tr = struct('id', double(L.first_id) + q - 1, ...
                    'inds', double(L.inds(q,:)), ...
                    'birth', steps(1), ...
                    'doubled', L.doubled(q), ...
                    'steps', steps, ...
                    't', time(steps), ...
                    'eta', eta(steps), ...
                    'R', double(L.R_flat(off(q)+1 : off(q+1))));
        o{q} = fn(tr);
    end
    outs{f} = o;
    idc{f}  = double(L.first_id) + (0:n-1).';
end

out = vertcat(outs{:});
ids = vertcat(idc{:});
if all(cellfun('prodofsize', out) == 1) && all(cellfun(@(x) isnumeric(x) || islogical(x), out))
    out = vertcat(out{:});
end
end
