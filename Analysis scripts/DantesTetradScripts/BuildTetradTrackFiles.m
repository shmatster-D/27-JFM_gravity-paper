function BuildTetradTrackFiles(out_folder, mem_gb, values_per_file)
% Regroups the per-timestep files written by hub.m into per-tetrad files,
% so each tetrad's whole history can be read in one place (ForEachTetrad).
% Run it once per finished run. Output: out_folder/tracks/tracks_XXXXX.mat,
% each holding complete tracks for a contiguous range of ids:
%   first_id   id of the first track in the file
%   inds       (n x 4) particle indices
%   birth      (n x 1) timestep index at birth
%   len        (n x 1) number of timesteps recorded, birth included
%   doubled    (n x 1) true if R reached grow_factor * R(birth); that R is the last one
%   R_flat     histories end to end: track q is R_flat(sum(len(1:q-1)) + (1:len(q)))
%
%   BuildTetradTrackFiles(out_folder)
%   BuildTetradTrackFiles(out_folder, mem_gb, values_per_file)
%
% mem_gb (default 8) caps the memory used for R per pass over the step
% files; values_per_file (default 5e7, ~200 MB) sets the size of each file.
% Any tracks_*.mat already in out_folder/tracks are replaced.

if nargin < 2 || isempty(mem_gb),          mem_gb = 8;            end
if nargin < 3 || isempty(values_per_file), values_per_file = 5e7; end

D     = GetDoublingTimes(out_folder);
n     = D.last_step;
M     = numel(D.birth);
birth = D.birth;
dstep = D.doubled_step;
last  = dstep;
last(isnan(last)) = n;
len   = last - birth + 1;

% Split ids into files (never splitting a track), and files into passes
start   = cumsum(len) - len;                       % values before each track
[~, ~, file_of] = unique(floor(start / values_per_file));
file_lo = accumarray(file_of, (1:M).', [], @min);
file_hi = accumarray(file_of, (1:M).', [], @max);
budget  = mem_gb * 1e9 / 8;                        % values per pass (4 B each, plus headroom)
[~, ~, pass_of_file] = unique(floor(start(file_lo) / budget));

track_dir = fullfile(out_folder, 'tracks');
if ~isfolder(track_dir)
    mkdir(track_dir);
end
delete(fullfile(track_dir, 'tracks_*.mat'));

for p = 1:max(pass_of_file)
    files = find(pass_of_file == p);
    lo = file_lo(files(1));
    hi = file_hi(files(end));
    fprintf('Pass %d of %d: tracks %d to %d\n', p, max(pass_of_file), lo, hi);

    % Tracks with id < lo that are growing at the start of step t; they come
    % before this pass's tracks in each step file's R (which is in id order)
    born_cnt = accumarray(birth(1:lo-1), 1, [n 1]);
    d_before = dstep(1:lo-1);
    dbl_cnt  = accumarray(d_before(~isnan(d_before)), 1, [n 1]);
    before   = [0; cumsum(born_cnt - dbl_cnt)];    % before(t) = count at start of step t

    q_len  = len(lo:hi);
    off    = [0; cumsum(q_len)];
    R_flat = zeros(off(end), 1, 'single');
    inds   = zeros(hi - lo + 1, 4, 'uint32');

    list = zeros(0,1);                             % this pass's growing ids, in id order
    for t = birth(lo):max(last(lo:hi))
        S = load(fullfile(out_folder, sprintf('step_%05d.mat', t)));

        % R at step t of this pass's growing tracks
        if ~isempty(list)
            if numel(S.R) < before(t) + numel(list)
                error('step_%05d.mat is shorter than expected.', t);
            end
            q = list - lo + 1;
            R_flat(off(q) + (t - birth(list)) + 1) = S.R(before(t) + (1:numel(list)));
        end

        % Tracks born at step t in this pass
        new_ids = double(S.new_first_id) + (0:numel(S.new_R)-1).';
        sel     = new_ids >= lo & new_ids <= hi;
        q       = new_ids(sel) - lo + 1;
        R_flat(off(q) + 1) = S.new_R(sel);
        inds(q,:)          = S.new_inds(sel,:);

        % Growing at the start of the next step
        list = [list(dstep(list) ~= t); new_ids(sel)];
    end

    % Write this pass's files
    for f = files.'
        a = file_lo(f);
        b = file_hi(f);
        q = (a:b) - lo + 1;
        T.first_id = a;
        T.inds     = inds(q,:);
        T.birth    = uint16(birth(a:b));
        T.len      = uint16(len(a:b));
        T.doubled  = ~isnan(dstep(a:b));
        T.R_flat   = R_flat(off(q(1)) + 1 : off(q(end) + 1));
        save(fullfile(track_dir, sprintf('tracks_%05d.mat', f)), '-struct', 'T', '-v7.3', '-nocompression');
    end
end
fprintf('Wrote %d track files to %s\n', numel(file_lo), track_dir);
end
