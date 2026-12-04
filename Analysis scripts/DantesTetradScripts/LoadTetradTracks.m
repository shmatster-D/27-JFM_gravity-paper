function [Tracks, meta] = LoadTetradTracks(out_folder, born)
% Rebuilds tetrad tracks from the per-timestep files written by hub.m.
%
%   [Tracks, meta] = LoadTetradTracks(out_folder)            % every track
%   [Tracks, meta] = LoadTetradTracks(out_folder, [b1 b2])   % tracks born at timesteps b1..b2
%
% Loading every track can need a lot of memory; use born to take a subset.
%
% Tracks.id       (M x 1) track id
% Tracks.inds     (M x 4) particle indices of each tetrad
% Tracks.birth    (M x 1) timestep index at which it was found in the R band
% Tracks.len      (M x 1) number of timesteps recorded, birth included
% Tracks.doubled  (M x 1) true if it reached R >= grow_factor * R(birth);
%                 its last recorded R is then the first one that did
% Tracks.R_flat   all R histories end to end
% Tracks.offset   (M x 1) track q's R is R_flat(offset(q) + (1:len(q)))
%
% meta holds time, eta, the band factors etc., so for track q:
%   R = Tracks.R_flat(Tracks.offset(q) + (1:Tracks.len(q)));
%   t = meta.time(Tracks.birth(q) + (0:Tracks.len(q)-1));
%
% File format (step_XXXXX.mat, one per timestep ti):
%   R            R at ti of every track still growing at the start of ti, in id order
%   doubled_ids  ids of tracks whose R at ti reached grow_factor * R(birth)
%   new_first_id new tracks found at ti have ids new_first_id + (0 : n-1)
%   new_inds     their particle indices (n x 4)
%   new_R        their R at ti (birth)

meta = load(fullfile(out_folder, 'meta.mat'));
if nargin < 2
    born = [1 numel(meta.time)];
end

% Timesteps written so far (a stopped run may not have them all)
n_steps = 0;
while isfile(fullfile(out_folder, sprintf('step_%05d.mat', n_steps + 1)))
    n_steps = n_steps + 1;
end

growing = zeros(0,1,'uint32');   % ids of tracks still growing, in id order
id_lo   = inf;                   % id range of the requested tracks
id_hi   = -inf;
recs    = cell(n_steps, 1);      % per step: [id, R] of requested tracks
inds    = cell(n_steps, 1);
births  = cell(n_steps, 1);
dbl     = cell(n_steps, 1);

for ti = 1:n_steps
    S = load(fullfile(out_folder, sprintf('step_%05d.mat', ti)));
    if numel(S.R) ~= numel(growing)
        error('step_%05d.mat does not follow from the previous steps.', ti);
    end

    % R of requested tracks that are still growing
    sel = growing >= id_lo & growing <= id_hi;
    rec = [double(growing(sel)), double(S.R(sel))];

    % New tracks
    n_new   = numel(S.new_R);
    new_ids = S.new_first_id + uint32(0:n_new-1).';
    if ti >= born(1) && ti <= born(2) && n_new > 0
        id_lo = min(id_lo, double(new_ids(1)));
        id_hi = max(id_hi, double(new_ids(end)));
        rec        = [rec; double(new_ids), double(S.new_R)]; %#ok<AGROW>
        inds{ti}   = S.new_inds;
        births{ti} = repmat(ti, n_new, 1);
    end
    recs{ti} = rec;
    dbl{ti}  = double(S.doubled_ids(S.doubled_ids >= id_lo & S.doubled_ids <= id_hi));

    % Doubled tracks stop; new ones join at the end
    growing = [growing(~ismember(growing, S.doubled_ids)); new_ids];

    % Nothing left to follow
    if ti >= born(2) && ~any(growing >= id_lo & growing <= id_hi)
        break
    end
end

rec = vertcat(zeros(0,2), recs{:});
[~, o] = sort(rec(:,1));           % stable: keeps each track's steps in time order
rec = rec(o,:);

if isinf(id_lo)
    Tracks.id = zeros(0,1);
else
    Tracks.id = (id_lo:id_hi).';
end
Tracks.inds    = double(vertcat(zeros(0,4), inds{:}));
Tracks.birth   = vertcat(zeros(0,1), births{:});
Tracks.len     = accumarray(rec(:,1) - id_lo + 1, 1, [numel(Tracks.id) 1]);
Tracks.doubled = ismember(Tracks.id, vertcat(zeros(0,1), dbl{:}));
Tracks.R_flat  = rec(:,2);
Tracks.offset  = [0; cumsum(Tracks.len(1:end-1))];
end
