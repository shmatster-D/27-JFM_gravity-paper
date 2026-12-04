%% Load folder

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

% Get betas (correspond a bit differently this time around)
betas = h5read([folder,'/',list{1}],'/beta');
beta_un = unique(betas);
beta_0  = beta_un(1);
beta_3  = beta_un(2);

% Choose beta for proceeding analysis.
beta_choose = beta_3;
beta_cond   = betas == beta_choose;


%% Tetrad analysis

% Start a parallel pool for the tetrad search (reuses one if already open).
% Without the Parallel Computing Toolbox, parfor just runs as a serial loop.
if exist('gcp','file') && isempty(gcp('nocreate'))
    parpool(2);
end

L_box       = 1;      % Periodic box length (particle positions lie in [0,1))
tmin_factor = 11.4;   % R band, in units of the Kolmogorov length
tmax_factor = 17.1;
grow_factor = 2;      % a track ends once R >= grow_factor * (its R at birth)

% Every track's R is written to disk at every timestep, one file per
% timestep (step_XXXXX.mat), so a run that stops part-way keeps everything
% finished so far. LoadTetradTracks.m puts the tracks back together.
% Each track gets an id (1, 2, 3, ... in order of discovery) and keeps
% being updated until R >= grow_factor * R(birth); after that it is left alone.
% The growing tracks are checkpointed every checkpoint_every timesteps.
% To continue a run that stopped, set resume_folder to its output folder.
resume_folder    = '';
checkpoint_every = 25;

% Only tracks that are still growing are kept in memory, in id order:
Growing.id    = zeros(0,1,'uint32');   % track id
Growing.inds  = zeros(0,4,'uint32');   % particle indices
Growing.R0    = zeros(0,1,'single');   % R at birth
Growing.birth = zeros(0,1);            % timestep index of birth
next_id  = uint32(1);
ti_start = 1;

if isempty(resume_folder)
    out_folder = fullfile(root_folder, 'Tetrads', sprintf('%s_beta%g_%s', ...
        run1(2:end), beta_choose, char(datetime('now','Format','yyyyMMdd_HHmmss'))));
    mkdir(out_folder);
    save(fullfile(out_folder,'meta.mat'), 'folder','list','time','eta', ...
        'beta_choose','tmin_factor','tmax_factor','grow_factor','L_box');
else
    out_folder = resume_folder;
    % Refuse to mix settings within one output folder
    old = load(fullfile(out_folder,'meta.mat'));
    if ~isequal(old.folder, folder) || old.beta_choose ~= beta_choose || ...
       old.tmin_factor ~= tmin_factor || old.tmax_factor ~= tmax_factor || ...
       ~isfield(old,'grow_factor') || old.grow_factor ~= grow_factor || old.L_box ~= L_box
        error('Settings differ from those in %s/meta.mat; not resuming.', out_folder);
    end
    ckpt = fullfile(out_folder, 'checkpoint.mat');
    if isfile(ckpt)
        C = load(ckpt);
        Growing  = C.Growing;
        next_id  = C.next_id;
        ti_start = C.ti_done + 1;
    end
    % Timesteps after the checkpoint are simply redone; their files are overwritten.
end
fprintf('Writing tetrad tracks to %s, starting at timestep %d\n', out_folder, ti_start);

% Get some nice loading bar in there
N_t = length(time);
step = round(N_t/N_t);
bar  = waitbar(0,"Following Tetrads...");

for ti = ti_start:N_t
    this_eta  = eta(ti);

    % Get particle trajectory data
    xp_all  = h5read([folder,'/',list{ti}],'/xp');
    xp      = xp_all(beta_cond,:);
    N       = size(xp,1);

    threshold_min = tmin_factor * this_eta;
    threshold_max = tmax_factor * this_eta;
    % In a tetrad, sum of the 6 squared pair distances = 4R^2, and one pair
    % can take at most half of it, so every pair is within sqrt(2)*R.
    r_cut = sqrt(2)*threshold_max;

    % First: R of every growing track at this timestep, and which of them
    % have now doubled. Compare in single, the precision R is stored in.
    R_now   = single(GetR_periodic(xp, Growing.inds, L_box));
    doubled = R_now >= grow_factor * Growing.R0;

    % Next: find all tetrads in the band; those not already growing start new tracks.
    % Add periodic images of particles near the faces so rangesearch finds
    % neighbours across the boundary; pad_src maps padded rows -> particle.
    [x_pad, pad_src] = PeriodicPad(xp, r_cut, L_box);
    neighbors = rangesearch(x_pad, xp, r_cut);

    s3_max = 3*threshold_max^2;   % 3 points of a tetrad: sum of their 3 squared pair distances <= 3R^2
    d2_max = 2*threshold_max^2;   % any pair: squared distance <= 2R^2
    s4_min = 4*threshold_min^2;   % all 4 points: sum of 6 squared pair distances = 4R^2
    s4_max = 4*threshold_max^2;

    new_inds = cell(N,1);
    new_Rs   = cell(N,1);
    parfor i = 1:N
        % Each tetrad is built only from its smallest particle index i,
        % so keep neighbours with a larger index (this also drops i itself).
        nb = neighbors{i};
        nb = nb(pad_src(nb) > i);
        n  = numel(nb);
        if n < 3
            continue
        end

        % Squared distances: i -> neighbours, and neighbour <-> neighbour
        P   = x_pad(nb,:);
        di2 = sum((P - xp(i,:)).^2, 2);
        D2  = sum((permute(P,[1 3 2]) - permute(P,[3 1 2])).^2, 3);

        % Pairs (j,k), j<k, whose triangle with i can still be in a tetrad
        S3     = di2 + di2.' + D2;
        [j, k] = find(triu(S3 < s3_max & D2 < d2_max, 1));
        if isempty(j)
            continue
        end

        % Add a 4th particle l > k: S(p,l) = sum of the 6 squared pair distances
        S  = S3(j + (k-1)*n) + di2.' + D2(j,:) + D2(k,:);
        ok = S >= s4_min & S < s4_max & ((1:n) > k);
        [p, l] = find(ok);
        if isempty(p)
            continue
        end

        src = pad_src(nb);
        src = src(:);
        new_inds{i} = sort([repmat(i, numel(p), 1), src(j(p)), src(k(p)), src(l)], 2);
        new_Rs{i}   = sqrt(S(p + (l-1)*size(S,1))) / 2;
    end

    % Drop tetrads that are already being tracked (and still growing)
    new_inds = uint32(vertcat(zeros(0,4), new_inds{:}));   % zeros(0,4) keeps 4 columns
    new_Rs   = single(vertcat(zeros(0,1), new_Rs{:}));     % even if nothing was found
    already  = ismember(new_inds, Growing.inds(~doubled,:), 'rows');
    new_inds = new_inds(~already,:);
    new_Rs   = new_Rs(~already);
    n_new    = numel(new_Rs);

    % Write this timestep's record (see LoadTetradTracks.m for the format)
    Step.R            = R_now;                  % for every track growing at the start of this step, in id order
    Step.doubled_ids  = Growing.id(doubled);    % tracks that reached grow_factor * R0 at this step
    Step.new_first_id = next_id;                % new tracks get ids new_first_id + (0 : n_new-1)
    Step.new_inds     = new_inds;
    Step.new_R        = new_Rs;                 % their R at birth (this step)
    SaveAtomic(fullfile(out_folder, sprintf('step_%05d.mat', ti)), Step, '-v6');

    % Doubled tracks stop being updated; new tracks join at the end (ids increase)
    keep = ~doubled;
    Growing.id    = [Growing.id(keep);    next_id + uint32(0:n_new-1).'];
    Growing.inds  = [Growing.inds(keep,:); new_inds];
    Growing.R0    = [Growing.R0(keep);    new_Rs];
    Growing.birth = [Growing.birth(keep); repmat(ti, n_new, 1)];
    next_id       = next_id + uint32(n_new);

    % for i = 1 : (N-3)
    %     for j = (i+1) : (N-2)
    %         for k = (j+1) : (N-1)
    %             for l = (k+1) : N
    %                 inds = sort([i,j,k,l]);
    %                 x_tetrad = xp(inds,:);
    %                 R = GetR(x_tetrad);

    %                 if  (threshold_min <= R) &&...
    %                     (R < threshold_max)  &&...
    %                     ~ismember(inds,all_inds,'rows')

    %                     LiveTracks.inds(end + 1,:) = sort([i,j,k,l]);
    %                     LiveTracks.Rs{end+1} = R;
    %                     LiveTracks.ts{end+1} = this_time;

    %                     all_inds = LiveTracks.inds;
    %                 end
    %             end
    %         end
    %     end
    % end

    if mod(ti, step) == 0 || ti == N_t
        waitbar(ti / N_t, bar, sprintf('Progress: %d / %d', ti , N_t));
    end

    if mod(ti, checkpoint_every) == 0 || ti == N_t
        C = struct('Growing', Growing, 'next_id', next_id, 'ti_done', ti);
        SaveAtomic(fullfile(out_folder, 'checkpoint.mat'), C, '-v7.3');
    end

end




function R = GetR_periodic(xp, inds, L)
    % R for many tetrads at once. inds = M x 4 particle indices.
    % Positions are unwrapped relative to each tetrad's first particle
    % (minimum image), so tetrads straddling the box boundary are handled.
    M = size(inds,1);
    X = reshape(xp(inds,:), M, 4, 3);      % M x 4 x 3
    d = X - X(:,1,:);
    d = d - L*round(d/L);
    c = mean(d, 2);
    R = sqrt(sum((d - c).^2, [2 3]));
end

function [x_pad, src] = PeriodicPad(x, r, L)
    % Append shifted copies of particles within r of a face (all 26
    % neighbouring images). src(k) is the original particle of padded row k.
    % Assumes positions are wrapped into [0,L) and r < L/2.
    N     = size(x,1);
    x_pad = {x};
    src   = {(1:N).'};
    for sx = -1:1
        for sy = -1:1
            for sz = -1:1
                s = [sx sy sz];
                if all(s == 0)
                    continue
                end
                % Shift +L copies particles near the low face, -L the high face
                sel = all( (s == 0) | (s == 1 & x < r) | (s == -1 & x >= L - r), 2);
                x_pad{end+1} = x(sel,:) + L*s; %#ok<AGROW>
                src{end+1}   = find(sel);      %#ok<AGROW>
            end
        end
    end
    x_pad = vertcat(x_pad{:});
    src   = vertcat(src{:});
end

function SaveAtomic(fname, S, fmt)
    % Save the fields of struct S to fname, via a temporary file and a
    % rename, so a crash never leaves a half-written file behind.
    if strcmp(fmt, '-v7.3')
        save([fname '.part'], '-struct', 'S', '-v7.3', '-nocompression');
    else
        save([fname '.part'], '-struct', 'S', fmt);
    end
    movefile([fname '.part'], fname);
end



