function stats = GetBasicStats(folder)
% Retrieves basic fluid stats from the "dissipation.out" and "rms.out"
% files (including sim time, kolm scales, int scales, etc; accounting for
% any time-rewinding the integrator may have done while performing the
% simulation)

% Get data out of the .out files
try
    list = GetFileList(folder,'*.out');
    raw_dissip_file=dlmread([folder,'/',list{1}]);
    raw_u_file=dlmread([folder,'/',list{2}]);

    % Eliminate duplicate entries
    dissip_file = EliminateDupes(raw_dissip_file);
    u_file      = EliminateDupes(raw_u_file);
    
    indexfiles = GetFileList(folder,'*.h5');
    indexes = zeros(length(indexfiles),1);
    for i = 1:length(indexfiles)
        indexfiles{i} = erase(indexfiles{i},'.h5');
        splitfilename = split(indexfiles{i},'_');
        indexes(i) = str2double(splitfilename{end})+1;
    end

    % if max(indexes) ~= length(dissip_file(:,1))
    %     error("length of filtered dissipation.out does not match length of files!")
    % end
    
    time        = dissip_file(indexes,1);
    dissipation = dissip_file(indexes,2);
    keta        = dissip_file(indexes,3);
    Re_lambdaOT = dissip_file(indexes,4);
    u_prime     = u_file(indexes,5);

catch e
    % fprintf("\n No .out file found! Assuming stationary state... \n")
    fprintf(e.message)

    indexfiles = GetFileList(folder,'*.h5');
    time        = zeros(length(indexfiles),1);
    dissipation = zeros(length(indexfiles),1);
    keta        = zeros(length(indexfiles),1);
    Re_lambdaOT = zeros(length(indexfiles),1);
    u_prime     = zeros(length(indexfiles),1);
end

% From private communication with Rodolfo Ostilla Monico
viscosities = [1/1000  , 1/4000  , 1/5000   ];
StTimes     = [1.5e-2, 1.2e-2, 4.58e-3];
tLs         = [0.25  , 0.4   , 0.21   ];

% Specify some quantities just based on initial Taylor-Reynolds number
run1 = split(folder,'/');
run1 = cell2mat(run1(end));
if run1(3:4) == '65'
    viscosity = viscosities(1);
    StTime    = StTimes(1);
    tL        = tLs(1);
    Re_lambda = 65;
    decay_const = 1.5628; % See collection 4
elseif run1(3:5) =='115'
    viscosity = viscosities(2);
    StTime    = StTimes(2);
    tL        = tLs(2);
    Re_lambda = 115;
    decay_const = 1.5742;
elseif run1(3:5) =='180'
    viscosity = viscosities(3);
    StTime    = StTimes(3);
    tL        = tLs(3);
    Re_lambda = 180;
    decay_const = 1.3638;
end

% Compute some kolmogorov scales
if all(dissipation~=0)
    t_eta = sqrt(viscosity./dissipation); % Kolmogorov time
    tL_OT = (u_prime.^2./dissipation); % Large eddy time
    eta = (viscosity^3./dissipation).^(1/4); % Kolm. length
else
    t_eta = StTime;
    tL_OT = [];
    eta   = sqrt(viscosity*t_eta);
end

% Get t_eta dot
t_eta_dot = gradient(t_eta)./gradient(time);

stats = {'time',time
         'dissipation',dissipation
         'keta',keta
         'Re_lambdaOT',Re_lambdaOT
         'u_prime',u_prime
         'viscosity',viscosity
         'tL',tL
         't_eta',t_eta
         'Re_lambda',Re_lambda;
         'tL_OT',tL_OT
         'eta'  , eta
         'decay_const',decay_const
         't_eta_dot',t_eta_dot};
end

% Account for time-rewinding in integrator
% function dissip_file = EliminateDupes(raw_dissip_file)
%     dissip_file = ones(length(raw_dissip_file),length(raw_dissip_file(1,:))) * -1;
%     dissip_file(1,:) = raw_dissip_file(1,:);
%     steps_back = 0;
%     for i = (2:length(raw_dissip_file))
%         idissip = i - steps_back;
%         dissip_file(idissip,:) = raw_dissip_file(i,:);
%         stepsize_condition = abs(dissip_file(idissip-1,1) - dissip_file(idissip,1)) < 8e-3;
%         skipback_condition = dissip_file(idissip-1,1) - dissip_file(idissip,1) > 0;
%         if stepsize_condition || skipback_condition
%             [~,rewind_ind] = min(abs(dissip_file(1:idissip-1,1) - dissip_file(idissip,1)));
%             steps_back = steps_back + (idissip - rewind_ind);
%             dissip_file(rewind_ind,:) = raw_dissip_file(i,:);
%             dissip_file(rewind_ind+1:end,:) = -1;
%         end
%     end
%     dissip_file(idissip+1:end,:) = [];
% end

function out = EliminateDupes(raw)
    t    = raw(:,1);
    keep = false(size(t));
    tmin = inf;
    for i = numel(t):-1:1
        if t(i) < tmin          % add a small tolerance here if times jitter
            keep(i) = true;
            tmin    = t(i);
        end
    end
    out = raw(keep,:);
end