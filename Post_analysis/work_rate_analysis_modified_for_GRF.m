%This function takes force plate data and detected heel strikes to generate calculated COM velocity/work rate etc
%Adapted from SplitBelt_ILM.m from https://github.com/focussash/SplitbeltMechWork-from-Donelan/blob/master/SplitBelt_ILM.m

% The coordinates defined in this code is the same as post_analysis_func (as should be, since this load mats from that code), which is DIFFERENT from QTM
% In this coordinate frame, X is medial-lateral and Y is fore-aft

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% For testing purpose - legacy, will delete soon as of 2024/11/01

% %Extract information from the mat, to be replaced by directly loading an extracted mat
% [SLA,SL_fast,SL_slow,t_HS_fast,t_HS_slow,t_toeoff_fast,t_toeoff_slow,Fx,Fy,Fz] = Post_recording_analysis_func(raw_data);
% current_file = 'F:\Test_temp.mat';
% data = load(current_file);
% fieldname = fieldnames(data);
% raw_data = data.(fieldname{1});
% subject_mass = 102; %In kg, this is the reported mass 
% SBR = 3;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Note the speeds are in negative direction as human
belt_speed_fast = -2/(SBR+1)*SBR;
belt_speed_slow = -2/(SBR+1);

mass_offset = 1.8; %In kg, this is the approximate mass of COSMED
subject_mass = subject_mass + mass_offset;

%Define constants/variables that don't really change
g = 9.81; 
fps = 100;

%In case the data contains NaN, cast them to zero
Fx(isnan(Fx)) = 0;
Fy(isnan(Fy)) = 0;
Fz(isnan(Fz)) = 0;

%Reorganize force data to each leg. 1 is right belt and 2 is left belt
%Seems the raw force data we receive would be the force APPLIED on forceplate, in its own coordinate frame, and needs negating X and Y to be GRF
fr_all = [-Fx(:,1),-Fy(:,1),Fz(:,1)];
fl_all = [-Fx(:,2),-Fy(:,2),Fz(:,2)];

%Note that we don't specify a minimum duration for the step lengths, as my step detection algorithm should have already handled that

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%First, break up force plate data into strides for downstream COM/work rate analysis
%forcePerStride function in original code

% Create arrays to store bias forces
fxBiasStride=zeros(length(t_HS_fast)-1,1);
fyBiasStride=zeros(length(t_HS_fast)-1,1);
fzBiasStride=zeros(length(t_HS_fast)-1,1);
flyBiasStride=zeros(length(t_HS_fast)-1,1);
fryBiasStride=zeros(length(t_HS_fast)-1,1);


tStride = diff(t_HS_fast); %Stride lengths in seconds (counted as slow HS to slow HS)
t_HS_slow = round(t_HS_slow*fps); %Convert to frames for indexing
t_HS_fast = round(t_HS_fast*fps); %Convert to frames for indexing

for i = 2:length(t_HS_fast)
    fStride.l{i-1,:} = fl_all(t_HS_fast(i-1):t_HS_fast(i),:);
    fStride.r{i-1,:} = fr_all(t_HS_fast(i-1):t_HS_fast(i),:);
    fStride.total{i-1,:} = fStride.l{i-1,1}(:,1:3)+fStride.r{i-1,1}(:,1:3);
    
    % Now we can sum up the total force over each stride. ideally this
    % should be zero for each stride for the x and y directions, and equals to mg for Z direction.
    % this is to test if there is something causing non-zero forces
    % during the trial.
    fxBiasStride(i-1) = mean(fStride.total{i-1,1}(:,1));
    fyBiasStride(i-1) = mean(fStride.total{i-1,1}(:,2));
    fzBiasStride(i-1) = mean(fStride.total{i-1,1}(:,3));
    flyBiasStride(i-1) = mean(fStride.l{i-1,1}(:,2));
    fryBiasStride(i-1) = mean(fStride.r{i-1,1}(:,2));
end

fBias.meanfxBiasStride = mean(fxBiasStride);
fBias.meanfyBiasStride = mean(fyBiasStride);
fBias.meanfzBiasStride = mean(fzBiasStride)-(subject_mass*g);

%Because we segregate the strides from the first fast strike, we need to normalize that to time 0
t_HS_slow = t_HS_slow - t_HS_fast(1);
t_HS_fast = t_HS_fast - t_HS_fast(1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Now, compute power (ComputePower function in original code)

g = 9.81;
Fs = fps; %Sampling rate for force data, required for cumtrapz - note here, it's fps instead of fps*10, because we only received 1 force data per frame

ftot = fStride.total;
fl = fStride.l;
fr = fStride.r;
speedL = belt_speed_fast;
speedR = belt_speed_slow;


% Integrates total forces over a stride to get center of mass velocity.
for i=1:length(ftot)
    % estimate mass for each stride. this is important since we are
    % intergrating force and then dividing by mass to get velocity. Ideally,
    % we would have very precise and accurate estimates of force and mass
    % so that we can just divide the integral by the same exact constant
    % in each stride. But since we do not, we estimate mass at each stride
    % to account for the noise in force from that stride, and to get a
    % continuous looking velocity. i.e. the velocity at the end of one
    % stride matches the velocity at the beginning of the next stride.
    mass = mean(ftot{i}(:,3))/g;

    % velocity of the center of mass.
    % medio-lateral velocity
    vcom{i}(:,1) = (cumtrapz(ftot{i}(:,1)) / (mass*Fs));
    vcom{i}(:,1) = vcom{i}(:,1) - mean(vcom{i}(:,1));
    % fore-aft velcoity
    vcom{i}(:,2) = (cumtrapz(ftot{i}(:,2)) / (mass*Fs));
    vcom{i}(:,2) = vcom{i}(:,2) - mean(vcom{i}(:,2));
    % vertical velocity
    vcom{i}(:,3) = (cumtrapz(ftot{i}(:,3)-(mass*g)) / (mass*Fs));
    vcom{i}(:,3) = vcom{i}(:,3) - mean(vcom{i}(:,3));
    
    % CoM displacement
    dcom{i}(:,1) = cumtrapz(vcom{i}(:,1))/Fs; %medio-lateral
    dcom{i}(:,2) = cumtrapz(vcom{i}(:,2))/Fs; %fore-aft
    dcom{i}(:,3) = cumtrapz(vcom{i}(:,3))/Fs; %vertical
    
    % velocity of the left belt
    vltread{i}(:,1) = zeros(length(ftot{i}(:,1)),1); %medio-lateral
    vltread{i}(:,2) = ones(length(ftot{i}(:,1)),1) * speedL; %fore-aft
    vltread{i}(:,3) = zeros(length(ftot{i}(:,1)),1); %vertical
    
    % velocity of the right belt
    vrtread{i}(:,1) = zeros(length(ftot{i}(:,1)),1); %medio-lateral
    vrtread{i}(:,2) = ones(length(ftot{i}(:,1)),1) * speedR; %fore-aft
    vrtread{i}(:,3) = zeros(length(ftot{i}(:,1)),1); %vertical
    
    % compute mechanical power
    plcom{i} = dot(fl{i}(:,1:3),vcom{i}(:,1:3),2); %power generated on the CoM due to the left leg
    prcom{i} = dot(fr{i}(:,1:3),vcom{i}(:,1:3),2); %power generated on the CoM due to the right leg

    %Note here that by definitions in the paper, I swapped the signs for the forces, because these should be the "applied forces" not GRF
    pltread{i} = dot(-fl{i}(:,1:3),vltread{i}(:,1:3),2); %power generated by left leg on left belt
    prtread{i} = dot(-fr{i}(:,1:3),vrtread{i}(:,1:3),2); %power generated by right leg on right belt

    pl{i} = plcom{i} + pltread{i}; %total power generated by left leg
    pr{i} = prcom{i} + prtread{i}; %total power generated by the right leg    

    %Interpolate these variables into gait cycle percentage
    sample_length = length(pl{i}); %How many data points are within this stride
    sample_pts = linspace(0,1,sample_length); 
    seg_pts = linspace(0,1,200); %I use 200 instead of 100 to make it smoother for plotting

    %Now, segment these variables using interp1
    %Velocity: (Note that dcom_seg isn't yet in use as of 20241103 - if we were to use this, we will further segment it into fast and slow steps)
    vcom_seg{i}(:,1)= interp1(sample_pts, vcom{i}(:,1),seg_pts);
    vcom_seg{i}(:,2)= interp1(sample_pts, vcom{i}(:,2),seg_pts);
    vcom_seg{i}(:,3)= interp1(sample_pts, vcom{i}(:,3),seg_pts);
    dcom_seg{i}(:,1)= interp1(sample_pts, dcom{i}(:,1),seg_pts);
    dcom_seg{i}(:,2)= interp1(sample_pts, dcom{i}(:,2),seg_pts);
    dcom_seg{i}(:,3)= interp1(sample_pts, dcom{i}(:,3),seg_pts);

    %Power:
    plcom_seg{i} = interp1(sample_pts, plcom{i},seg_pts);
    prcom_seg{i} = interp1(sample_pts, prcom{i},seg_pts);
    pl_seg{i} = interp1(sample_pts, pl{i},seg_pts);
    pr_seg{i} = interp1(sample_pts, pr{i},seg_pts);
    pltread_seg{i} = interp1(sample_pts, pltread{i},seg_pts);
    prtread_seg{i} = interp1(sample_pts, prtread{i},seg_pts);
end

%separate displacement of com into that during the fast step and slow step
%This part is now the same as original work as I rewrote my heel strike detection to start counting a stride with fast step
j=1;
cum_idx = 0; %Since we broke forces into strides, need to keep track of the cumulative index 
for i=1:length(dcom)
    if isnan(t_HS_slow(i))|| t_HS_slow(i)==0, continue; end
    dFastStep{j}.com = dcom{i}(1:(t_HS_slow(i)-cum_idx),1:3);
    dSlowStep{j}.com = dcom{i}((t_HS_slow(i)-cum_idx):end,1:3);
    j=j+1;
    cum_idx = cum_idx + length(dcom{i}) - 1; %-1 because the start index of next stride is the end index of current stride, so we are double counting this time point twice
end

% combine all related varaibles
vStride.com = vcom;
vStride.ltread = vltread;
vStride.rtread = vrtread;
pStride.lcom = plcom;
pStride.rcom = prcom;
pStride.ltread = pltread;
pStride.rtread = prtread;
pStride.l = pl;
pStride.r = pr;

vStride_seg.com = vcom_seg;
pStride_seg.lcom = plcom_seg;
pStride_seg.rcom = prcom_seg;
pStride_seg.ltread = pltread_seg;
pStride_seg.rtread = prtread_seg;
pStride_seg.l = pl_seg;
pStride_seg.r = pr_seg;


%%%%%%%%%%%%%%%%%%%%%%%workPerStride%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%This part is pratically copy-pasted from Donelan github
%% Compute work done per stride
    for q=1:length(pStride.lcom)
        plcomstride = pStride.lcom{q};
        prcomstride = pStride.rcom{q};
        pltreadstride = pStride.ltread{q};
        prtreadstride = pStride.rtread{q};
        plstride = pStride.l{q};
        prstride = pStride.r{q};

        %% work and work rate: performed on the center of mass
        %work performed on the center of mass through the left leg. note that
        %this does not necessarily mean that the work was done by the leg, some
        %of it is done by the treadmill but tranferred through the leg. so,
        %this will not correspond to the energy spent by the leg to do work on
        %the center of mass.
        wlcompos(q) = trapz(plcomstride(plcomstride>0))*(1/Fs);
        wlcomneg(q) = trapz(plcomstride(plcomstride<0))*(1/Fs);

        %work performed on the center of mass through the right leg.
        wrcompos(q) = trapz(prcomstride(prcomstride>0))*(1/Fs);
        wrcomneg(q) = trapz(prcomstride(prcomstride<0))*(1/Fs);  
        
        %work rate performed on the center of mass through the right leg.
        wlcomposRate(q) = wlcompos(q)/tStride(q);
        wlcomnegRate(q) = wlcomneg(q)/tStride(q);
        wrcomposRate(q) = wrcompos(q)/tStride(q);
        wrcomnegRate(q) = wrcomneg(q)/tStride(q);
        
        %work performed on the center of mass through both legs
        wcompos(q) = wlcompos(q)+wrcompos(q);
        wcomneg(q) = wlcomneg(q)+wrcomneg(q);
        wnetcom(q) = wcompos(q)+wcomneg(q);

        wcomposRate(q) = wcompos(q)/tStride(q);
        wcomnegRate(q) = wcomneg(q)/tStride(q);
        wnetcomRate(q) = wnetcom(q)/tStride(q);
        %% work and work rate: performed on the belts by the legs
        %work performed on the left belt by the left leg.
        wltreadpos(q) = trapz(pltreadstride(pltreadstride>0))*(1/Fs);
        wltreadneg(q) = trapz(pltreadstride(pltreadstride<0))*(1/Fs);

        %work performed on the right belt by the right leg.
        wrtreadpos(q) = trapz(prtreadstride(prtreadstride>0))*(1/Fs);
        wrtreadneg(q) = trapz(prtreadstride(prtreadstride<0))*(1/Fs);

        %work rate performed by the legs on the respective belts
        wltreadposRate(q) = wltreadpos(q)/tStride(q);
        wltreadnegRate(q) = wltreadneg(q)/tStride(q);
        wrtreadposRate(q) = wrtreadpos(q)/tStride(q);
        wrtreadnegRate(q) = wrtreadneg(q)/tStride(q);

        %total work performed on the belts by the legs
        wtreadpos(q) = wltreadpos(q)+wrtreadpos(q);
        wtreadneg(q) = wltreadneg(q)+wrtreadneg(q);
        wnettread(q) = wtreadpos(q)+wtreadneg(q);

        wtreadposRate(q) = wtreadpos(q)/tStride(q);
        wtreadnegRate(q) = wtreadneg(q)/tStride(q);
        wnettreadRate(q) = wnettread(q)/tStride(q);
        %% total work and work rate: performed by the legs
        %total work performed by the left leg
        wlpos(q) = trapz(plstride(plstride>0))*(1/Fs);
        wlneg(q) = trapz(plstride(plstride<0))*(1/Fs);

        %total work performed by the right leg
        wrpos(q) = trapz(prstride(prstride>0))*(1/Fs);
        wrneg(q) = trapz(prstride(prstride<0))*(1/Fs);

        %total positive work performed by both legs
        wtotpos(q) = wlpos(q)+wrpos(q);
        wtotneg(q) = wlneg(q)+wrneg(q);
        wtotposRate(q) = wtotpos(q)/tStride(q);
        wtotnegRate(q) = wtotneg(q)/tStride(q);

        %net work performed by both legs
        wnet(q) = wtotpos(q) + wtotneg(q);
        wnetRate(q) = wnet(q)/tStride(q);

        %total work rate by individual legs
        wlposRate(q) = wlpos(q)/tStride(q);
        wlnegRate(q) = wlneg(q)/tStride(q);
        wrposRate(q) = wrpos(q)/tStride(q);
        wrnegRate(q) = wrneg(q)/tStride(q);
    end

%% average work and work rate: done across all strides.
avgwork.net = mean(wnet);
avgwork.totpos = mean(wtotpos);
avgwork.totneg = mean(wtotneg);
avgwork.lpos = mean(wlpos);
avgwork.lneg = mean(wlneg);
avgwork.rpos = mean(wrpos);
avgwork.rneg = mean(wrneg);

avgwork.nettread = mean(wnettread);
avgwork.treadpos = mean(wtreadpos);
avgwork.treadneg = mean(wtreadneg);
avgwork.ltreadpos = mean(wltreadpos);
avgwork.ltreadneg = mean(wltreadneg);
avgwork.rtreadpos = mean(wrtreadpos);
avgwork.rtreadneg = mean(wrtreadneg);

avgwork.netcom = mean(wnetcom);
avgwork.compos = mean(wcompos);
avgwork.comneg = mean(wcomneg);
avgwork.lcompos = mean(wlcompos);
avgwork.lcomneg = mean(wlcomneg);
avgwork.rcompos = mean(wrcompos);
avgwork.rcomneg = mean(wrcomneg);

avgworkRate.net = mean(wnetRate);
avgworkRate.totpos = mean(wtotposRate);
avgworkRate.totneg = mean(wtotnegRate);
avgworkRate.lpos = mean(wlposRate);
avgworkRate.lneg = mean(wlnegRate);
avgworkRate.rpos = mean(wrposRate);
avgworkRate.rneg = mean(wrnegRate);

avgworkRate.nettread = mean(wnettreadRate);
avgworkRate.treadpos = mean(wtreadposRate);
avgworkRate.treadneg = mean(wtreadnegRate);
avgworkRate.ltreadpos = mean(wltreadposRate);
avgworkRate.ltreadneg = mean(wltreadnegRate);
avgworkRate.rtreadpos = mean(wrtreadposRate);
avgworkRate.rtreadneg = mean(wrtreadnegRate);

avgworkRate.netcom = mean(wnetcomRate);
avgworkRate.compos = mean(wcomposRate);
avgworkRate.comneg = mean(wcomnegRate);
avgworkRate.lcompos = mean(wlcomposRate);
avgworkRate.lcomneg = mean(wlcomnegRate);
avgworkRate.rcompos = mean(wrcomposRate);
avgworkRate.rcomneg = mean(wrcomnegRate);

%% average work rate: done across only the last 100 strides of that trial i.e. steady state
avg100workRate.net = mean(wnetRate(end-100:end));
avg100workRate.totpos = mean(wtotposRate(end-100:end));
avg100workRate.totneg = mean(wtotnegRate(end-100:end));
avg100workRate.lpos = mean(wlposRate(end-100:end));
avg100workRate.lneg = mean(wlnegRate(end-100:end));
avg100workRate.rpos = mean(wrposRate(end-100:end));
avg100workRate.rneg = mean(wrnegRate(end-100:end));

avg100workRate.nettread = mean(wnettreadRate(end-100:end));
avg100workRate.treadpos = mean(wtreadposRate(end-100:end));
avg100workRate.treadneg = mean(wtreadnegRate(end-100:end));
avg100workRate.ltreadpos = mean(wltreadposRate(end-100:end));
avg100workRate.ltreadneg = mean(wltreadnegRate(end-100:end));
avg100workRate.rtreadpos = mean(wrtreadposRate(end-100:end));
avg100workRate.rtreadneg = mean(wrtreadnegRate(end-100:end));

avg100workRate.netcom = mean(wnetcomRate(end-100:end));
avg100workRate.compos = mean(wcomposRate(end-100:end));
avg100workRate.comneg = mean(wcomnegRate(end-100:end));
avg100workRate.lcompos = mean(wlcomposRate(end-100:end));
avg100workRate.lcomneg = mean(wlcomnegRate(end-100:end));
avg100workRate.rcompos = mean(wrcomposRate(end-100:end));
avg100workRate.rcomneg = mean(wrcomnegRate(end-100:end));

%Save the SLA data also in a struct for easier retrieval
step_results.SLA = SLA;
step_results.meanSLA = mean(SLA,'omitnan');
step_results.steady_state_SLA = mean(SLA(end-100:end),'omitnan');
step_results.SL_fast = SL_fast;
step_results.SL_slow = SL_slow;
step_results.t_HS_fast = t_HS_fast;
step_results.t_HS_slow = t_HS_slow;