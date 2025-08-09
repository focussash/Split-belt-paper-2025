function [SLA,STA,SL_fast,SL_slow,ST_fast,ST_slow,t_HS_fast,t_HS_slow,t_toeoff_fast,t_toeoff_slow,Fx,Fy,Fz,step_scores] = Post_recording_analysis_func(raw_data)
%This is the function for analyzing recorded QTM data - essentially does
%the same as my RT codes but doesn't plot the GUI and doesn't have to worry
%about missing frames, runs 100X faster

%This function is supposed to output as much useful info as we need, and further analysis code can utilize these info


data_file = raw_data;


%%%%%%%%%%%%%%Settings that change depending on experiment%%%%%%%%%%%%%%%%%
fast_belt = 1; %1 for left belt; -1 for right belt

time = 360; % Total time of experiment, in seconds

step_score_tracking = 1; %Whether we check the step scores (for guided exploration)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Define variables
fps = 100;
force_per_frame = 10;
num_frames = fps*time;


marker_pos = nan(num_frames,2); %To store the positions of the markers. For the post analysis we will filter all marker data

Fx = zeros(num_frames,2); 
Fy = zeros(num_frames,2); 
Fz = zeros(num_frames,2); 

frame_elapsed_count = zeros(num_frames,1);
step_count = 0;
step_count_slow = 0; 
step_count_fast = 0;
toeoff_count_slow = 0;
toeoff_count_fast = 0;
fast_step_flag = 0;
slow_step_flag = 0;
SL_fast = nan(time*3,1); %Assume we won't have more than 3 steps per second
SL_slow = nan(time*3,1);
%Heel strike times
t_HS_fast = nan(time*3,1);
t_HS_slow = nan(time*3,1);
%Toe-off times
t_toeoff_fast = nan(time*3,1);
t_toeoff_slow = nan(time*3,1);
step_tracking_started = 0;
%Step times (lengths)
ST_fast = nan(time*3,1);
ST_slow = nan(time*3,1);

t_fast = 0;%Initialize the times 
t_slow = 0;

SLA = nan(time*3,1);
STA = nan(time*3,1); %Also track step time asymmetry

Fz_thres = 30; %Threshold for registering a step as foot strike. For now setting this as a static variable. 

%Construct a 10HZ lowpass filter to filter the marker data 
[butter_b,butter_a] = butter(4,10/(fps/2));

%Construct a 20HZ lowpass filter to filter the force plate data; force data comes in 10 samples/frame
[butter_b_force,butter_a_force] = butter(4,20/(fps*10/2)); 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%Call the GUI to display step scores%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%Setting the constants%%%
    target_SLA = 0.15; %The target SLA for this experiment, if we are guiding exploration
    %%%Parameters to be calibrated%%%
    StrideLength = 1082; %The stride length of subject at 1 m/s tied belt (left+right leg step length) in mm
    base_SLA = 0.0107; %The baseline SLA subject walked at initial tied-belt

    target_SLA = target_SLA + base_SLA;


    %%%%%%%%%%%%%%%%%%%%%The following parameters are computed and fixed%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %For guided exploration, speed will be fixed, and we can compute everything offline:
    target_slow_length = StrideLength*(target_SLA-1)/-2; %According to SLA definition
    target_fast_length = StrideLength - target_slow_length;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    marker_flipped = -1;

    step_scores = nan(time*2,1);
    
    %for debugging purpose
    marker_flipped_total = 0;
    dropped_frame_count = 0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

i = -1;

step_flag = 0; %Here we define 1 == fast foot strike, -1 == slow foot strike
step_prev = -1; %We start counting strides from fast (left) belt, so the initial "previous" state will be as if we had a slow step
error_count = 0; %Track how many exceptions we run into
step_score_count = 1; %The amount of times we updated step scores


marker_frame_buffer = [0,0];
R_forces = data_file.Force(5).Force;
L_forces = data_file.Force(6).Force;
x_pos = squeeze(data_file.Trajectories.Unidentified.Data(:,1,:));
y_pos = squeeze(data_file.Trajectories.Unidentified.Data(:,2,:));
x_pos_size = size(x_pos);
x_pos_temp = nan(2,x_pos_size(2));
x_pos_filtered = nan(2,x_pos_size(2));


%Reorganize the marker orders to deal with any marker flipping
for i = 1:x_pos_size(2)
    marker_1_idx = nan;
    marker_2_idx = nan;
    y_temp = y_pos(:,i);
    for j = 1:x_pos_size(1)
        if ~isnan(y_temp(j)) && isnan(marker_1_idx)
            marker_1_idx = j;
        end
        if ~isnan(y_temp(j)) && j>marker_1_idx && isnan(marker_2_idx)
            marker_2_idx = j;
        end
    end
    if isnan(marker_1_idx) || isnan(marker_2_idx)
        if i > 1
            x_pos_temp(1,i) = x_pos_temp(1,i-1);
            x_pos_temp(2,i) = x_pos_temp(2,i-1);
        else
            x_pos_temp(1,i) = 0;
            x_pos_temp(2,i) = 0;
        end
        continue;
    end
    % disp(marker_1_idx)
    % disp(marker_2_idx)
    if y_temp(marker_2_idx) < y_temp(marker_1_idx)
        temp = marker_1_idx;
        marker_1_idx = marker_2_idx;
        marker_2_idx = temp;
    end

    x_pos_temp(1,i) = x_pos(marker_1_idx,i);
    x_pos_temp(2,i) = x_pos(marker_2_idx,i);
    if isnan(x_pos_temp(1,i)) || isnan(x_pos_temp(2,i))
        disp('NaN found')
    end
end

%Filter the organized marker positions
for i = 1:2
    signal_to_filter = x_pos_temp(i,:);
    x_pos_filtered(i,:) = filtfilt(butter_b,butter_a,signal_to_filter);
end

%Filter the force plate data
for i = 1:3
    temp = R_forces(i,:);
    R_forces(i,:) = filtfilt(butter_b_force,butter_a_force,temp);
    temp = L_forces(i,:);
    L_forces(i,:) = filtfilt(butter_b_force,butter_a_force,temp);
end


%Loop through the frames for analysis
for i = 1:num_frames
    %disp(['Frame ', num2str(i)]); %This shows the actual amount of frames we captured
    frame_elapsed = 1;
    label = i;

    %Process the GRFs and set swing phase GRF to zero
    
    %Note here that here, x,y and z are in forceplate coordinate system, i.e. the direction of walking is Y (instead of x in QTM). This naming convention is the same as 
    %Song and Collins 2019 and Sanchez 2019
    %This will cause some confusion with my real-time codes, which I named my variables in QTM reference frame. Luckily I don't use those data
    %for downstream analysis, so just treat those names as standalone names
    Fx_temp = [mean(R_forces(1,(i-1)*10+1:i*10)),mean(L_forces(1,(i-1)*10+1:i*10))];
    Fy_temp = [mean(R_forces(2,(i-1)*10+1:i*10)),mean(L_forces(2,(i-1)*10+1:i*10))];
    Fz_temp = [mean(R_forces(3,(i-1)*10+1:i*10)),mean(L_forces(3,(i-1)*10+1:i*10))];

    Fx_temp(Fz_temp<Fz_thres) = 0;
    Fy_temp(Fz_temp<Fz_thres) = 0;
    Fz_temp(Fz_temp<Fz_thres) = 0;

    Fx(i,:) = Fx_temp;
    Fy(i,:) = Fy_temp;
    Fz(i,:) = Fz_temp;

    marker_temp = x_pos_filtered(:,i);
    %Where marker data is stored might change if a marker is dropped.
    %However, there should only ever be two markers at any given time
    marker_temp = marker_temp(~isnan(marker_temp)); 
    if length(marker_temp) <2
        continue;
    end
    if marker_temp(1) == 0 || marker_temp(2) == 0
        dropped_frame_count = dropped_frame_count + 1;
        continue;
    end
    marker_pos(i,:) = marker_temp;

    frame_elapsed = 1;
    frame_elapsed_count(i) = frame_elapsed;

    %%%%%%Detect heel strike%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    step_flag = 0; 
    %The following section depends on which belt is set as "fast"
    if i < 3
        continue; %Don't do step computation at 1st frame
    end

    %Always start tracking steps on a FAST belt to ensure consistent measurement of toe-off events
    %EDIT NOTE: changed to starting with FAST heel strike, to be in line with Sanchez 2019

    %Fast heel strike (fast step)?
    if (~(Fz(i-1,2)>0)) && (Fz(i,2)>0) && (~(Fz(i-2,2)>0)) %Requiring 2 consecutive zero before a non zero value ensures we minimize chances to get "phantom" heel strikes
        temp = marker_pos(i,2) - marker_pos(i,1);
        if (temp>0 && step_prev == -1) %Somtimes GRF threshold could be breached and we get a fake step, temp>0 avoids it
            %disp('Fast step registered')
            step_count_fast = step_count_fast+1;

            if step_count_fast == 1
                step_tracking_started = 1;
            end

            %The following line is to match the step lengths with the real-time display (i.e. using filtered data instead of non-filtered)
            SL_fast(step_count_fast) = temp;
            t_HS_fast(step_count_fast) = i; %Register fast step frame number
            fast_step_flag = 1;

            %We only start tracking step time from the 2nd step (since we need a first slow heel strike to start counting)
            if step_count_slow >0
                ST_fast(step_count_fast) = t_HS_fast(step_count_fast) - t_HS_slow(step_count_slow); %ST_fast is from the last slow heel strike to the current fast heel strike 
                ST_fast(step_count_fast) = ST_fast(step_count_fast)/fps; %Convert from frames to seconds
            end

            step_flag = 1;
            step_prev = step_flag;
            %%%%%%%%%%%%Update the fast step scores%%%%%%%%%%%%%%%%%%%
            if step_score_tracking >0 && step_count > 2
                %fast_score = 1*(target_fast_length - SL_fast(step_count_fast))/target_fast_length *100;
                fast_score = 100 - abs(1-(SL_fast(step_count_fast)/target_fast_length)) *200;
                fast_score = round(fast_score/10);
                step_scores(step_score_count,2) = fast_score;
                step_score_count = step_score_count +1;
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
        end
    end
  
    %Slow heel strike (slow step)?
    if (~(Fz(i-1,1)>0)) && (Fz(i,1)>0) && (~(Fz(i-2,1)>0)) && (step_tracking_started>0) 
        temp = marker_pos(i,1) - marker_pos(i,2);
        if (temp>0 && step_prev == 1) %Somtimes GRF threshold could be breached and we get a fake step, temp>0 avoids it
            step_count_slow = step_count_slow+1;

            %The following line is to match the step lengths with the real-time display (i.e. using filtered data instead of non-filtered)
            SL_slow(step_count_slow) = temp;
            t_HS_slow(step_count_slow) = i; %Register slow step frame number - these are the start of strides
            slow_step_flag = 1;

            %We only start tracking step time from the 2nd step (for consistency with ST_fast) *Technically, because we always start registering fast steps, we can indeed start counting ST_slow from the 1st slow heel strike
            if step_count_fast >1
                ST_slow(step_count_slow) = t_HS_slow(step_count_slow) - t_HS_fast(step_count_fast); %ST_slow is from the last fast heel strike to the current slow heel strike 
                ST_slow(step_count_slow) = ST_slow(step_count_slow)/fps;
            end

            step_flag = -1;
            step_prev = step_flag;  
            %%%%%%%%%%%%Update the slow step scores%%%%%%%%%%%%%%%%%%%%
            if step_score_tracking>0 && step_count > 2
                %slow_score = 1*(target_slow_length - SL_slow(step_count_slow))/target_slow_length *100;
                slow_score = 100 - abs(1-(SL_slow(step_count_slow)/target_slow_length)) *200;
                slow_score = round(slow_score/10);
                step_scores(step_score_count,1) = slow_score;
                step_score_count = step_score_count +1;
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        end
    end

    %Here, we add detections of toe-off times for later computing swing distances

    %Is it fast foot toe-off?
    if (Fz(i-1,2)>0) && (~Fz(i,2)>0) && (Fz(i-2,2)>0) && (step_prev == -1) && (step_tracking_started>0)
        %In we have a toe-off event on fast belt (belt 2). Note, at this
        %point the fast foot already striked, so step_prev should be 1.

        %Make sure for each heel strike there is maximum one toe-off
        %associated. Also, we register steps from fast foot strike first.
        %Therefore, all fast toe-offs should happen after fast foot strike. 
        if toeoff_count_fast < step_count_fast 
            toeoff_count_fast = toeoff_count_fast +1;
            t_toeoff_fast(toeoff_count_fast) = i;
        end
    end

    %Is it slow foot toe-off?
    if (Fz(i-1,1)>0) && (~Fz(i,1)>0) && (Fz(i-2,1)>0) && (step_prev == 1) && (step_tracking_started>0)
        %In we have a toe-off event on slow belt (belt 1). 

        %Since we start with fast steps, all slow toe-offs should *precede* fast foot strikes - we just need to remove the first "slow foot toe off"
        if toeoff_count_slow == 0
            toeoff_count_slow = toeoff_count_slow +1; %During the first toe-off event we manually increase the counter for the condition in the next line to hold
        end
        if (toeoff_count_slow - step_count_slow) == 1
            toeoff_count_slow = toeoff_count_slow +1;
            t_toeoff_slow(toeoff_count_slow) = i;
        end


    end

    %%%%%%%%%%%%%%%%Compute step lengths and SLA%%%%%%%%%%%%%%
    if (fast_step_flag == 1) && (slow_step_flag == 1)
        step_count = step_count + 1;
        if (step_count_fast > 0 && step_count_slow > 0) %We can't compute SLA at the first step
            SLA_current = (SL_fast(step_count_fast) - SL_slow(step_count_slow)) / (SL_fast(step_count_fast) + SL_slow(step_count_slow));
            %Limit the SLA reading range
            if SLA_current > 1
                SLA_current = 1;
            end
            if SLA_current <-1
                SLA_current = -1;
            end
            
            %Since our SLA calculations hard-coded the left belt being
            %"fast belt", if we want to swap to the right belt being fast, just multiply the
            %SLA by -1
            if fast_belt >0
                SLA(step_count) = SLA_current;
            else
                SLA(step_count) = -SLA_current;
            end

            if (step_count_fast >1) && (step_count_slow >1) %We only start counting STA after the second fast AND slow step
                STA_current = (ST_fast(step_count_fast) - ST_slow(step_count_slow)) / (ST_fast(step_count_fast) + ST_slow(step_count_slow));
                if fast_belt >0 
                    STA(step_count) = STA_current;
                else
                    STA(step_count) = -STA_current;
                end
            end

        end
        fast_step_flag = 0;
        slow_step_flag = 0;
    end
end

SL_fast = SL_fast(~isnan(SL_fast));
SL_slow = SL_slow(~isnan(SL_slow));
SLA = SLA(~isnan(SLA));
%SLA = SLA(abs(SLA)<0.5); %Since we also do analysis on step lengths/times, and it's hard to set a cutoff for those, we should not set a cutoff for SLA

ST_fast = ST_fast(~isnan(ST_fast));
ST_slow = ST_slow(~isnan(ST_slow));
STA = STA(~isnan(STA));
%STA = [0;STA]; %Append a zero to the STA counts to match it with SLA dimension
t_HS_fast = t_HS_fast(~isnan(t_HS_fast));
t_HS_slow = t_HS_slow(~isnan(t_HS_slow));
t_toeoff_fast = t_toeoff_fast(~isnan(t_toeoff_fast));
t_toeoff_slow = t_toeoff_slow(~isnan(t_toeoff_slow));

%Convert frames to seconds:
t_HS_fast = t_HS_fast./fps;
t_HS_slow = t_HS_slow./fps;
t_toeoff_fast = t_toeoff_fast./fps;
t_toeoff_slow = t_toeoff_slow./fps;

return 