%This is an alternative version of the real_time reading code, but
%calculating scores using filtered data (so, every length-related
%quantities are computed after filtering, meaning there is some associated
%delays)


%pause(5) %For testing on myself

%%%%%%%%%%%%%%Settings that change depending on experiment%%%%%%%%%%%%%%%%%
belt_speed_ratio_init = 3;
learning_rate = 0.5; %Learning rate as used in game theory 
fast_belt = 1; %1 for left belt; -1 for right belt
error_max = 30; %Max amount of errors we allow before disconnecting. For now, pratically ignore all errors and go ahead

time = 360; % Total time of experiment, in seconds

speed_RT_control = 0; %Whether we use TCP/IP to change treadmill speed in real time
step_score_tracking = 1; %Whether we check the step scores (for guided exploration)
guide_foot_onoff = 0; %Whether we use background color of APP to guide the user's foot ON/OFF

%For the following 2, don't set them on at the same time
SLA_RT_plot = 0; %Whether we plot SLA in real time
Game_RT_plot = 0; %Whether we plot the game (SLA VS belt split ratio) in real time

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Define variables
fps = 100;
force_per_frame = 10;
num_frames = fps*time;
num_forces = num_frames*force_per_frame;
ip = '127.0.0.1:22222';
%ip = '192.168.254.1:22222'; #If using AMP lab computer for hosting QTM. Not working as intended as of now.

% marker_pos = zeros(num_frames,2); %To store the positions of the markers
% marker_pos_filtered = zeros(num_frames,2); %To store the positions of the markers filtered with a 10HZ lowpass butterworth filter
marker_pos = nan(num_frames,2); %To store the positions of the markers
marker_pos_filtered = nan(num_frames,2); %To store the positions of the markers filtered with a 10HZ lowpass butterworth filter

Fz = zeros(num_frames,2); 
frame_elapsed_count = zeros(num_frames,1);
step_count = 0;
step_count_slow = 0; 
step_count_fast = 0;
SL_fast = nan(time*3,1); %Assume we won't have more than 3 steps per second
SL_slow = nan(time*3,1);
fast_step_flag = 0;
slow_step_flag = 0;
t_on_belt_fast = nan(time*3,1);
t_on_belt_slow = nan(time*3,1);
t_fast = 0;%Initialize the times 
t_slow = 0;
V_L = nan(time+1,1); %Speed of belts; we aren't changing the speeds faster than 1 time per second
V_R = nan(time+1,1);
SLA = nan(time*3,1);
SLA_average = nan(time+1,1); %To store the SLA average over the past few steps for adjusting belt speed
SLA_current = 0;
Fz_thres = 30; %Threshold for registering a step as foot strike. For now setting this as a static variable. 
foot_onoff_stage = 0;

%Construct a 10HZ lowpass filter to filter the marker data in real-time
[butter_b,butter_a] = butter(3,10/(100/2));
frame_since_last_filter = 0; %We filter every fps/10Hz frames 
last_filter_label = 0; %The frame label of last time we filtered the signal

%Treadmill related settings
belt_speed_ratio = nan(time*3,1); %The speed ratio of Left belt over Right belt. This varies.
belt_speed_total = 2; %Sum of the belt speeds. This DOESNT change. 
belt_upper_bound = 1.5; %Max speed for a belt
belt_lower_bound = 0.5; %Min speed for a belt

%%%%%Remote connection to Bertec Treadmill control panel%%%%%%%%%%%
if speed_RT_control >0
    % Open the connection (do it only once at start of the control session)
    remote = tcpip('localhost', 4000);
    fclose(remote); %In case TCP/IP hasn't properly closed last time
    fopen(remote);
    tm_set(remote, [0.5,0.5], [0.25,0.25]);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%QCM('connect', ip,'force'); % Connects to QTM and keeps the connection alive.
QCM('connect', ip,'force 3DNoLabels'); % Connects to QTM and keeps the connection alive.

%%%%%%Create a real-time plot for SLA%%%%%%
if SLA_RT_plot >0 | Game_RT_plot >0
    game_plot_figure = figure;
    h = animatedline('Color','red');
    h2 = animatedline('Color','blue');
    xlabel('Steps')
    ylabel('Step length asymmetry')
    title('Step length asymmetry')
    yline(0);
    ylim([-1,4])
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%Call the GUI to display step scores%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if step_score_tracking >0

    %%%Setting the constants%%%
    target_SLA = 0.0; %The target SLA for this experiment, if we are guiding exploration
    score_threshold = 50; %The max percentage error (score) we show for a given step; beyond this, we don't show the step
    %%%Parameters to be calibrated%%%
    StrideLength = 959; %The stride length of subject at 1 m/s tied belt (left+right leg step length) in mm
    base_SLA = -0.0309; %The baseline SLA subject walked at initial tied-belt

    target_SLA = target_SLA + base_SLA;
    %%%%These ones aren't used for now%%%%%%%%
    base_time_on_belt_fast = 0.4722; %The baseline amount of time subject spend on fast belt at initial belt split
    base_time_on_belt_slow = 0.7335; %The baseline amount of time subject spend on slow belt at initial belt split
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


    %%%%%%%%%%%%%%%%%%%%%The following parameters are computed and fixed%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %For guided exploration, speed will be fixed, and we can compute everything offline:
    target_slow_length = StrideLength*(target_SLA-1)/-2; %According to SLA definition
    target_fast_length = StrideLength - target_slow_length;
    %The slopes are fixed: they come from Sanchez 2019 (James Finley)
    slow_SLA_slope = 0.35; %In meters, time increase=slope*SLA/belt speed (see notes)
    fast_SLA_slope = -0.085;

    slow_speed_fixed = belt_speed_total/(belt_speed_ratio_init+1);
    fast_speed_fixed = slow_speed_fixed*belt_speed_ratio_init;
    target_time_on_belt_fast = base_time_on_belt_fast + fast_SLA_slope*(target_SLA-base_SLA)/fast_speed_fixed;
    target_time_on_belt_slow = base_time_on_belt_slow + slow_SLA_slope*(target_SLA-base_SLA)/slow_speed_fixed;
    %Here we use the average of foot on times as double support time
    double_support_time = (target_time_on_belt_fast+target_time_on_belt_slow)/2;
    guide_foot_onoff_initialized = 0;
    last_t_stamp = 0;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %Plotting the GUI
    %This is for guiding the users to achieve a desired SLA by aiming for a desired step length on each foot
    %guide_SLA = figure('WindowState','maximized');
    ylim([0,10])
    xlim([0,10])
    xline(5,'LineWidth',10)
    fast_label = text(2.2,9.5,'Left belt','FontSize',20);
    slow_label = text(7,9.5,'Right belt','FontSize',20);
    yline(7,'-k','LineWidth',5);
    fast_score_text = text(2.2,8.2,'','FontSize',60);
    slow_score_text = text(7.2,8.2,'','FontSize',60);

    h_height_baseline = 5;
    h_fast_height = 5*target_fast_length/StrideLength*2;
    h_slow_height = 5*target_slow_length/StrideLength*2;
    h_fast_ref = rectangle('Position',[2 0.01 1 h_fast_height],'FaceColor',[0,0.6,0],'EdgeColor',[0,0.6,0]);
    h_slow_ref = rectangle('Position',[7 0.01 1 h_slow_height],'FaceColor',[0.5843,0.8157,0.9882],'EdgeColor',[0.5843,0.8157,0.9882]);
    h_fast_ref.Visible ='on';
    h_slow_ref.Visible ='on';
    
    fast_score_dot = line(2.5,2,'Color','k','Marker','.','MarkerSize',50);
    slow_score_dot = line(7.5,2,'Color','k','Marker','.','MarkerSize',50);

    %Create a pair of dots to display the previous step location
    fast_prev_dot = line(2.5,200,'Color',[.8,.8,.8],'Marker','.','MarkerSize',50);
    slow_prev_dot = line(7.5,200,'Color',[.8,.8,.8],'Marker','.','MarkerSize',50);
    marker_flipped = -1;
    drawnow

    step_scores = nan(time*2,1);
    
    %for debugging purpose
    marker_flipped_total = 0;
    dropped_frame_count = 0;
else
    %If we don't use GUI, make sure we disable foot ON/OFF guidance
    guide_foot_onoff = 0;
    guide_foot_onoff_initialized = 0;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

i = -1;
try
    [dataRT, the3DNoLabels] = QCM;
    [Fz_frame,marker_x_frame,marker_y_frame,frames,label] = get_frame_marker(dataRT,the3DNoLabels,Fz_thres); 
    frame_init = floor(label/force_per_frame); %Convert label to frames
    i = frame_init; %The first frame we actually captured
    if i> num_frames
        %Sometimes I got this issue, again not sure why..?
        i = -1;
    end
catch
    warning('Error reading initial frame, trying this again in the loop')
    i = -1;
end

step_flag = 0; %Here we define 1 == fast foot strike, -1 == slow foot strike
step_prev = 1; %This is arbituarily designed, we start counting strides from fast (left) belt
error_count = 0; %Track how many exceptions we run into
step_score_count = 1; %The amount of times we updated step scores

%Initialize the speed adjustment policies for machine. Here, we initialize
%the first two adjustments to give machine an initial policy gradient
speed_adjust_count = 3; 
belt_speed_ratio(1) = belt_speed_ratio_init;
belt_speed_ratio(2) = belt_speed_ratio_init;

marker_frame_buffer = [0,0];
while i <= num_frames 
    disp(['Frame ', num2str(i-frame_init)]); %This shows the actual amount of frames we captured
    t_frame_start = datetime; 
    try
        [dataRT, the3DNoLabels] = QCM;
        
        [Fz_frame,marker_x_frame,marker_y_frame,frames,label] = get_frame_marker(dataRT,the3DNoLabels,Fz_thres); 
        % [Fz_frame,marker_x_frame,marker_y_frame,frames,label] = get_frame_marker_4_markers(dataRT,the3DNoLabels,Fz_thres); 

        % disp(dataRT);
        % disp(the3DNoLabels);
        label = floor(label/force_per_frame);
        if i<0 || label <frame_init 
            %I.e. we failed to read initial frame
            %Not sure what causes the 2nd case, but I have this happen a few times..?
            frame_init = 0;
            label = label - frame_init;
            i = label;
            continue;
        end

        if label <= 0
            continue;
        end

        if i == 0
            i = label;
            continue;
        end

        %label = label - frame_init;

        frame_elapsed = label - i;
        if (i>frame_init && frame_elapsed <= 0 && frame_elaspsed_count(i-1) <=0) 
            %That means we have hit the end
            disp('Max time reached, ending experiment, the last frame captured is: ')
            disp(label);
            break;
        end

        %Drop any weird looking data points! This *significantly* improves
        %marker tracking performance
        if marker_x_frame(1) == 0 || marker_x_frame(2) == 0
            dropped_frame_count = dropped_frame_count + 1;
            continue;
        end
        if isnan(marker_x_frame(1)) || isnan(marker_x_frame(2))
            dropped_frame_count = dropped_frame_count + 1;
            continue;
        end

        %Check if the markers have been flipped
        if marker_y_frame(1) > marker_y_frame(2)
            marker_temp = marker_x_frame(2);
            marker_x_frame(2) = marker_x_frame(1);
            marker_x_frame(1) = marker_temp;
            marker_flipped_total = marker_flipped_total +1;
        end

        Fz(i,:) = Fz_frame;
        marker_pos(i,:) = marker_x_frame;
        frame_elapsed_count(i) = frame_elapsed;
        if frame_elapsed >1 %If we do get more than 1 frame, assume all the frames equal to the average value we computed
            if frame_elapsed >1500
                %In this case it would be more than 15 seconds of data...
                %might be a fluke,ignore the data and move on
                continue;
            end
            for j = i:i+frame_elapsed-1
                if j>num_frames + frame_init %Don't extrapolate to beyond end point
                    disp('Max time for computation reached,ending experiment, the last frame captured is: ')
                    disp(j);
                    break;
                end
                Fz(j,:) = Fz_frame;
                marker_pos(j,:) = marker_x_frame;
            end
        end
    catch
        warning('Error reading QTM package, trying again');
        error_count = error_count + 1;
        if error_count <= error_max
            continue;
        else
            disp('Reached maximum error count due to QTM reading');
            break;
        end
    end
    %%%%%%Detect heel strike%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    step_flag = 0; 
    %The following section depends on which belt is set as "fast"
    if i <3
        i = i+1;
        continue; %Don't do step computation at 1st nor 2nd frame
    end
    try
        if (isnan(Fz(i-1,1))) && (~isnan(Fz(i,1))) && (isnan(Fz(i-2,1)))
            temp = marker_pos(i,1) - marker_pos(i,2);
            
            if (temp>0 && step_prev == 1) %Somtimes GRF threshold could be breached and we get a fake step, temp>0 avoids it
                disp('Slow step registered')
                step_count_slow = step_count_slow+1;
                slow_step_flag = 1;

                %SL_slow(step_count_slow) = temp;
                %The following line is to match the step lengths with the real-time display (i.e. using filtered data instead of non-filtered)
                SL_slow(step_count_slow) = slow_score_dot.YData/h_slow_height*target_slow_length;
                
                step_flag = -1;
                step_prev = step_flag;  
                if t_slow>0 %If >0, then we had a tic before and won't have error
                    t_on_belt_fast(step_count_slow) = toc(t_slow);
                end
                t_fast = tic; %start the timer for fast belt step, because we track time on belt between steps
                %%%%%%%%%%%%Update the slow step scores%%%%%%%%%%%%%%%%%%%%
                if step_score_tracking>0 && step_count > 2
                    %slow_score = 1*(target_slow_length - SL_slow(step_count_slow))/target_slow_length *100;
                    slow_score = 100 - abs(1-(SL_slow(step_count_slow)/target_slow_length)) *200;
                    slow_score = round(slow_score/10);

                    %fast_score_text.Visible = 'off';
                    slow_score_text.Visible = 'on';
                    slow_score_dot.Visible = 'off';
                    slow_prev_dot.YData = slow_score_dot.YData;
                    slow_score_text.String = num2str(round(slow_score));

                    if abs(slow_score) <= 10 && abs(slow_score)>=8
                        slow_score_text.Color = 'g';
                    %elseif abs(slow_score)> score_threshold
                    elseif abs(slow_score)<2 || slow_score < 0
                         slow_score_text.Visible = 'off';
                    else
                        slow_score_text.Color = 'r';
                    end

                    
                    fast_score_dot.Visible = 'on';

                    %slow_score_pos = 7.5-2.5*slow_score/score_threshold;
                    %slow_score_dot = line(7.5,slow_score_pos,'Color',slow_score_color,'Marker','.','MarkerSize',80);
                    step_scores(step_score_count,1) = slow_score;
                    step_score_count = step_score_count +1;
                    drawnow
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            end
        end
        if (isnan(Fz(i-1,2))) && (~isnan(Fz(i,2))) && (isnan(Fz(i-2,2))) 
            temp = marker_pos(i,2) - marker_pos(i,1);
            if (temp>0 && step_prev == -1) %Somtimes GRF threshold could be breached and we get a fake step, temp>0 avoids it
                disp('Fast step registered')
                step_count_fast = step_count_fast+1;
                fast_step_flag = 1;

                %SL_fast(step_count_fast) = temp;
                %The following line is to match the step lengths with the real-time display (i.e. using filtered data instead of non-filtered)
                SL_fast(step_count_fast) = fast_score_dot.YData/h_fast_height*target_fast_length;

                step_flag = 1;
                step_prev = step_flag;
                if t_fast>0
                    t_on_belt_slow(step_count_fast) = toc(t_fast);
                end
                t_slow = tic; %start the timer for fast belt step, because we track time on belt between steps
                %%%%%%%%%%%%Update the fast step scores%%%%%%%%%%%%%%%%%%%
                if step_score_tracking >0 && step_count > 2
                    %fast_score = 1*(target_fast_length - SL_fast(step_count_fast))/target_fast_length *100;
                    fast_score = 100 - abs(1-(SL_fast(step_count_fast)/target_fast_length)) *200;
                    fast_score = round(fast_score/10);

                    %slow_score_text.Visible = 'off';
                    fast_score_text.Visible = 'on';
                    fast_score_dot.Visible = 'off';
                    fast_prev_dot.YData = fast_score_dot.YData;
                    fast_score_text.String = num2str(round(fast_score));

                    if abs(fast_score)>=8 && abs(fast_score)<=10
                        fast_score_text.Color = 'g';
                    %elseif abs(fast_score)> score_threshold
                    elseif abs(fast_score)< 2 || fast_score < 0
                        fast_score_text.Visible = 'off';
                    else
                        fast_score_text.Color = 'r';
                    end    
                    
                    slow_score_dot.Visible = 'on';

                    step_scores(step_score_count,2) = fast_score;
                    step_score_count = step_score_count +1;
                    drawnow
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
            end
        end
    catch
        warning('Error calculating SLA, skipping this point');
        error_count = error_count + 1;
        if error_count <= error_max
            continue;
        else
            disp('Reached maximum error count due to SLA error');
            break;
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
        end
        fast_step_flag = 0;
        slow_step_flag = 0;
    end

    i = i + frame_elapsed;

    %%%%%%%%%%%%Update SLA plot%%%%%%%%%%%%%%%%%%%%
    if SLA_RT_plot >0
        addpoints(h,step_count-1,SLA_current);
        drawnow
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%%%%%%%%%%%%%%%%Set treadmill speed%%%%%%%%%%%%%%%%%%
    if rem(i,300) < frame_elapsed && step_count > 3  %Update the speed every 3 seconds
        SLA_range = SLA(step_count-2:step_count);
        SLA_average(speed_adjust_count) = mean(SLA_range(abs(SLA_range)<0.5)); %Average SLA of past 3 steps

        %Update the machine action (belt split ratio). Here, "current"
        %refers to the split ratio before update

        belt_speed_ratio_prev = belt_speed_ratio(speed_adjust_count-1);

        belt_speed_ratio_current = belt_speed_ratio(speed_adjust_count-1);
        belt_speed_ratio(speed_adjust_count) = compute_split_ratio(belt_speed_ratio_prev,belt_speed_ratio_current,SLA_average(speed_adjust_count),learning_rate,fast_belt);

        %Compute the speed based on this split ratio
        temp_speed = belt_speed_total/(belt_speed_ratio(speed_adjust_count)+1);
        
        %Update the treadmill speed depending on which one is fast
        if fast_belt >0
            V_R(speed_adjust_count) = temp_speed*belt_speed_ratio(speed_adjust_count);
            V_L(speed_adjust_count) = temp_speed;
        else
            V_L(speed_adjust_count) = temp_speed*belt_speed_ratio(speed_adjust_count);
            V_R(speed_adjust_count) = temp_speed;
        end

        %Send the commands via serial
        if speed_RT_control >0
            tm_set(remote, [V_L(speed_adjust_count),V_R(speed_adjust_count)], [0.25,0.25]); %Left = fast
        end

        %%%%%Plot the SLA average VS belt split r(atio%%%%%%%%%%%%%%%%%%%%%%%
        if Game_RT_plot >0
            addpoints(h,speed_adjust_count-2,SLA_current);
            addpoints(h2,speed_adjust_count-2,belt_speed_ratio(speed_adjust_count));
            drawnow
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        speed_adjust_count = speed_adjust_count +1;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
 %%%%%%%%%%%Filter the signal%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if rem(i,1) < frame_elapsed && i>20 + frame_elapsed %Filter the signal every 5 frames (50ms) 
        % (But we filter the past 20 frames to ensure overlapping between filtered data)
        if i-1 <= num_frames
            labels_to_filter = i-20-frame_elapsed:i-1;
        else
            continue;
        end
        for j = 1:2
            signal_to_filter = marker_pos(labels_to_filter,j);
            try 
                %The filtering is doing something funky sometimes...Trying not to filter
                filtered_signal = filtfilt(butter_b,butter_a,transpose(signal_to_filter));
                %filtered_signal = transpose(signal_to_filter);
            catch
                filtered_signal = transpose(signal_to_filter);
            end
            if marker_flipped == -1
                marker_pos_filtered(labels_to_filter,j) = transpose(filtered_signal);
            else
                if j == 1
                    marker_pos_filtered(labels_to_filter,2) = transpose(filtered_signal);
                else
                    marker_pos_filtered(labels_to_filter,1) = transpose(filtered_signal);
                end
            end
        end

        %If we need to retrieve (e.g. display) filtered data, it has to be
        %here, e.g.
        %filtered_data_point = marker_pos_filtered(i-1,1);
   
        % if marker_flipped == 1
        %     fast_currentPos = marker_pos_filtered(i-1,2) - marker_pos_filtered(i-1,1);
        %     slow_currentPos = marker_pos_filtered(i-1,1) - marker_pos_filtered(i-1,2);
        % else
        %     fast_currentPos = marker_pos_filtered(i-1,1) - marker_pos_filtered(i-1,2);
        %     slow_currentPos = marker_pos_filtered(i-1,2) - marker_pos_filtered(i-1,1);
        % end

        fast_currentPos = marker_pos_filtered(i-1,2) - marker_pos_filtered(i-1,1);
        slow_currentPos = marker_pos_filtered(i-1,1) - marker_pos_filtered(i-1,2);

        fast_currentPos_score = fast_currentPos/target_fast_length;
        fast_score_pos = fast_currentPos_score*h_fast_height;
        fast_score_dot.YData = fast_score_pos;

        slow_currentPos_score = slow_currentPos/target_slow_length;
        slow_score_pos = slow_currentPos_score*h_slow_height;
        slow_score_dot.YData = slow_score_pos;
        drawnow
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end
QCM('disconnect');
SL_fast = SL_fast(~isnan(SL_fast));
SL_slow = SL_slow(~isnan(SL_slow));
SLA = SLA(~isnan(SLA));
SLA = SLA(abs(SLA)<0.5);
V_L = V_L(~isnan(V_L));
V_R = V_R(~isnan(V_R));
t_on_belt_fast = t_on_belt_fast(~isnan(t_on_belt_fast));
t_on_belt_slow = t_on_belt_slow(~isnan(t_on_belt_slow));
SLA_average = SLA_average(~isnan(SLA_average));
% if step_score_tracking >0
%     step_scores = step_scores(~isnan(step_scores));
% end

%Remove the first belt speed ratio points (manually added) to match the dimensions with
%SLA_average
belt_speed_ratio(1:2) = nan;
belt_speed_ratio = belt_speed_ratio(~isnan(belt_speed_ratio));

if speed_RT_control >0
    tm_set(remote, [0,0], [0.25,0.25]);
    fclose(remote);
end

%%%%%%Plotting%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
len_marker_pos = size(marker_pos_filtered);

x= linspace(0,time,len_marker_pos(1));
figure
hold on 
plot(x,transpose(marker_pos_filtered(:,1)))
plot(x,transpose(marker_pos_filtered(:,2)))
hold off
legend('COP of right belt','COP of left belt')
xlabel('Time(s)')
ylabel('Y-distance from force plate center (mm)')
title('COP on each belt')

% figure(3)
% plot(SLA)
% xlabel('Steps')
% ylabel('Step length asymmetry')
% title('Step length asymmetry')