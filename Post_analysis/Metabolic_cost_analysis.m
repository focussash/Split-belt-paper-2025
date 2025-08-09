%Run this AFTER running SLA_analysis - this code needs the steady-state
%value from the previous analysis

%subject = 3; %To ensure that we don't mix data from subjects, this should
%directly be inherited from SLA_analysis

%Load subject data
Subject_data 

subject_mass = subject_mass_all(subject);
conditions = conditions_all(subject);
conditions = conditions{1};
leg_length = leg_length_all(subject);
cond_numeric_target = cond_numeric_target_all(subject,:);
data_dir = data_dir_all{subject};
metabolic_data_dir = [root_folder,data_dir,'\',data_dir,' Experiment ',num2str(subject),' COSMED'];

cond_numeric_real = SLA_steady_state;
cond_numeric_real(1:2) = nan;
cond_numeric_real(10:11) = nan;

trial_length = 6; %In minutes

rest_time = 5; %In minutes
SS_length = 3; %It takes 3 minutes for metabolic cost to reach steady-state
c1 = 16.58;%BROCKWAY 1987 equation
c2 = 4.51;

bxb_metabolic_all = nan(length(conditions)+1,trial_length*60/2+1); %Since COSMED gives a measurement every ~2 seconds there shouldn't be more than this many measurements
ss_metabolic_all = nan(length(conditions)+1,1);


files = dir(fullfile(metabolic_data_dir,'*.xlsx'));
% Initialize the data struct
D = struct();

for i = 1:length(files)
%for i = 9:9
   current_file = fullfile(metabolic_data_dir, files(i).name);

   %Get the raw data
   raw_data = readcell(current_file);

   %Extract time stamps and reformat
   time_raw = cell2mat(raw_data(4:end,10));
   time_raw = datetime(time_raw,'ConvertFrom','excel', 'Format','mm:ss');

   %Fetch the end time of trial
   end_idx_ss = 1;
   end_time_ss = time_raw(end_idx_ss);
   %Find the closest point to trial length, in minutes
   while hour(end_time_ss)*3600+ minute(end_time_ss)*60 + second(end_time_ss) < trial_length*60 && end_idx_ss < length(time_raw)
       end_idx_ss = end_idx_ss+1; 
       end_time_ss = time_raw(end_idx_ss);  
   end

   %Back track the last 3 minutes for steady-state
   start_idx_ss = end_idx_ss;
   start_time_ss = time_raw(start_idx_ss); 
   while hour(start_time_ss)*3600+ minute(start_time_ss)*60 + second(start_time_ss) + SS_length*60 > hour(end_time_ss)*3600+ minute(end_time_ss)*60 + second(end_time_ss)
       start_idx_ss = start_idx_ss - 1;
       start_time_ss = time_raw(start_idx_ss);
   end

   %Extract VO2 and VCO2
   VO2 = cell2mat(raw_data(4:end,15));
   VCO2 = cell2mat(raw_data(4:end,16));

   %Compute instantaneous metabolic costs
   bxb_metabolic = (VO2(1:end_idx_ss).*c1 + VCO2(1:end_idx_ss).*c2)./60.0; %BROCKWAY 1987 equation
   bxb_metabolic_all(i,1:length(bxb_metabolic)) = bxb_metabolic;

   %Compute steady-state metabolic costs
   VO2_ss = mean(VO2(start_idx_ss:end_idx_ss));
   VCO2_ss = mean(VCO2(start_idx_ss:end_idx_ss));
   ss_metabolic = (VO2_ss*c1 + VCO2_ss*c2)./60.0; %BROCKWAY 1987 equation
   ss_metabolic_all(i) = ss_metabolic;

   %disp(mean(VO2(start_idx_ss:end_idx_ss)))

   disp(current_file)
   disp(start_time_ss)
   disp(end_time_ss)
end

%Normalize to subject mass and subtract baseline metabolic cost
baseline_ss_metabolic = ss_metabolic_all(1);
bxb_metabolic_all(2:end,:) = (bxb_metabolic_all(2:end,:) - baseline_ss_metabolic)./subject_mass;
ss_metabolic_all(2:end) = (ss_metabolic_all(2:end) - baseline_ss_metabolic)./subject_mass;

%Plot
figure
bar(conditions,ss_metabolic_all(2:end))
ylabel('Net Metabolic Cost (W/kg)')
title('Steady-State Metabolic Cost')

figure
%scatter(cond_numeric,ss_metabolic_all(2:end),'filled');
hold on 
bar(cond_numeric_target,ss_metabolic_all(2:end),'BarWidth',0.2);
%bar(cond_numeric_real,ss_metabolic_all(2:end),'BarWidth',0.9);
ylabel('Net Metabolic Cost (W/kg)')
xlabel('Prescribed SLA')
title('Steady-State Metabolic Cost by prescribed SLA')

figure
bar(cond_numeric_real,ss_metabolic_all(2:end));
ylabel('Net Metabolic Cost (W/kg)')
xlabel('Real steady-state SLA')
title('Steady-State Metabolic Cost by real steady-state SLA, with GUI')

figure
hold on
scatters = [];
for i = 1:length(conditions)
    current_data = bxb_metabolic_all(i+1,:);
    t_temp_start = (i-1)*(rest_time+trial_length) + 1;
    t_temp_end = t_temp_start + trial_length; %In minutes
    t_temp_plot = linspace(t_temp_start,t_temp_end,length(current_data)); 
    scatters(end+1) = scatter(t_temp_plot, current_data,'filled');
end
legend(scatters,conditions)
ylabel('Net Metabolic Cost (W/kg)')
xlabel('Time (min)')
hold off

