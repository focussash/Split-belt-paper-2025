%This is the script to take a folder of QTM-generated MAT files and extract information such as SLA, heel strike time, etc
%(and potentially other data) to save into mats, for downstream analysis
%In general, to replicate my figures/analyses in paper it suffices to just work with the generated MATs in processed data folder instead of running this. If you insist, check file paths etc.
Subject_data
addpath 'QTM_files' %Change this to where your own QTM files are stored
for folder = 1:length(data_dir_all)
    data_dir = data_dir_all{folder};
    
    raw_data_dir = ['raw_dir\raw_files']; %Placeholder - change this to the proper file path
    
    files_QTM = dir(fullfile(raw_data_dir,'*.mat'));
    for file_idx_QTM = 1:length(files_QTM)
        current_file = fullfile(raw_data_dir, files_QTM(file_idx_QTM).name);
        disp(current_file)
    
        %The data will be loaded into a struct so it takes some effort to
        %extract it
        data = load(current_file);
        fieldname = fieldnames(data);
        raw_data = data.(fieldname{1});
    
        [SLA,STA,SL_fast,SL_slow,ST_fast,ST_slow,t_HS_fast,t_HS_slow,t_toeoff_fast,t_toeoff_slow,Fx,Fy,Fz,step_scores] = Post_recording_analysis_func(raw_data);
        file_name = [root_folder,data_dir,'\SLA mats processed from QTM\',files_QTM(file_idx_QTM).name];
        clear('raw_data');
        clear('data')
        save(file_name,'SLA','STA','SL_fast','SL_slow','ST_fast','ST_slow','t_HS_fast','t_HS_slow','t_toeoff_fast','t_toeoff_slow','Fx','Fy','Fz','step_scores');
    end
end