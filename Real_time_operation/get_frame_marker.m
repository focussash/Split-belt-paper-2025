function [Fz_frame,marker_x_frame,marker_y_frame,frames,label] = get_frame_marker(dataRT,the3DNoLabels,fz_thres)
    try    
        Fz_frame = [0 0];
        marker_x_frame = [0 0];
        marker_y_frame = [0 0];
        %Sometimes, because of computation overhead we might get more than one frames of data in 1 query
        frames = size(dataRT{2,5}(:,8));
        frames = floor(frames(1)/10); %The amount of frames in this packet, usually 1-2
        label = dataRT{1}; %The internal label of this data group
        if frames <1
            frames = 1;
        end
        %QTM is connected to 6 plates but only the last 2 are Bertec connected to treadmill
        %GRF
        temp_fz = mean(dataRT{2,5}(:,3));
        temp_fz(temp_fz<fz_thres) = NaN;
        Fz_frame(1) = temp_fz;
        temp_fz = mean(dataRT{2,6}(:,3));
        temp_fz(temp_fz<fz_thres) = NaN;
        Fz_frame(2) = temp_fz;

        %Markers
        marker_data = the3DNoLabels;
        marker_count = size(the3DNoLabels);
        marker_count = marker_count(1);

        if marker_count < 2
            for j = 1:2
                marker_x_frame(j) = nan;
                marker_y_frame(j) = nan;
            end
        else
            for j = 1:2
                marker_x_frame(j) = marker_data(j,1); %The 1st column is x-position, which is the right one we need
                marker_y_frame(j) = marker_data(j,2); %The 2nd column is y-position - we need this to determine which marker is which
            end
        end
    catch
    end