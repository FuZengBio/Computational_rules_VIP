clear;clc
FilePath='Z:\Users\For_Sun\both\';

OutputPath = 'Z:\Users\For_Sun\Results_FI\';
if ~exist(OutputPath, 'dir')
    mkdir(OutputPath);
end

Files=dir(FilePath);
for nn= 3:size(Files,1)
    if Files(nn).name(end-2:end)=='mat'
        load([FilePath Files(nn).name]);
        clear name;name=Files(nn).name(1:end-4);
        clear CellName; CellName=Files(nn).name(1:end-9);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        resp_vis_peak_circ= CueConflict2D_peak.resp_time_vis_mean;
        resp_vis_ste_peak_circ= CueConflict2D_peak.resp_ste_time_vis;
        resp_vest_peak_circ= CueConflict2D_peak.resp_time_vest_mean;
        resp_vest_ste_peak_circ= CueConflict2D_peak.resp_ste_time_vest;

        resp_conflict_peak_circ = CueConflict2D_peak.resp_time_conflict_mean; % [vest * vis]
        resp_conflict_ste_peak_circ= CueConflict2D_peak.resp_ste_conflict_time;

        unique_azimuth_vis    = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_vis';
        unique_azimuth_moog   = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_moog;

        %%%%% 9x9 -> 8x8
        % resp_vis_peak         = resp_vis_peak_circ(1:end-1);
        % resp_vis_ste_peak     = resp_vis_ste_peak_circ(1:end-1);
        % resp_vest_peak        = resp_vest_peak_circ(1:end-1);
        % resp_vest_ste_peak    = resp_vest_ste_peak_circ(1:end-1);

        resp_conflict_peak     = resp_conflict_peak_circ(1:end-1, 1:end-1);
        resp_conflict_ste_peak = resp_conflict_ste_peak_circ(1:end-1, 1:end-1);

        %%%%%
        if exist('CueConflict2D_peak','var') && isfield(CueConflict2D_peak,'Conflict_2Dcue')
            unique_azimuth_vis  = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_vis(:).';
            unique_azimuth_moog = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_moog(:);
        else
            unique_azimuth_vis  = 0:45:315;
            unique_azimuth_moog = 0:45:315;
        end

        for i = 1:length(unique_azimuth_moog)
            for j = 1:length(unique_azimuth_vis)
                offset_ori(i, j) = unique_azimuth_moog(i) - unique_azimuth_vis(j);
                offset(i, j) = mod(unique_azimuth_moog(i) - unique_azimuth_vis(j), 360);
            end
        end
        offset_list = 0:45:315;
        %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     aligned visual fisher information
        for i = 1:length(unique_azimuth_moog)
            resp     = resp_conflict_peak(:, i);
            resp_ste = resp_conflict_ste_peak(:, i);

            for j = 1:length(offset_list)
                temp_off = find(offset(:, i) == offset_list(j), 1);
                resp_conflict_peak_vis(j,i)     = resp(temp_off);
                resp_conflict_ste_peak_vis(j,i) = resp_ste(temp_off);
            end
        end

        %%%% Fisher information for each row of resp_conflict_peak_vis
        unique_azimuth_vis_circ = [unique_azimuth_vis 360];

        if ~exist('fitting_angle','var')
            fitting_angle = 0:360;
        end

        n_offset = size(resp_conflict_peak_vis, 1);
        n_direction    = size(resp_conflict_peak_vis, 2);
        resp_conflict_peak_vis_re      = nan(n_offset, n_direction);
        resp_conflict_peak_vis_circ    = nan(n_offset, n_direction + 1);
        resp_conflict_peak_vis_fitting = nan(n_offset, length(fitting_angle));
        resp_conflict_peak_vis_smooth  = nan(n_offset, length(fitting_angle));
        FI_conflict_peak_vis          = nan(n_offset, length(fitting_angle));
        max_d_j_conflict_peak_vis      = nan(n_offset, 1);
        threshold_conflict_peak_vis    = nan(n_offset, 1);
        FI_mean_conflict_peak_vis      = nan(n_offset, 1);

        % Gaussian filter for smoothing
        sigma = 10;
        filter_x = -floor(length(fitting_angle)/2):floor(length(fitting_angle)/2);
        gaussian_filter = exp(-(filter_x.^2) / (2 * sigma^2));
        gaussian_filter = gaussian_filter / sum(gaussian_filter);

        for i = 1:n_offset
            % response curve for one offset
            resp_comb = resp_conflict_peak_vis(i, :);

            % find peak and circularly align the peak to the middle position
            [maxresp, index] = max(resp_comb);
            shift_index = index;
            resp_comb_re = nan(1, n_direction);

            for j = 1:n_direction
                ii = j + 5 - shift_index;

                if ii <= n_direction && ii >= 1
                    resp_comb_re(ii) = resp_comb(j);
                elseif ii > n_direction
                    resp_comb_re(ii - n_direction) = resp_comb(j);
                else
                    resp_comb_re(ii + n_direction) = resp_comb(j);
                end
            end

            resp_conflict_peak_vis_re(i,:)   = resp_comb_re;
            resp_conflict_peak_vis_circ(i,:) = [resp_comb_re, resp_comb_re(1)];

            % spline fitting
            resp_conflict_peak_vis_fitting(i,:) = spline(unique_azimuth_vis_circ, resp_conflict_peak_vis_circ(i,:), fitting_angle);

            % avoid too small or negative firing rate
            resp_f = resp_conflict_peak_vis_fitting(i,:);
            resp_f(resp_f < 0.5) = 0.5;

            % circular smoothing
            half_filter = floor(length(gaussian_filter) / 2);
            extended_data = [resp_f(end-half_filter+1:end), resp_f, resp_f(1:half_filter)];
            smoothed_extended_data = conv(extended_data, gaussian_filter, 'same');
            resp_conflict_peak_vis_smooth(i,:) = smoothed_extended_data( half_filter+1 : half_filter+length(resp_f));

            % derivative and Fisher information
            derivative = gradient(resp_conflict_peak_vis_smooth(i,:)) .* 180 / pi;
            FI_conflict_peak_vis(i,:) = derivative .* derivative ./ resp_f;

            % remove abnormal edge values
            max_d_j_conflict_peak_vis(i) = max(FI_conflict_peak_vis(i,91:271));
            threshold_conflict_peak_vis(i) = 2 * max_d_j_conflict_peak_vis(i);

            for n = 1:90
                if FI_conflict_peak_vis(i,n) > threshold_conflict_peak_vis(i)
                    FI_conflict_peak_vis(i,n) = max_d_j_conflict_peak_vis(i);
                end
            end

            for n = 272:361
                if FI_conflict_peak_vis(i,n) > threshold_conflict_peak_vis(i)
                    FI_conflict_peak_vis(i,n) = max_d_j_conflict_peak_vis(i);
                end
            end
            FI_mean_conflict_peak_vis(i) = mean(FI_conflict_peak_vis(i,:));
        end



    end
end


