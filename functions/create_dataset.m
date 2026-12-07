function create_dataset(data_folder, profile_folder, z_bound)
    if ~exist(profile_folder, "dir")
        mkdir(profile_folder);
    end

    files = dir(fullfile(data_folder, "*.mat"));
    assert(~isempty(files), "no data present in data folder")

    delete(fullfile(profile_folder, "*.mat"));
    n_files = numel(files);

    vars         = ["mg_on_fr", "mg_off_fr", "N_o3_fr_mg", "z_grid"];
    quality_vars = ["r2_on_fr", "r2_off_fr"];

    for i = 1:n_files
        tmp_name    = string(files(i).name);
        tmp_data    = load(fullfile(data_folder, tmp_name), vars(1), vars(2), vars(3), vars(4));
        tmp_quality = load(fullfile(data_folder, tmp_name), quality_vars(1), quality_vars(2));

        n_prof = size(tmp_data.(vars(1)), 2);

        % Keep only finite, positive, gap-less data in the training interval.
        for j = 1:n_prof
            z   = tmp_data.(vars(4))(:,j);
            z_range = z >= z_bound(1) & z <= z_bound(2);

            on  = tmp_data.(vars(1))(z_range,j);
            off = tmp_data.(vars(2))(z_range,j);
            no3 = tmp_data.(vars(3))(z_range,j);

            bad_on    = sum(~isfinite(on));
            bad_off   = sum(~isfinite(off));
            bad_ozone = sum(~isfinite(no3));

            nonpositive_on    = sum(on <= 0);
            nonpositive_off   = sum(off <= 0);
            nonpositive_ozone = sum(no3 <= 0);

            r2_on  = tmp_quality.(quality_vars(1))(j);
            r2_off = tmp_quality.(quality_vars(2))(j);

            bad_merge = ~isfinite(r2_on) || ~isfinite(r2_off) || r2_on < 0.8 || r2_off < 0.8;
            keep = bad_on == 0 && bad_off == 0 && bad_ozone == 0 && nonpositive_on == 0 && nonpositive_off == 0 && nonpositive_ozone == 0 && ~bad_merge;

            if ~keep
                continue
            end

            save_name = sprintf("%s_prof%i.mat", erase(tmp_name, ".mat"), j);

            out = struct;
            for k = 1:numel(vars)
                tmp_prof = tmp_data.(vars(k));
                out.(vars(k)) = tmp_prof(:, j);
            end

            save(fullfile(profile_folder, save_name), "-struct", "out");
        end
    end
end