function save_ecg_figure(fig_num, out_dir, file_name)
%SAVE_ECG_FIGURE Saves the current MATLAB figure as a high-quality PNG.
%
% Inputs:
%   fig_num   - Figure number used for ordering
%   out_dir   - Output folder name
%   file_name - Descriptive file name without extension

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    full_path = fullfile(out_dir, sprintf('Fig_%02d_%s.png', fig_num, file_name));

    set(gcf, 'Color', 'w');

    print(gcf, full_path, '-dpng', '-r300');

    fprintf('Saved: %s\n', full_path);
end