function compare_mask_portraits(outdir, T_vals, cases)
%COMPARE_MASK_PORTRAITS  Focal phase portraits of every case side by side
%   COMPARE_MASK_PORTRAITS(outdir, T_vals, cases)
%   input   <case>_T<T>_run.mat files of RUN_MASK_PORTRAITS
%   output  outdir/bnm_focal_all_cases_T<T>.png and .fig, one panel per case
%   defaults  outdir <release>/mask_portraits, T_vals [0.30 0.50 0.70],
%             cases {'baltimore','donut','shapes','cells'}
    here = fileparts(mfilename('fullpath'));
    if nargin < 1 || isempty(outdir), outdir = fullfile(fileparts(here), 'mask_portraits'); end
    if nargin < 2 || isempty(T_vals), T_vals = [0.30 0.50 0.70]; end
    if nargin < 3 || isempty(cases), cases = {'baltimore','donut','shapes','cells'}; end
    nc = numel(cases);
    for T = T_vals(:)'
        f = figure('Visible', 'off', 'Position', [40 40 560*nc 600], 'Color', 'w');
        for k = 1:nc
            S = load(fullfile(outdir, cases{k}, sprintf('%s_T%.2f_run.mat', cases{k}, T)), 'Bf', 'ts');
            ax = axes('Parent', f, 'Position', [0.03 + (k-1)/nc, 0.10, 0.80/nc, 0.76]);
            bnm_portrait(ax, S.Bf.rhoR, S.Bf.rhoG, S.Bf.rho_max, T, 'tIdx', S.ts, ...
                'legend', k == 1, 'fontSize', 9, 'title', sprintf('%s, \\rho_{max} = %.2f, %d steps', ...
                cases{k}, S.Bf.rho_max, S.ts(end)));
        end
        sgtitle(f, sprintf('Focal block phase portraits, T = %.2f', T));
        base = fullfile(outdir, sprintf('bnm_focal_all_cases_T%.2f', T));
        save_png_fig(f, base);
        close(f);
    end
end
