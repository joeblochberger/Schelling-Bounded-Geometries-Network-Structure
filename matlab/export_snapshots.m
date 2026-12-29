function export_snapshots(outdir)
%EXPORT_SNAPSHOTS  Masks and seed 1 final lattices for the P2 figures
%   EXPORT_SNAPSHOTS(outdir) writes outdir/snapshots_p2.mat, MAT v7
%     cases, case_masks                     boundary masks
%     T_snap, snap                          final lattices, cases x T_snap, seed 1, Kmax 1000
%     sweep_names, sweep_masks, sweep_snap  sweep masks and final lattices at T 0.75, seed 1
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    cases = {'donut', 'baltimore', 'shapes', 'cells'};
    T_snap = [0.30 0.50 0.70 0.76];
    case_masks = cellfun(@(c) load_case_mask(c, 50), cases, 'UniformOutput', false);
    snap = cell(numel(cases), numel(T_snap));
    for i = 1:numel(cases)
        for j = 1:numel(T_snap)
            snap{i, j} = final_grid(case_masks{i}, T_snap(j));
        end
    end
    S = load(fullfile(fileparts(here), 'results', 'sweeps_k1000_s30_2026-11-03', 'masks.mat'));
    sweep_names = S.names;
    sweep_masks = S.masks;
    sweep_snap = cellfun(@(m) final_grid(m, 0.75), sweep_masks, 'UniformOutput', false);
    outdir = to_abs(outdir);
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    save(fullfile(outdir, 'snapshots_p2.mat'), 'cases', 'case_masks', 'T_snap', 'snap', ...
        'sweep_names', 'sweep_masks', 'sweep_snap', '-v7');
end

function G = final_grid(mask, T)
    r = schelling_master('mask', logical(mask), 'T', T, 'Kmax', 1000, 'seed', 1, 'modal', false);
    G = reshape(r.AOT(end, :, :), size(mask));
end
