function export_portraits(outdir)
%EXPORT_PORTRAITS  Block trajectories of the P2 portrait runs, MAT v7 and CSV, no new run
%   EXPORT_PORTRAITS(outdir) reads the 16 <case>_T<T>_run.mat files, MAT v7.3
%     outdir/portraits_p2.mat  cases, T_vals, runs{case, T} with fields seed, Kmax, ts, bc,
%                              first, last, rho_max, rhoR, rhoG, block 1 focal, 2 to 26 tiles
%     outdir/portraits_p2.csv  one row per run, block and time step, tile (a, c), focal (0, 0)
%   asserts each stored block trajectory equals BNM_BLOCK on the stored snapshots
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    root = fileparts(here);
    src = {fullfile(fileparts(root), 'release', 'v-agents_2026-10-19', 'mask_portraits'), ...
        fullfile(root, 'results', 'mask_portraits_T076_2026-11-03')};
    cases = {'donut', 'baltimore', 'cells', 'shapes'};
    T_vals = [0.30 0.50 0.70 0.76];
    runs = cell(numel(cases), numel(T_vals));
    parts = cell(numel(runs), 1);
    for i = 1:numel(cases)
        for j = 1:numel(T_vals)
            f = fullfile(src{1 + (T_vals(j) > 0.75)}, cases{i}, ...
                sprintf('%s_T%.2f_run.mat', cases{i}, T_vals(j)));
            S = load(f, 'snap', 'bc', 'Bf', 'Bt', 'T', 'cname', 'ts', 'o');
            assert(strcmp(S.cname, cases{i}) && abs(S.T - T_vals(j)) < 1e-12, 'run mismatch: %s', f);
            N = S.o.N;
            nt = floor(N / S.o.tile);
            snap = double(S.snap);
            win = {torus_window(S.o.center(1), S.o.block_radius, N), ...
                torus_window(S.o.center(2), S.o.block_radius, N)};
            for a = 1:nt
                for c = 1:nt
                    win(end+1, :) = {(a-1)*S.o.tile + (1:S.o.tile), (c-1)*S.o.tile + (1:S.o.tile)}; %#ok<AGROW>
                end
            end
            B = [{S.Bf}; reshape(S.Bt.', [], 1)];
            for b = 1:numel(B)
                assert(isequal(bnm_block(snap, N, S.bc, win{b, 1}, win{b, 2}), B{b}), ...
                    'block %d differs: %s', b, f);
            end
            R = struct('seed', S.o.seed, 'Kmax', S.o.Kmax, 'ts', S.ts, 'bc', S.bc, ...
                'first', reshape(snap(:, 1), N, N), 'last', reshape(snap(:, end), N, N), ...
                'rho_max', cellfun(@(x) x.rho_max, B), ...
                'rhoR', cell2mat(cellfun(@(x) x.rhoR, B, 'UniformOutput', false)), ...
                'rhoG', cell2mat(cellfun(@(x) x.rhoG, B, 'UniformOutput', false)));
            runs{i, j} = R;
            ac = [0 0; kron((1:nt)', ones(nt, 1)), repmat((1:nt)', nt, 1)];
            [tt, bb] = meshgrid(S.ts, 1:numel(B));
            parts{sub2ind(size(runs), i, j)} = table(repmat(string(cases{i}), numel(tt), 1), ...
                repmat(T_vals(j), numel(tt), 1), bb(:) - 1, ac(bb(:), 1), ac(bb(:), 2), ...
                R.rho_max(bb(:)), tt(:), R.rhoR(:), R.rhoG(:), ...
                'VariableNames', {'mask', 'T', 'block', 'a', 'c', 'rho_max', 't', 'rhoR', 'rhoG'});
            fprintf('%-9s T=%.2f  steps %4d  rho_max %.3f  focal end (%.3f, %.3f)\n', ...
                cases{i}, T_vals(j), S.ts(end), R.rho_max(1), R.rhoR(1, end), R.rhoG(1, end));
        end
    end
    outdir = to_abs(outdir);
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    mat = fullfile(outdir, 'portraits_p2.mat');
    save(mat, 'cases', 'T_vals', 'runs', '-v7');
    Q = load(mat);
    assert(isequal(Q.runs, runs) && isequal(Q.cases, cases) && isequal(Q.T_vals, T_vals), ...
        'reload differs: %s', mat);
    writetable(vertcat(parts{:}), fullfile(outdir, 'portraits_p2.csv'));
    fprintf('wrote %s and portraits_p2.csv\n', mat);
end
