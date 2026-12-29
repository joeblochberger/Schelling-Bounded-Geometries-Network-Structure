function L = run_density_trajectories(cname, varargin)
%RUN_DENSITY_TRAJECTORIES  Block densities over seeds for one P2 geometry
%   L = RUN_DENSITY_TRAJECTORIES(cname, ...), one row per tolerance and seed
%   outdir/traj_<cname>_T<T>.mat  runs(seed) with seed, steps, unhappy, rhoR, rhoG
%                                 (block x iteration), and rho_max, block 1 focal, 2 to 26 tiles
%   outdir/log_<cname>.csv        steps, unhappy, identical, focal start and stop, seconds
%
%   OPTIONS (name-value)
%     'T_vals'   ([0.30 0.50 0.70 0.76])
%     'seeds'    (1:100)
%     'repeats'  identical-seed executions (3)
%     'Kmax'     (1000)
%     'outdir'   (<project>/results/density_trajectories)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'T_vals', [0.30 0.50 0.70 0.76], @isnumeric);
    addParameter(p, 'seeds', 1:100, @isnumeric);
    addParameter(p, 'repeats', 3, @isscalar);
    addParameter(p, 'Kmax', 1000, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'results', 'density_trajectories'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    N = 50; edge = 10; nt = N / edge;
    bc = load_case_mask(cname, N);
    win = {torus_window(N / 2, 6, N), torus_window(N / 2, 6, N)};
    for a = 1:nt
        for c = 1:nt
            win(end+1, :) = {(a-1)*edge + (1:edge), (c-1)*edge + (1:edge)}; %#ok<AGROW>
        end
    end
    nb = size(win, 1);
    rows = [];
    for T = o.T_vals(:)'
        runs = struct('seed', {}, 'steps', {}, 'unhappy', {}, 'rhoR', {}, 'rhoG', {});
        for s = o.seeds(:)'
            t0 = tic;
            args = {'case', cname, 'T', T, 'Kmax', o.Kmax, 'seed', s, 'modal', false};
            r = schelling_master(args{:});
            same = true;
            for k = 2:o.repeats
                r2 = schelling_master(args{:});
                same = same && isequal(r.AOT, r2.AOT);
            end
            snap = reshape(permute(r.AOT, [2 3 1]), N * N, []);
            R = zeros(nb, size(snap, 2)); G = R; rho_max = zeros(nb, 1);
            for b = 1:nb
                B = bnm_block(snap, N, bc, win{b, :});
                R(b, :) = B.rhoR; G(b, :) = B.rhoG; rho_max(b) = B.rho_max;
            end
            assert(all(R + G <= rho_max + 1e-12, 'all'), 'occupancy above mobile share');
            assert(same, 'repeat differs: %s T=%.2f seed %d', cname, T, s);
            runs(end+1) = struct('seed', s, 'steps', r.iters, 'unhappy', r.unh, 'rhoR', R, 'rhoG', G); %#ok<AGROW>
            rows(end+1, :) = [T, s, r.iters, r.unh, same, rho_max(1), R(1, 1), G(1, 1), R(1, end), G(1, end), toc(t0)]; %#ok<AGROW>
        end
        save(fullfile(o.outdir, sprintf('traj_%s_T%.2f.mat', cname, T)), 'cname', 'T', 'rho_max', 'runs', '-v7');
        fprintf('%-9s T=%.2f  %d seeds  %.0f s\n', cname, T, numel(o.seeds), sum(rows(rows(:, 1) == T, end)));
    end
    L = array2table(rows, 'VariableNames', {'T', 'seed', 'steps', 'unhappy', 'identical', 'rho_max', ...
        'rhoR0', 'rhoG0', 'rhoR', 'rhoG', 'seconds'});
    L = addvars(L, repmat({cname}, height(L), 1), 'Before', 1, 'NewVariableNames', 'mask');
    writetable(L, fullfile(o.outdir, sprintf('log_%s.csv', cname)));
end
