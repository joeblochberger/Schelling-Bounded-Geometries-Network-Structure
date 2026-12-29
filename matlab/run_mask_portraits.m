function out = run_mask_portraits(varargin)
%RUN_MASK_PORTRAITS  Agent-tracked runs and phase portraits for each mask
%   out = RUN_MASK_PORTRAITS(...), one row of out per case and tolerance
%   runs   SCHELLING_MASTER with agent tracking, modal modules off, each
%          run repeated with the same seed and compared
%   files in outdir/<case>/ per tolerance
%     <case>_T<T>_bnm_focal.png/.fig  start lattice, stop lattice, focal portrait
%     <case>_T<T>_bnm_tiles.png/.fig  portrait of each tile x tile block
%     <case>_T<T>_bnm_focal.mp4       lattice and focal portrait over time
%     <case>_T<T>_bnm_tiles.mp4       tile portraits over time
%     <case>_T<T>_agents.csv          AGENT_TABLE, one row per agent
%     <case>_T<T>_groups.csv          GROUP_AGENTS by label x tier,
%                                     label x edge0, label x wealth_q
%     <case>_T<T>_agent_groups.png    group means over time
%     <case>_T<T>_run.mat             agents, snapshots, mask, block data
%     run_log_<case>.csv              steps, final unhappy count, rho_max,
%                                     repeat identity, seconds
%   side-by-side focal portraits of all cases in COMPARE_MASK_PORTRAITS
%
%   OPTIONS (name-value)
%     'cases'        case list   ({'baltimore','donut','shapes','cells'})
%     'T_vals'       tolerances  ([0.30 0.50 0.70])
%     'seed'         RNG seed    (1, the production representative seed)
%     'N','Kmax','density'       (50, 1000, 0.95)
%     'center'       focal block center      (grid center)
%     'block_radius' focal block half-width  (6 -> 13x13)
%     'tile'         tile edge length, floor(N/tile)^2 tiles  (10)
%     'repeats'      identical-seed repeats  (3)
%     'agent_params' struct for INIT_AGENTS  (struct())
%     'movies'       write MPEG-4 movies     (true)
%     'maxFrames','fps'                      (120, 8)
%     'minSeconds'   shortest movie, frame rate lowered for short runs (8)
%     'outdir'       output root  (<release>/mask_portraits)
%
%   See also BNM_PORTRAIT, BNM_BLOCK, AGENT_TABLE, GROUP_AGENTS,
%   COMPARE_MASK_PORTRAITS, CHECK_AGENTS, CHECK_BNM_PORTRAIT.
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'cases', {'baltimore','donut','shapes','cells'}, @iscell);
    addParameter(p, 'T_vals', [0.30 0.50 0.70], @isnumeric);
    addParameter(p, 'seed', 1, @isscalar);
    addParameter(p, 'N', 50, @isscalar);
    addParameter(p, 'Kmax', 1000, @isscalar);
    addParameter(p, 'density', 0.95, @isscalar);
    addParameter(p, 'center', [], @(x) isempty(x) || numel(x) == 2);
    addParameter(p, 'block_radius', 6, @isscalar);
    addParameter(p, 'tile', 10, @isscalar);
    addParameter(p, 'repeats', 3, @isscalar);
    addParameter(p, 'agent_params', struct(), @isstruct);
    addParameter(p, 'movies', true, @(x) islogical(x) || isnumeric(x));
    addParameter(p, 'maxFrames', 120, @isscalar);
    addParameter(p, 'fps', 8, @isscalar);
    addParameter(p, 'minSeconds', 8, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'mask_portraits'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    N = o.N;
    if isempty(o.center), o.center = round([N N] / 2); end
    o.outdir = to_abs(o.outdir);
    out = struct('case', {}, 'T', {}, 'Tlen', {}, 'unh', {}, 'rho_max', {}, ...
        'repeats_identical', {}, 'seconds', {});

    for ci = 1:numel(o.cases)
        cname = o.cases{ci};
        cdir = fullfile(o.outdir, cname);
        if ~exist(cdir, 'dir'), mkdir(cdir); end
        for T = o.T_vals(:)'
            tic0 = tic;
            args = {'case', cname, 'T', T, 'N', N, 'Kmax', o.Kmax, 'density', o.density, ...
                'seed', o.seed, 'track_agents', true, 'agent_params', o.agent_params, 'modal', false};
            r = schelling_master(args{:});
            same = true;
            for k = 2:o.repeats
                r2 = schelling_master(args{:});
                same = same && isequal(r.AOT, r2.AOT) && isequaln(r.agents, r2.agents);
            end
            Tlen = size(r.AOT, 1);
            snap = reshape(permute(r.AOT, [2 3 1]), N*N, Tlen);
            bc = logical(r.bc_mask);
            ts = 0:Tlen-1;
            fr = torus_window(o.center(1), o.block_radius, N);
            fc = torus_window(o.center(2), o.block_radius, N);
            Bf = bnm_block(snap, N, bc, fr, fc);
            nt = floor(N / o.tile);
            Bt = cell(nt, nt);
            for a = 1:nt
                for c = 1:nt
                    Bt{a, c} = bnm_block(snap, N, bc, (a-1)*o.tile + (1:o.tile), (c-1)*o.tile + (1:o.tile));
                end
            end
            base = fullfile(cdir, sprintf('%s_T%.2f', cname, T));
            ttl = sprintf('%s, T = %.2f, seed %d, %d steps', cname, T, o.seed, Tlen - 1);

            local_focal_fig(base, snap, Bf, T, ts, N, fr, fc, ttl);
            local_tiles_fig(base, Bt, T, ts, ttl);
            if o.movies
                local_focal_movie(base, snap, Bf, T, ts, N, fr, fc, ttl, o);
                local_tiles_movie(base, Bt, T, ts, ttl, o);
            end

            Tb = agent_table(r.agents, N, bc);
            writetable(Tb, [base '_agents.csv']);
            writetable(local_groups(Tb), [base '_groups.csv']);
            local_group_fig([base '_agent_groups'], r.agents, Tb, ts, ttl);
            ag = r.agents; snap = single(snap);
            save([base '_run.mat'], 'ag', 'snap', 'bc', 'Bf', 'Bt', 'T', 'cname', 'ts', 'o');

            sec = toc(tic0);
            out(end+1) = struct('case', cname, 'T', T, 'Tlen', Tlen, 'unh', r.unh, ...
                'rho_max', Bf.rho_max, 'repeats_identical', same, 'seconds', sec); %#ok<AGROW>
            fprintf('%-9s T=%.2f  steps %4d  unhappy %3d  rho_max %.3f  x%d identical %d  %.0f s\n', ...
                cname, T, Tlen - 1, r.unh, Bf.rho_max, o.repeats, same, sec);
        end
        rows = out(strcmp({out.case}, cname));
        writetable(struct2table(rows), fullfile(cdir, sprintf('run_log_%s.csv', cname)));
    end
end

% ----------------------------------------------------------------------- %
function hi = local_lattice(ax, col, N, rows, cols)
    hi = image(ax, schelling_rgb(reshape(col, N, N)));
    axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', []); hold(ax, 'on');
    if all(diff(rows) == 1) && all(diff(cols) == 1)
        rectangle('Parent', ax, 'Position', [cols(1)-0.5, rows(1)-0.5, numel(cols), numel(rows)], ...
            'EdgeColor', [1 0.8 0], 'LineWidth', 2);
    end
end

function local_focal_fig(base, snap, B, T, ts, N, rows, cols, ttl)
    f = figure('Visible', 'off', 'Position', [40 40 1560 560], 'Color', 'w');
    cf = onCleanup(@() close(f));
    ax1 = axes('Parent', f, 'Position', [0.02 0.08 0.24 0.80]);
    local_lattice(ax1, snap(:, 1), N, rows, cols); title(ax1, 'Start, t = 0');
    ax2 = axes('Parent', f, 'Position', [0.26 0.08 0.24 0.80]);
    local_lattice(ax2, snap(:, end), N, rows, cols); title(ax2, sprintf('Stop, t = %d', ts(end)));
    ax3 = axes('Parent', f, 'Position', [0.55 0.10 0.40 0.78]);
    bnm_portrait(ax3, B.rhoR, B.rhoG, B.rho_max, T, 'tIdx', ts);
    sgtitle(f, sprintf('%s, focal %dx%d block', ttl, numel(rows), numel(cols)), 'Interpreter', 'none');
    save_png_fig(f, [base '_bnm_focal']);
end

function H = local_tiles_draw(f, Bt, T, ts, upto)
    nt = size(Bt, 1); H = cell(nt, nt);
    wx = 0.86 / nt; wy = 0.84 / nt;
    for a = 1:nt
        for c = 1:nt
            ax = axes('Parent', f, 'Position', [0.05 + (c-1)*wx, 0.08 + (nt-a)*wy, 0.80*wx, 0.72*wy]);
            B = Bt{a, c};
            H{a, c} = bnm_portrait(ax, B.rhoR, B.rhoG, B.rho_max, T, 'tIdx', ts, 'upto', upto, ...
                'legend', false, 'colorbar', false, 'arrows', false, 'fontSize', 7, ...
                'title', sprintf('tile (%d,%d), \\rho_{max} = %.2f', a, c, B.rho_max));
            xlabel(ax, '\rho_R'); ylabel(ax, '\rho_G');
        end
    end
    axc = axes('Parent', f, 'Position', [0.93 0.1 0.001 0.8], 'Visible', 'off');
    colormap(axc, H{1, 1}.data.cmap); set(axc, 'CLim', H{1, 1}.data.tl);
    cb = colorbar(axc, 'Position', [0.935 0.1 0.015 0.8]); ylabel(cb, 'Time step');
    annotation(f, 'textbox', [0.05 0.0 0.88 0.03], 'EdgeColor', 'none', 'FontSize', 8, ...
        'HorizontalAlignment', 'center', 'String', ['red, green solid: nullclines  |  dashed: ' ...
        'max mobile boundary  |  shaded: inaccessible  |  dotted, dash-dot: red, green unhappy ' ...
        'thresholds  |  circle: start  |  square: stop']);
end

function local_tiles_fig(base, Bt, T, ts, ttl)
    f = figure('Visible', 'off', 'Position', [40 40 1300 1300], 'Color', 'w');
    cf = onCleanup(@() close(f));
    local_tiles_draw(f, Bt, T, ts, numel(ts));
    sgtitle(f, sprintf('%s, %d x %d tiles', ttl, size(Bt, 1), size(Bt, 2)), 'Interpreter', 'none');
    save_png_fig(f, [base '_bnm_tiles']);
end

function local_focal_movie(base, snap, B, T, ts, N, rows, cols, ttl, o)
    f = figure('Visible', 'off', 'Position', [40 40 1200 560], 'Color', 'w');
    cf = onCleanup(@() close(f));
    ax1 = axes('Parent', f, 'Position', [0.02 0.08 0.36 0.80]);
    hi = local_lattice(ax1, snap(:, 1), N, rows, cols); t1 = title(ax1, 't = 0');
    ax2 = axes('Parent', f, 'Position', [0.45 0.10 0.50 0.78]);
    h = bnm_portrait(ax2, B.rhoR, B.rhoG, B.rho_max, T, 'tIdx', ts, 'upto', 1);
    sgtitle(f, ttl, 'Interpreter', 'none');
    idx = frame_indices(numel(ts), o.maxFrames);
    v = mp4_open([base '_bnm_focal.mp4'], numel(idx), o.fps, o.minSeconds); cv = onCleanup(@() close(v));
    for te = idx
        set(hi, 'CData', schelling_rgb(reshape(snap(:, te), N, N)));
        set(t1, 'String', sprintf('t = %d', ts(te)));
        bnm_portrait_update(h, te);
        mp4_frame(v, f);
    end
end

function local_tiles_movie(base, Bt, T, ts, ttl, o)
    f = figure('Visible', 'off', 'Position', [40 40 900 900], 'Color', 'w');   % getframe slows past screen height
    cf = onCleanup(@() close(f));
    H = local_tiles_draw(f, Bt, T, ts, 1);
    st = sgtitle(f, ttl, 'Interpreter', 'none');
    idx = frame_indices(numel(ts), o.maxFrames);
    v = mp4_open([base '_bnm_tiles.mp4'], numel(idx), o.fps, o.minSeconds); cv = onCleanup(@() close(v));
    for te = idx
        for k = 1:numel(H), bnm_portrait_update(H{k}, te); end
        set(st, 'String', sprintf('%s, t = %d', ttl, ts(te)));
        mp4_frame(v, f);
    end
end

function G = local_groups(Tb)
    keys = {'tier', 'edge0', 'wealth_q'};
    G = table();
    for k = 1:numel(keys)
        g = group_agents(Tb, {'label', keys{k}});
        g.grouping = repmat({['label x ' keys{k}]}, height(g), 1);
        g.level = double(g.(keys{k}));
        g.(keys{k}) = [];
        G = [G; g(:, [end-1, end, 1:end-2])]; %#ok<AGROW>
    end
end

function M = local_group_mean(X, g, nG)
    X = double(X); ok = ~isnan(X); X(~ok) = 0;
    S = sparse(g, 1:numel(g), 1, nG, numel(g));
    M = full(S * X) ./ full(S * ok);
end

function local_group_fig(base, ag, Tb, ts, ttl)
    f = figure('Visible', 'off', 'Position', [40 40 1560 480], 'Color', 'w');
    cf = onCleanup(@() close(f));
    wl = 'Mean wealth, uncoupled ledger, debt allowed (arbitrary units)';
    if ag.params.couple, wl = 'Mean wealth, moves gated by wealth (arbitrary units)'; end
    specs = {'tier', ag.same, 'Mean same-type neighbor fraction'; ...
             'edge0', ag.unhappy, 'Fraction unhappy'; ...
             'tier', ag.wealth, wl};
    sty = {'-', '--', ':', '-.'};
    for s = 1:3
        ax = axes('Parent', f, 'Position', [0.05 + (s-1)*0.33, 0.13, 0.26, 0.74]); hold(ax, 'on');
        [G, g] = group_agents(Tb, {'label', specs{s, 1}}, {'n_moves'});
        M = local_group_mean(specs{s, 2}, g, height(G));
        lev = double(G.(specs{s, 1}));
        nm = cell(1, height(G));
        for k = 1:height(G)
            col = [0.10 0.55 0.20]; if strcmp(G.label{k}, 'red'), col = [0.80 0.15 0.15]; end
            plot(ax, ts, M(k, :), sty{1 + mod(round(lev(k)) - min(lev), numel(sty))}, ...
                'Color', col, 'LineWidth', 1.5);
            nm{k} = sprintf('%s, %s %d (n = %d)', G.label{k}, specs{s, 1}, round(lev(k)), G.n(k));
        end
        xlabel(ax, 'Time step'); ylabel(ax, specs{s, 3}); grid(ax, 'on'); box(ax, 'on');
        legend(ax, nm, 'Location', 'best', 'FontSize', 7, 'Interpreter', 'none');
    end
    sgtitle(f, [ttl ', agent groups'], 'Interpreter', 'none');
    save_png_fig(f, base);
end
