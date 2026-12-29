function results = schelling_master(varargin)
%SCHELLING_MASTER  Schelling simulation + hybrid spDMD-mrDMD analysis.
%   results = SCHELLING_MASTER('case', C, 'T', tol, ...) runs the
%   Schelling segregation model and the M1-M7 modal-analysis suite,
%   returning a results struct with the AOT cube, per-module R fields,
%   scalar diagnostics, and an opts record.
%
%   T may be given positionally: SCHELLING_MASTER(0.5, 'case', 'donut').
%
%   OPTIONS (name-value)
%     T              tolerance [0,1]                 (0.5)
%     case           donut|baltimore|shapes|cells    ('')
%     mask           NxN immovable mask (overrides case)  ([])
%     gamma,rho,r,Lmax   spDMD/mrDMD params          (5,1,20,3)
%     Kmax           max iterations                   (1000)
%     N              grid size                        (50)
%     density        agent density                    (0.95)
%     seed           RNG seed                         (42)
%     admm_tol,admm_maxiter  ADMM controls            (1e-6,1000)
%     nfft,fps       SPOD controls                    (16,5)
%     kw             wavenumber filter struct         (M4 defaults)
%     save_snapshots store AOT + X in results         (true)
%     outDir         recorded in opts                 ('')
%     track_agents   record per-agent histories       (false)
%     agent_params   struct for INIT_AGENTS           (struct())
%     modal          run the M1-M7 modules            (true)
%
%   OUTPUT results fields:
%     AOT (Tlen x N x N), X (n_cells x t_transient), R (pca dmd mrdmd kw
%     spod net xcorr), bc_mask, unh_ts, opts, and scalars: iters, unh,
%     sigma1, sum13, nfg, nbg, nL1, nL2, nL3, rho_rg, spectral_gap,
%     t_transient, T, seed, case, N.
%     agents (track_agents only), INIT_AGENTS columns plus (nA x Tlen)
%       histories by agent ID and snapshot: pos (linear cell index),
%       unhappy, same (same-type neighbor fraction), wealth, moved
%       (relocated in the step into that snapshot)
%     lattice bit-identical to an untracked run without coupling
%     (agent_params.couple false)
%     modal false: R stub, modal scalars NaN
%
%   See also ANALYZE_SNAPSHOTS, M1_PCA, M2_DMD, M3_MRDMD, M4_WAVENUMBER,
%   M5_SPOD, M6_NETWORK, M7_XCORR, SAVE_FULL_RESULTS, INIT_AGENTS,
%   SCHELLING_STEP_AGENTS, AGENT_TABLE.

    here = fileparts(mfilename('fullpath'));
    if exist(here, 'dir'), addpath(here); end

    if numel(varargin) >= 1 && isnumeric(varargin{1})
        varargin = [{'T'}, varargin];
    end
    p = inputParser;
    addParameter(p, 'T',        0.5,  @(x) isscalar(x) && x>=0 && x<=1);
    addParameter(p, 'Case',     '',   @ischar);
    addParameter(p, 'gamma',    5,    @isscalar);
    addParameter(p, 'rho',      1,    @isscalar);
    addParameter(p, 'r',        20,   @isscalar);
    addParameter(p, 'Lmax',     3,    @isscalar);
    addParameter(p, 'Kmax',     1000,  @isscalar);
    addParameter(p, 'N',        50,   @isscalar);
    addParameter(p, 'density',  0.95, @isscalar);
    addParameter(p, 'seed',     42,   @isscalar);
    addParameter(p, 'mask',     [],   @(x) isempty(x)||islogical(x)||isnumeric(x));
    addParameter(p, 'admm_tol', 1e-6, @isscalar);
    addParameter(p, 'admm_maxiter', 1000, @isscalar);
    addParameter(p, 'nfft',     16,   @isscalar);
    addParameter(p, 'fps',      5,    @isscalar);
    addParameter(p, 'kw',       struct(), @isstruct);
    addParameter(p, 'save_snapshots', true, @(x) islogical(x)||isnumeric(x));
    addParameter(p, 'outDir',   '',   @ischar);
    addParameter(p, 'track_agents', false, @(x) islogical(x)||isnumeric(x));
    addParameter(p, 'agent_params', struct(), @isstruct);
    addParameter(p, 'modal',    true, @(x) islogical(x)||isnumeric(x));
    parse(p, varargin{:});
    o = p.Results;
    T = o.T; N = o.N;

    if isempty(o.mask) && ~isempty(char(o.Case))
        o.mask = load_case_mask(o.Case, N);
    end
    rng(o.seed);
    if isempty(o.mask), bc_mask = false(N, N); else, bc_mask = logical(o.mask); end

    % --- initialize lattice: +1 red, -1 green, 0 empty, -0.5 immovable ---
    n_cells  = N * N;
    n_agents = round(o.density * n_cells * (1 - sum(bc_mask(:))/n_cells));
    n_red    = floor(n_agents / 2);
    n_green  = n_agents - n_red;
    mobile   = find(~bc_mask(:));
    perm     = randperm(numel(mobile));
    grid_flat = zeros(N, N);
    grid_flat(bc_mask) = -0.5;
    grid_flat(mobile(perm(1:n_red)))             =  1;
    grid_flat(mobile(perm(n_red+1:n_red+n_green))) = -1;

    % --- run simulation ---
    snapshots = zeros(n_cells, o.Kmax + 1);
    snapshots(:, 1) = grid_flat(:);
    unh_ts = zeros(1, o.Kmax + 1);
    unh_ts(1) = count_unhappy(grid_flat, T, bc_mask, N);
    iter = 0; n_unhappy = unh_ts(1);
    track = logical(o.track_agents);
    if track
        [ag, ids] = init_agents(grid_flat, o.seed, o.agent_params);
        nA = numel(ag.id);
        pos    = zeros(nA, o.Kmax + 1, 'int32');
        unh_a  = false(nA, o.Kmax + 1);
        same_a = nan(nA, o.Kmax + 1, 'single');
        wealth = zeros(nA, o.Kmax + 1);
        moved  = false(nA, o.Kmax + 1);
        occ = find(ids); pos(ids(occ), 1) = occ;
        W = ag.wealth0; wealth(:, 1) = W;
    end
    for k = 1:o.Kmax
        if track
            cm = [];
            if ag.params.couple, cm = W >= ag.params.move_cost; end
            [grid_flat, ids_new, n_unhappy, U, S] = ...
                schelling_step_agents(grid_flat, ids, T, N, cm);
            p0 = pos(:, k);
            unh_a(:, k) = U(p0); same_a(:, k) = S(p0);
            occ = find(ids_new); pos(ids_new(occ), k+1) = occ;
            moved(:, k+1) = pos(:, k+1) ~= p0;
            W = W + ag.income - ag.params.move_cost * moved(:, k+1);
            wealth(:, k+1) = W; ids = ids_new;
        else
            [grid_flat, n_unhappy] = schelling_step(grid_flat, T, bc_mask, N);
        end
        iter = k; snapshots(:, k+1) = grid_flat(:); unh_ts(k+1) = n_unhappy;
        if n_unhappy == 0, break; end
    end
    final_unh = n_unhappy;
    snap_full = snapshots(:, 1:iter+1);
    unh_ts    = unh_ts(1:iter+1);
    Tlen      = size(snap_full, 2);
    if track
        [U, S] = agent_happiness(grid_flat, T, N);
        pf = pos(:, Tlen);
        unh_a(:, Tlen) = U(pf); same_a(:, Tlen) = S(pf);
        ag.pos = pos(:, 1:Tlen); ag.unhappy = unh_a(:, 1:Tlen);
        ag.same = same_a(:, 1:Tlen); ag.wealth = wealth(:, 1:Tlen);
        ag.moved = moved(:, 1:Tlen);
    end

    % --- transient window + modal modules ---
    t_end = select_transient(snap_full, final_unh, o.Kmax);
    snap_used = snap_full(:, 1:t_end);

    if o.modal
        warning('off','MATLAB:rankDeficientMatrix');
        ws = warning('off', 'MATLAB:nearlySingularMatrix');
        cu = onCleanup(@() warning(ws));

        R.pca   = m1_pca(snap_used);
        R.dmd   = m2_dmd(snap_used, o.r);
        R.mrdmd = m3_mrdmd(snap_used, o.r, o.Lmax, o.gamma, o.rho, o.admm_tol, o.admm_maxiter);
        R.kw    = m4_wavenumber(snap_full, N, o.kw);
        R.spod  = m5_spod(snap_used, o.nfft, o.fps);
        R.net   = m6_network(snap_full, N);
        R.xcorr = m7_xcorr(snap_full, bc_mask, N);

        clear cu  % restore warnings
    else
        R = struct();
        R.pca   = struct('sigma1', NaN, 'sum13', NaN);
        R.dmd   = struct('nfg', NaN, 'nbg', NaN);
        R.mrdmd = struct('nL1', NaN, 'nL2', NaN, 'nL3', NaN, 'spectral_gap', NaN);
        R.xcorr = struct('rg_zero_lag', NaN);
    end

    % --- AOT cube (Tlen x N x N) ---
    AOT = permute(reshape(snap_full, N, N, Tlen), [3 1 2]);

    % --- pack scalars (d_bar/Cws/Lseg intentionally excluded) ---
    results = struct();
    results.iters        = iter;
    results.unh          = final_unh;
    results.sigma1       = R.pca.sigma1;
    results.sum13        = R.pca.sum13;
    results.nfg          = R.dmd.nfg;
    results.nbg          = R.dmd.nbg;
    results.nL1          = R.mrdmd.nL1;
    results.nL2          = R.mrdmd.nL2;
    results.nL3          = R.mrdmd.nL3;
    results.rho_rg       = R.xcorr.rg_zero_lag;
    results.spectral_gap = R.mrdmd.spectral_gap;
    results.t_transient  = t_end;
    results.T            = T;
    results.seed         = o.seed;
    results.case         = char(o.Case);
    results.N            = N;
    results.R            = R;
    results.bc_mask      = double(bc_mask);
    results.unh_ts       = unh_ts;
    if track, results.agents = ag; end

    if o.save_snapshots
        results.AOT = AOT; results.X = snap_used;
    else
        results.AOT = []; results.X = [];
    end

    results.opts = struct('T',T,'case',char(o.Case),'density',o.density, ...
        'fps',o.fps,'gamma_sp',o.gamma,'gridSize',N,'maxIter',o.Kmax, ...
        'mr_levels',o.Lmax,'nfft',o.nfft,'outDir',char(o.outDir), ...
        'rank_r',o.r,'rngSeed',o.seed,'track_agents',track, ...
        'modal',logical(o.modal));
end

function schelling_master_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    res = schelling_master('case','donut','T',0.5,'N',20,'Kmax',40, ...
        'seed',42,'r',10,'Lmax',2,'nfft',8);
    assert(ndims(res.AOT) == 3 && isfield(res.R,'spod'));
    assert(~isfield(res,'d_bar') && ~isfield(res,'Cws'));
    end
end
