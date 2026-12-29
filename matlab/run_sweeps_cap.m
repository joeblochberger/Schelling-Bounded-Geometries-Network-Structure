function run_sweeps_cap(idx, varargin)
%RUN_SWEEPS_CAP  Rerun saved sweep masks near the 3/4 step at a larger cap
%   RUN_SWEEPS_CAP(idx, ...) runs RUN_FINAL_METRICS on masks idx of the saved
%   density and topology sweep
%
%   OPTIONS (name-value)
%     'src'     (<project>/results/sweeps_k1000_s30_2026-11-03/masks.mat)
%     'outdir'  (<project>/results/sweeps_k10000_s30_2026-12-25)
%     'T_vals'  ([0.70 0.75 0.76])
%     'Kmax'    (10000)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    res = fullfile(fileparts(here), 'results');
    p = inputParser;
    addParameter(p, 'src', fullfile(res, 'sweeps_k1000_s30_2026-11-03', 'masks.mat'), @ischar);
    addParameter(p, 'outdir', fullfile(res, 'sweeps_k10000_s30_2026-12-25'), @ischar);
    addParameter(p, 'T_vals', [0.70 0.75 0.76], @isnumeric);
    addParameter(p, 'Kmax', 10000, @isscalar);
    parse(p, varargin{:});
    o = p.Results;
    S = load(o.src, 'masks', 'names');
    for i = idx(:)'
        run_final_metrics(S.names{i}, S.masks{i}, 'T_vals', o.T_vals, ...
            'Kmax', o.Kmax, 'repeats', 1, 'outdir', o.outdir);
    end
end
