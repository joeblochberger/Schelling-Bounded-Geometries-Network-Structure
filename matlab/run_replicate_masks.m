function run_replicate_masks(varargin)
%RUN_REPLICATE_MASKS  Replicate masks of the P2 topology arrangements
%   RUN_REPLICATE_MASKS(...) builds one mask per arrangement and mask seed
%   with SWEEP_MASK, then runs RUN_FINAL_METRICS on it
%   outdir/final_<kind>_m<NN>.csv  one file per mask, existing files skipped
%
%   OPTIONS (name-value)
%     'kinds'       ({'random','clustered','lined','fractal','biased'})
%     'mask_seeds'  (1:20), mask seed 1 is the published mask
%     'T_vals'      ([0.50 0.70 0.75 0.76])
%     'seeds'       (1:10)
%     'repeats'     identical-seed executions (3)
%     'Kmax'        (1000)
%     'count'       immovable cells per mask (832)
%     'outdir'      (<project>/results/replicate_masks)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'kinds', {'random', 'clustered', 'lined', 'fractal', 'biased'}, @iscellstr);
    addParameter(p, 'mask_seeds', 1:20, @isnumeric);
    addParameter(p, 'T_vals', [0.50 0.70 0.75 0.76], @isnumeric);
    addParameter(p, 'seeds', 1:10, @isnumeric);
    addParameter(p, 'repeats', 3, @isscalar);
    addParameter(p, 'Kmax', 1000, @isscalar);
    addParameter(p, 'count', 832, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'results', 'replicate_masks'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    o.outdir = to_abs(o.outdir);
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    for ms = o.mask_seeds(:)'
        for k = 1:numel(o.kinds)
            name = sprintf('%s_m%02d', o.kinds{k}, ms);
            if exist(fullfile(o.outdir, ['final_' name '.csv']), 'file'), continue; end
            [mask, info] = sweep_mask(o.kinds{k}, o.count, ms);
            assert(info.count == o.count, 'run_replicate_masks:count', '%s holds %d cells.', name, info.count);
            run_final_metrics(name, mask, 'T_vals', o.T_vals, 'seeds', o.seeds, ...
                'repeats', o.repeats, 'Kmax', o.Kmax, 'outdir', o.outdir);
        end
    end
end
