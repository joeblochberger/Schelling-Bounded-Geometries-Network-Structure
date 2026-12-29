function run_sweeps(varargin)
%RUN_SWEEPS  Density and topology sweeps of P2
%   RUN_SWEEPS(...) builds 10 density masks (0.05 to 0.50) and 5 topology
%   masks of 832 cells, writes masks.mat and masks.csv, then runs
%   RUN_FINAL_METRICS on each mask with its defaults
%
%   OPTIONS (name-value)
%     'mask_seed'  (1)
%     'outdir'     (<project>/results/sweeps)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'mask_seed', 1, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'results', 'sweeps'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    o.outdir = to_abs(o.outdir);
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    f = (1:10) * 0.05;
    topo = {'random', 'clustered', 'lined', 'fractal', 'biased'};
    names = [arrayfun(@(v) sprintf('density_%02d', v), round(100 * f), 'UniformOutput', false), topo];
    kinds = [repmat({'density'}, 1, numel(f)), topo];
    vals = [f, repmat(832, 1, numel(topo))];
    masks = cell(1, numel(names));
    info = cell(numel(names), 1);
    for i = 1:numel(names)
        [masks{i}, info{i}] = sweep_mask(kinds{i}, vals(i), o.mask_seed);
    end
    I = [table(names', kinds', vals', 'VariableNames', {'mask', 'kind', 'target'}), struct2table([info{:}]')];
    writetable(I, fullfile(o.outdir, 'masks.csv'));
    mask_seed = o.mask_seed;
    save(fullfile(o.outdir, 'masks.mat'), 'masks', 'names', 'kinds', 'vals', 'mask_seed');
    for i = 1:numel(names)
        run_final_metrics(names{i}, masks{i}, 'outdir', o.outdir);
    end
end
