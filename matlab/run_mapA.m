function run_mapA(varargin)
%RUN_MAPA  Main tolerance ensemble on the mask traced from 1941 Map A
%   RUN_MAPA(...) runs RUN_FINAL_METRICS with its default tolerances and seeds
%
%   OPTIONS (name-value)
%     'Kmax'    (1000)
%     'outdir'  (<project>/results/final_metrics_mapA_k1000_s30_2026-12-25)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    res = fullfile(fileparts(here), 'results');
    p = inputParser;
    addParameter(p, 'Kmax', 1000, @isscalar);
    addParameter(p, 'outdir', fullfile(res, 'final_metrics_mapA_k1000_s30_2026-12-25'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    S = load(fullfile(res, 'mask_mapA_2026-11-11', 'mask_mapA.mat'), 'BmoreMapA1941');
    run_final_metrics('mapA', logical(S.BmoreMapA1941), 'Kmax', o.Kmax, 'outdir', o.outdir);
end
