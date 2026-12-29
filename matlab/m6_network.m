function R_net = m6_network(snap_full, N)
%M6_NETWORK  Per-frame red-agent network statistics time series.
%   R_net = M6_NETWORK(snap_full, N) computes, for every column (frame)
%   of the (n_cells x Tlen) record, the mean and maximum red-agent
%   degree and the Watts-Strogatz clustering coefficient on the toroidal
%   Moore graph. Returns a struct with:
%     deg_mean   (1 x Tlen) mean red degree per frame
%     deg_max    (1 x Tlen) max red degree per frame
%     Cws        (1 x Tlen) clustering coefficient per frame
%     deg_grids  {1 x Tlen} cell of NxN per-frame degree maps
%
%   See also NETWORK_STATS_FULL.
    Tlen = size(snap_full, 2);
    deg_mean = zeros(1, Tlen);
    deg_max  = zeros(1, Tlen);
    Cws      = zeros(1, Tlen);
    deg_grids = cell(1, Tlen);
    for t = 1:Tlen
        g = reshape(snap_full(:, t), N, N);
        [dm, dg, dmx, cw] = network_stats_full(g, N);
        deg_mean(t)  = dm;  deg_max(t) = dmx;
        Cws(t)       = cw;  deg_grids{t} = dg;
    end
    R_net = struct('deg_mean',deg_mean,'deg_max',deg_max,'Cws',Cws, ...
        'deg_grids',{deg_grids});
end

function m6_network_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    rng(0); N = 10; snap = sign(randn(N*N, 5));
    R = m6_network(snap, N);
    assert(numel(R.deg_mean) == 5 && numel(R.deg_grids) == 5);
    end
end
