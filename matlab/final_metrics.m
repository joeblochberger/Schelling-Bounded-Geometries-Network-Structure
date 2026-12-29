function F = final_metrics(grid, Gc, src_seed)
%FINAL_METRICS  Final-state network measures of one lattice
%   F = FINAL_METRICS(grid, Gc, src_seed)
%   grid      N x N lattice, +1 red, -1 green, 0 empty, -0.5 immovable
%   Gc        CELL_GRAPH of the mask
%   src_seed  seed of the source sample for path length
%   F fields
%     kbar_C, comp_C     mean degree and component count of the mobile-cell graph
%     kbar_A, dens_A     mean degree and edge density of the contact graph
%     interface          mixed share of contact edges
%     assort             color assortativity of the contact graph
%     clust_X            transitivity of color subgraph X, R red or G green
%     ncomp_X, lcc_X     component count and largest-component share
%     csize_X            sum of squared component sizes over squared color count
%     path_X             mean shortest path in the largest component, at most 200 sampled sources
%     expo               mean mobile-cell graph distance from an agent to the nearest agent of the other color
%     expo_unreach       agents with no reachable agent of the other color
%     moran              Moran index of the color signal on the mobile-cell graph
    A = Gc.A;
    x = grid(Gc.cells);
    n = numel(x);
    gC = graph(A);
    F.kbar_C = nnz(A) / n;
    F.comp_C = max(conncomp(gC));

    occ = x ~= 0;
    [ei, ej] = find(triu(A));
    keep = occ(ei) & occ(ej);
    xi = x(ei(keep)); xj = x(ej(keep));
    nA = nnz(occ); E = numel(xi);
    F.kbar_A = 2 * E / nA;
    F.dens_A = E / (nA * (nA - 1) / 2);
    eRG = mean(xi ~= xj);
    eRR = mean(xi == 1 & xj == 1);
    eGG = mean(xi == -1 & xj == -1);
    F.interface = eRG;
    aR = eRR + eRG / 2; aG = eGG + eRG / 2;
    F.assort = (eRR + eGG - aR^2 - aG^2) / (1 - aR^2 - aG^2);

    rs = RandStream('mt19937ar', 'Seed', src_seed);
    tag = 'RG';
    for k = 1:2
        c = 3 - 2 * k;
        t = tag(k);
        nodes = find(x == c);
        g = graph(A(nodes, nodes));
        bins = conncomp(g);
        sz = accumarray(bins(:), 1);
        [~, ~, ~, F.(['clust_' t])] = network_stats_full(c * grid, Gc.N);
        F.(['ncomp_' t]) = numel(sz);
        F.(['lcc_' t]) = max(sz) / numel(nodes);
        F.(['csize_' t]) = sum(sz.^2) / numel(nodes)^2;
        [~, big] = max(sz);
        H = subgraph(g, find(bins == big));
        m = numnodes(H);
        src = 1:m;
        if m > 200, src = randperm(rs, m, 200); end
        D = distances(H, src);
        F.(['path_' t]) = sum(D(:)) / (numel(src) * (m - 1));
    end

    d = inf(n, 1);
    for c = [1 -1]
        tgt = find(x == -c);
        dd = distances(addedge(gC, repmat(n + 1, numel(tgt), 1), tgt, 1), n + 1);
        own = find(x == c);
        d(own) = dd(own) - 1;
    end
    da = d(occ);
    F.expo = mean(da(isfinite(da)));
    F.expo_unreach = nnz(~isfinite(da));

    z = x - mean(x);
    F.moran = n / nnz(A) * (z' * A * z) / (z' * z);
end
