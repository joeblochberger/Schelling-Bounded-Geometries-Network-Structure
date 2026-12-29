function [pass, R] = check_final_metrics()
%CHECK_FINAL_METRICS  Verification of FINAL_METRICS and SWEEP_MASK
%   [pass, R] = CHECK_FINAL_METRICS()
%     F1  FINAL_METRICS equal to loop implementations on 20 random 10 x 10
%         lattices with random masks
%     F2  closed-form values on a full lattice split into two color halves
%     F3  density mask at 832 cells equal to the PeriodicCells mask, seeds 1 to 3
%     F4  density masks 0.05 to 0.50, count max(round(f*2500), 128), 16 walls,
%         17 mobile-cell components
%     F5  topology masks of 832 cells, equal under a repeated seed, lined mask
%         one mobile-cell component
%   R       table of check and result
    here = fileparts(mfilename('fullpath')); addpath(here);
    ok = true(1, 5);

    rs = RandStream('mt19937ar', 'Seed', 11);
    N = 10;
    for t = 1:20
        mask = rand(rs, N) < 0.15;
        grid = zeros(N); grid(mask) = -0.5;
        free = find(~mask);
        u = rand(rs, numel(free), 1);
        grid(free(u < 0.4)) = 1;
        grid(free(u >= 0.4 & u < 0.8)) = -1;
        F = final_metrics(grid, cell_graph(mask), t);
        Fn = loop_metrics(grid, mask);
        for f = fieldnames(Fn)'
            ok(1) = ok(1) && any(near(F.(f{1}), Fn.(f{1})));
        end
    end

    grid = -ones(N); grid(:, 1:5) = 1;
    F = final_metrics(grid, cell_graph(false(N)), 1);
    ok(2) = near(F.interface, 0.15) && near(F.assort, 0.7) && near(F.moran, 0.7) && ...
        near(F.expo, 1.8) && F.expo_unreach == 0 && F.kbar_A == 8 && F.comp_C == 1 && ...
        F.ncomp_R == 1 && F.lcc_R == 1 && F.csize_R == 1;

    base = load_case_mask('cells', 50);
    for s = 1:3
        ok(3) = ok(3) && isequal(sweep_mask('density', 832 / 2500, s), base);
    end

    for f = (1:10) * 0.05
        [m, info] = sweep_mask('density', f, 1);
        walls = max(conncomp(graph(cell_graph(~m).A)));
        ok(4) = ok(4) && info.count == max(round(f * 2500), 128) && walls == 16 && info.comp_C == 17;
    end

    for kind = {'random', 'clustered', 'lined', 'fractal', 'biased'}
        [m1, info] = sweep_mask(kind{1}, 832, 5);
        ok(5) = ok(5) && info.count == 832 && isequal(m1, sweep_mask(kind{1}, 832, 5));
        if strcmp(kind{1}, 'lined'), ok(5) = ok(5) && info.comp_C == 1; end
    end

    names = arrayfun(@(k) sprintf('F%d', k), 1:5, 'UniformOutput', false);
    res = repmat({'pass'}, 1, 5); res(~ok) = {'FAIL'};
    R = table(names', res', 'VariableNames', {'check', 'result'});
    disp(R);
    pass = all(ok);
end

function t = near(a, b)
    t = (isnan(a) & isnan(b)) | abs(a - b) < 1e-10;
end

function F = loop_metrics(grid, mask)
% per-node loops on an adjacency built cell by cell, path over every tied largest component
    N = size(grid, 1);
    cells = find(~mask); n = numel(cells);
    node = zeros(N * N, 1); node(cells) = 1:n;
    Adj = false(n);
    for a = 1:n
        [r, c] = ind2sub([N N], cells(a));
        for dr = -1:1
            for dc = -1:1
                b = node(sub2ind([N N], mod(r - 1 + dr, N) + 1, mod(c - 1 + dc, N) + 1));
                if b > 0 && b ~= a, Adj(a, b) = true; end
            end
        end
    end
    x = grid(cells);
    F.kbar_C = nnz(Adj) / n;
    F.comp_C = max(labels(Adj));

    E = 0; mix = 0; rr = 0; gg = 0;
    for a = 1:n
        for b = a + 1:n
            if Adj(a, b) && x(a) ~= 0 && x(b) ~= 0
                E = E + 1;
                mix = mix + (x(a) ~= x(b));
                rr = rr + (x(a) == 1 && x(b) == 1);
                gg = gg + (x(a) == -1 && x(b) == -1);
            end
        end
    end
    nA = nnz(x);
    F.kbar_A = 2 * E / nA;
    F.dens_A = E / (nA * (nA - 1) / 2);
    F.interface = mix / E;
    aR = rr / E + mix / E / 2; aG = gg / E + mix / E / 2;
    F.assort = ((rr + gg) / E - aR^2 - aG^2) / (1 - aR^2 - aG^2);

    tag = 'RG';
    for k = 1:2
        idx = find(x == 3 - 2 * k);
        Ac = Adj(idx, idx);
        tri = 0; trip = 0;
        for v = 1:numel(idx)
            nb = find(Ac(v, :));
            trip = trip + numel(nb) * (numel(nb) - 1) / 2;
            for i = 1:numel(nb)
                for j = i + 1:numel(nb)
                    tri = tri + Ac(nb(i), nb(j));
                end
            end
        end
        if trip > 0, cl = tri / trip; else, cl = 0; end
        lab = labels(Ac);
        sz = accumarray(lab, 1);
        F.(['clust_' tag(k)]) = cl;
        F.(['ncomp_' tag(k)]) = numel(sz);
        F.(['lcc_' tag(k)]) = max(sz) / numel(idx);
        F.(['csize_' tag(k)]) = sum(sz.^2) / numel(idx)^2;
        ties = find(sz == max(sz));
        pv = zeros(size(ties));
        for q = 1:numel(ties)
            mem = find(lab == ties(q));
            tot = 0;
            for s = mem'
                d = bfs(Ac, s);
                tot = tot + sum(d(mem));
            end
            pv(q) = tot / (numel(mem) * (numel(mem) - 1));
        end
        F.(['path_' tag(k)]) = pv;
    end

    occ = find(x ~= 0);
    dmin = inf(numel(occ), 1);
    for i = 1:numel(occ)
        d = bfs(Adj, occ(i));
        dmin(i) = min(d(x == -x(occ(i))));
    end
    F.expo = mean(dmin(isfinite(dmin)));
    F.expo_unreach = nnz(~isfinite(dmin));

    z = x - mean(x);
    num = 0;
    for a = 1:n
        for b = find(Adj(a, :))
            num = num + z(a) * z(b);
        end
    end
    F.moran = n / nnz(Adj) * num / sum(z.^2);
end

function lab = labels(Adj)
    n = size(Adj, 1);
    lab = zeros(n, 1); k = 0;
    for v = 1:n
        if lab(v) == 0
            k = k + 1;
            lab(isfinite(bfs(Adj, v))) = k;
        end
    end
end

function d = bfs(Adj, s)
    n = size(Adj, 1);
    d = inf(n, 1); d(s) = 0;
    queue = s; head = 1;
    while head <= numel(queue)
        v = queue(head); head = head + 1;
        for w = find(Adj(v, :))
            if isinf(d(w))
                d(w) = d(v) + 1;
                queue(end + 1) = w; %#ok<AGROW>
            end
        end
    end
end
