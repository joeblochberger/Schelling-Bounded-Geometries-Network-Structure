function [mask, info] = sweep_mask(kind, val, seed)
%SWEEP_MASK  Immovable-cell masks of the P2 density and topology sweeps
%   [mask, info] = SWEEP_MASK(kind, val, seed), 50 x 50 logical mask
%   kind 'density'    val target fraction, the 16 PeriodicCells rings thickened or thinned
%   kind 'random', 'clustered', 'lined', 'fractal', 'biased'   val immovable count
%   seed  mask seed, separate from simulation seeds
%   info  count, frac, comp_C and kbar_C of the mobile-cell graph
    N = 50;
    rs = RandStream('mt19937ar', 'Seed', seed);
    switch kind
        case 'density',   mask = ring_mask(load_case_mask('cells', N), val, rs);
        case 'random',    mask = false(N); mask(randperm(rs, N * N, val)) = true;
        case 'clustered', mask = clustered_mask(N, val, rs);
        case 'lined',     mask = lined_mask(N, val, rs);
        case 'fractal',   mask = dla_mask(N, val, rs);
        case 'biased',    mask = biased_mask(N, val, rs);
        otherwise, error('sweep_mask:kind', 'Unknown kind ''%s''.', kind);
    end
    Gc = cell_graph(mask);
    info = struct('count', nnz(mask), 'frac', nnz(mask) / N^2, ...
        'comp_C', max(conncomp(graph(Gc.A))), 'kbar_C', nnz(Gc.A) / numel(Gc.cells));
end

function mask = ring_mask(base, f, rs)
% layers by Chebyshev distance d from each ring center, PeriodicCells wall at d 3 and 4
    N = size(base, 1);
    Gw = cell_graph(~base);
    bins = conncomp(graph(Gw.A));
    [r, c] = ind2sub([N N], Gw.cells);
    nR = max(bins);
    C = max(round(f * N^2), 8 * nR);
    cnt = floor(C / nR) * ones(1, nR);
    up = randperm(rs, nR, C - sum(cnt));
    cnt(up) = cnt(up) + 1;
    if any(cnt > 80), error('sweep_mask:dense', 'Fraction %.3f exceeds 16 rings of 80 cells.', f); end
    [R, Cc] = ndgrid(1:N, 1:N);
    mask = false(N);
    for k = 1:nR
        rc = (min(r(bins == k)) + max(r(bins == k))) / 2;
        cc = (min(c(bins == k)) + max(c(bins == k))) / 2;
        assert(rc == round(rc) && cc == round(cc) && min(rc, cc) > 4 && max(rc, cc) <= N - 4, ...
            'sweep_mask:center', 'Ring %d center off grid.', k);
        d = max(abs(R - rc), abs(Cc - cc));
        corner = abs(R - rc) == abs(Cc - cc);
        n = cnt(k);
        if n < 16, core = 1; add = 2;
        elseif n < 24, core = 2; add = 3;
        elseif n <= 56, core = 3; add = 4;
        elseif n <= 72, core = [3 4]; add = 2;
        else, core = [2 3 4]; add = 1;
        end
        in = ismember(d, core);
        L = find(d == add);
        [~, o] = sort(rand(rs, numel(L), 1) + corner(L));  % corners last
        mask(in) = true;
        mask(L(o(1:n - nnz(in)))) = true;
    end
end

function mask = clustered_mask(N, C, rs)
% filled squares of side 2 to 6, one free cell between squares, last square trimmed
    mask = false(N);
    tries = 0;
    while nnz(mask) < C
        tries = tries + 1;
        if tries > 1e6, error('sweep_mask:jammed', 'Clustered mask jammed at %d cells.', nnz(mask)); end
        s = randi(rs, [2 6]);
        hr = mod(randi(rs, N) - 2 + (0:s + 1), N) + 1;
        hc = mod(randi(rs, N) - 2 + (0:s + 1), N) + 1;
        if any(mask(hr, hc), 'all'), continue; end
        [fr, fc] = ndgrid(hr(2:end - 1), hc(2:end - 1));
        idx = sub2ind([N N], fr(:), fc(:));
        mask(idx(1:min(end, C - nnz(mask)))) = true;
    end
end

function mask = lined_mask(N, C, rs)
% one-cell walls on every third row, one door per wall, remaining doors anywhere on the walls
    rows = 1:3:N;
    mask = false(N);
    mask(rows, :) = true;
    nd = nnz(mask) - C;
    if nd < numel(rows), error('sweep_mask:lined', 'Count %d leaves fewer doors than walls.', C); end
    mask(sub2ind([N N], rows, randi(rs, N, 1, numel(rows)))) = false;
    w = find(mask);
    mask(w(randperm(rs, numel(w), nd - numel(rows)))) = false;
end

function mask = dla_mask(N, C, rs)
% diffusion-limited aggregation on the torus from the central cell, Moore steps and sticking
    off = [-1 -1; -1 0; -1 1; 0 -1; 0 1; 1 -1; 1 0; 1 1];
    mask = false(N);
    near = false(N);
    r = N / 2; c = N / 2;
    while true
        mask(r, c) = true;
        near(sub2ind([N N], mod(r - 1 + off(:, 1), N) + 1, mod(c - 1 + off(:, 2), N) + 1)) = true;
        if nnz(mask) >= C, break; end
        free = find(~mask);
        [r, c] = ind2sub([N N], free(randi(rs, numel(free))));
        while ~near(r, c)
            m = randi(rs, 8);
            r = mod(r - 1 + off(m, 1), N) + 1;
            c = mod(c - 1 + off(m, 2), N) + 1;
        end
    end
end

function mask = biased_mask(N, C, rs)
% weighted draw without replacement, weight equal to column index
    [~, col] = ndgrid(1:N, 1:N);
    key = rand(rs, N, N) .^ (1 ./ col);
    [~, o] = sort(key(:), 'descend');
    mask = false(N);
    mask(o(1:C)) = true;
end
