function Gc = cell_graph(bc_mask)
%CELL_GRAPH  Toroidal Moore graph of the mobile cells of a mask
%   Gc = CELL_GRAPH(bc_mask)
%   Gc.cells  linear lattice index of each node, mobile cells in column-major order
%   Gc.node   N*N map from lattice index to node, 0 at immovable cells
%   Gc.A      sparse symmetric adjacency, both ends mobile
%   Gc.L      combinatorial Laplacian D - A
%   Gc.N      lattice edge length
    N = size(bc_mask, 1);
    cells = find(~bc_mask(:));
    n = numel(cells);
    node = zeros(N*N, 1);
    node(cells) = 1:n;
    [r, c] = ind2sub([N N], cells);
    I = cell(8, 1); J = cell(8, 1); k = 0;
    for di = -1:1
        for dj = -1:1
            if di == 0 && dj == 0, continue; end
            k = k + 1;
            nb = node(sub2ind([N N], mod(r - 1 + di, N) + 1, mod(c - 1 + dj, N) + 1));
            I{k} = find(nb > 0); J{k} = nb(nb > 0);
        end
    end
    A = sparse(vertcat(I{:}), vertcat(J{:}), 1, n, n);
    A = double(A > 0);
    A = A - spdiags(diag(A), 0, n, n);   % self-loops only when N <= 2
    Gc = struct('cells', cells, 'node', node, 'A', A, ...
        'L', spdiags(full(sum(A, 2)), 0, n, n) - A, 'N', N);
end
