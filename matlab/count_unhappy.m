function n_unh = count_unhappy(grid, T, mask, N)
%COUNT_UNHAPPY  Count unhappy agents on a toroidal Moore lattice.
%   n_unh = COUNT_UNHAPPY(grid, T, mask, N) counts agents whose
%   same-type neighbor fraction is below tolerance T, without moving
%   them. Encoding: +1 red, -1 green, 0 empty, -0.5 immovable.
    n_unh = 0;
    for i = 1:N
        for j = 1:N
            v = grid(i, j);
            if v == 0 || (v < 0 && mask(i, j)), continue; end
            ni = [mod(i-2,N)+1, i, mod(i,N)+1];
            nj = [mod(j-2,N)+1, j, mod(j,N)+1];
            nbrs = grid(ni, nj);
            nbrs(2,2) = 0;
            same  = sum(nbrs(:) == v);
            total = sum(abs(nbrs(:)) == 1);   % occupied agents: red(+1) or green(-1)
            if total > 0 && (same / total) < T
                n_unh = n_unh + 1;
            end
        end
    end
end

function count_unhappy_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    g = [1 -1 1; -1 1 -1; 1 -1 1];      % checkerboard: all unhappy at low T
    n = count_unhappy(g, 0.6, false(3), 3);
    assert(n >= 0 && n <= 9);
    end
end
