function [unhappy, same] = agent_happiness(grid, T, N)
%AGENT_HAPPINESS  Unhappy flags and same-type neighbor fractions on a lattice
%   [unhappy, same] = AGENT_HAPPINESS(grid, T, N)
%   grid     NxN lattice, +1 red, -1 green, 0 empty, -0.5 immovable
%   T        tolerance, unhappy when same-type fraction < T
%   unhappy  NxN logical, rule of SCHELLING_STEP on the toroidal Moore neighborhood
%   same     NxN same-type fraction among occupied neighbors, NaN at
%            non-agent cells and at agents with no occupied neighbor
    red = double(grid == 1);
    grn = double(grid == -1);
    nr = zeros(N, N); ng = zeros(N, N);
    for di = -1:1
        for dj = -1:1
            if di == 0 && dj == 0, continue; end
            nr = nr + circshift(red, [di dj]);
            ng = ng + circshift(grn, [di dj]);
        end
    end
    occ = nr + ng;
    s = nr .* red + ng .* grn;
    has = (red + grn) > 0 & occ > 0;
    same = nan(N, N);
    same(has) = s(has) ./ occ(has);
    unhappy = false(N, N);
    unhappy(has) = same(has) < T;
end
