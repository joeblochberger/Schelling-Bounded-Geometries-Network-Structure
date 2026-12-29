function [E, mixed, ei, ej] = edge_states(Gc, X)
%EDGE_STATES  Colored adjacency of a cell graph
%   [E, mixed, ei, ej] = EDGE_STATES(Gc, X), Gc from CELL_GRAPH
%   X       n x Tf node signals, +1 red, -1 green, 0 empty
%   E       edges x Tf, x_i*x_j: +1 same color, -1 mixed, 0 with an empty end
%   mixed   1 x Tf mixed share of edges with both ends occupied
%   ei, ej  end nodes of each edge, i < j
    [ei, ej] = find(triu(Gc.A));
    E = X(ei, :) .* X(ej, :);
    mixed = sum(E < 0, 1) ./ sum(E ~= 0, 1);
end
