function idx = torus_window(c, br, N)
%TORUS_WINDOW  Indices c-br..c+br wrapped onto 1..N
%   idx = TORUS_WINDOW(c, br, N), one lattice dimension
    idx = mod((c-br:c+br) - 1, N) + 1;
end
