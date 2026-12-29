function [px, py] = bnm_inaccessible_polygon(rho_max)
%BNM_INACCESSIBLE_POLYGON  Vertices of {rho_R + rho_G > rho_max} in the unit square
%   [px, py] = BNM_INACCESSIBLE_POLYGON(rho_max)
%   counterclockwise vertices (rho_max,0), (1,0), (1,1), (0,1), (0,rho_max)
%   enclosed area 1 - rho_max^2/2
    rm = min(max(rho_max, 0), 1);
    px = [rm 1 1 0 0];
    py = [0 0 1 1 rm];
end
