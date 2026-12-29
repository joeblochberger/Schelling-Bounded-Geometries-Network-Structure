function [dR, dG] = bnm_rates(rR, rG, aR, aG)
%BNM_RATES  Block-neighborhood rates d rho_R/dt and d rho_G/dt
%   [dR, dG] = BNM_RATES(rR, rG, aR, aG), elementwise
%     dR = c_R - rR,  c_R = max(0, 1 - rG/(aR*rR))
%     dG = c_G - rG,  c_G = max(0, 1 - rR/(aG*rG))
%   c   share of a color pool with tolerance, uniform on [0, a], at or
%       above the other-to-own ratio
%   empty color: c = 1 with the other color absent, c = 0 with it present
%   model in BNM_PORTRAIT
    dR = local_content(rG, rR, aR) - rR;
    dG = local_content(rR, rG, aG) - rG;
end

function c = local_content(other, own, a)
    c = zeros(size(own));
    pos = own > 0;
    c(pos) = max(0, 1 - other(pos) ./ (a * own(pos)));
    c(other == 0) = 1;
end
