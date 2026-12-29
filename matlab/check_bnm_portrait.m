function [pass, R] = check_bnm_portrait(rundir)
%CHECK_BNM_PORTRAIT  Verification of the phase-portrait geometry and data
%   [pass, R] = CHECK_BNM_PORTRAIT(rundir)
%     P1  inaccessible polygon area 1 - rho_max^2/2, and 20000 random points
%         inside exactly when rho_R + rho_G > rho_max
%     P2  BNM_RATES zero on the red and green nullclines
%     P3  red rate positive below the red nullcline, negative above
%     P4  fixed points at (1,0) and (0,1), none at (0,0), symmetric
%         interior crossing 1 - 1/alpha a fixed point
%     P5  default nullclines crossing inside the square only for T < 2/3
%     P6  drawn polygon, boundary, threshold slopes k and 1/k, eight
%         legend entries, stop marker at the last sample
%     P7  BNM_BLOCK densities on a hand-built lattice
%     P8  saved focal and tile trajectories within rho_R + rho_G <= rho_max
%   rundir  default <release>/mask_portraits, P8 skipped without run files
%   R       table of check and result
    here = fileparts(mfilename('fullpath')); addpath(here);
    if nargin < 1 || isempty(rundir), rundir = fullfile(fileparts(here), 'mask_portraits'); end
    ok = true(1, 8);
    rng(7);

    for rm = [0 0.5 0.793 1]
        [px, py] = bnm_inaccessible_polygon(rm);
        P = rand(20000, 2);
        inside = inpolygon(P(:, 1), P(:, 2), px, py);
        ok(1) = ok(1) && abs(polyarea(px, py) - (1 - rm^2/2)) < 1e-12 && ...
            isequal(inside, sum(P, 2) > rm);
    end

    for T = [0.3 0.5 0.7]
        a = 2 * (1 - T) / T;
        r = linspace(0.01, 0.99, 99);
        g = a * r .* (1 - r);
        on = g ./ (a * r) < 1;
        [dR, ~] = bnm_rates(r(on), g(on), a, a);
        [~, dG] = bnm_rates(g(on), r(on), a, a);
        ok(2) = ok(2) && max(abs([dR dG])) < 1e-12;
        [dRb, ~] = bnm_rates(r(on), 0.9 * g(on), a, a);
        [dRa, ~] = bnm_rates(r(on), 1.1 * g(on) + 1e-3, a, a);
        ok(3) = ok(3) && all(dRb > 0) && all(dRa < 0);

        [c1, c2] = bnm_rates([1 0], [0 1], a, a);
        [z1, ~] = bnm_rates(0, 0, a, a);
        ok(4) = ok(4) && all([c1 c2] == 0) && z1 == 1;
        if a > 1
            e = 1 - 1 / a;
            [u, v] = bnm_rates(e, e, a, a);
            ok(4) = ok(4) && abs(u) < 1e-12 && abs(v) < 1e-12;
        end
    end
    for T = 0.05:0.05:0.95
        a = 2 * (1 - T) / T;
        r = linspace(1e-3, 1 - 1e-3, 999);
        cross = any(a * r .* (1 - r) >= r);
        ok(5) = ok(5) && (cross == (T < 2/3));
    end

    f = figure('Visible', 'off'); cf = onCleanup(@() close(f));
    for T = [0.3 0.5 0.7]
        ax = axes('Parent', f); k = (1 - T) / T;
        x = linspace(0.47, 0.8, 40); y = linspace(0.47, 0.1, 40);
        h = bnm_portrait(ax, x, y, 0.793, T, 'tIdx', 0:39);
        [px, py] = bnm_inaccessible_polygon(0.793);
        sR = diff(h.thr_R.YData) / diff(h.thr_R.XData);
        sG = diff(h.thr_G.YData) / diff(h.thr_G.XData);
        ok(6) = ok(6) && isequal(h.inacc.Vertices, [px' py']) && ...
            isequal(h.boundary.XData, [0.793 0]) && isequal(h.boundary.YData, [0 0.793]) && ...
            abs(sR - k) < 1e-12 && abs(sG - 1 / k) < 1e-9 && numel(h.legend.String) == 8 && ...
            h.stop.XData == x(end) && h.stop.YData == y(end) && strcmp(h.legend.String{end}, 'Stop, t = 39');
        delete(ax);
    end

    gl = zeros(4); gl(1, 1) = 1; gl(2, 2) = -1; m = false(4); m(1, 2) = true; gl(m) = -0.5;
    B = bnm_block(gl(:), 4, m, 1:2, 1:2);
    B2 = bnm_block(gl(:), 4, m, [4 1], [4 1]);
    ok(7) = B.rhoR == 0.25 && B.rhoG == 0.25 && B.rho_max == 0.75 && B2.rhoR == 0.25 && B2.rho_max == 1;

    fl = dir(fullfile(rundir, '*', '*_run.mat'));
    nchk = 0;
    for i = 1:numel(fl)
        S = load(fullfile(fl(i).folder, fl(i).name), 'Bf', 'Bt');
        BB = [{S.Bf}, S.Bt(:)'];
        for j = 1:numel(BB)
            ok(8) = ok(8) && all(BB{j}.rhoR + BB{j}.rhoG <= BB{j}.rho_max + 1e-12);
            nchk = nchk + 1;
        end
    end
    names = arrayfun(@(k) sprintf('P%d', k), 1:8, 'UniformOutput', false);
    res = repmat({'pass'}, 1, 8); res(~ok) = {'FAIL'};
    if nchk == 0, res{8} = 'skipped, no run files'; end
    R = table(names', res', 'VariableNames', {'check', 'result'});
    disp(R);
    fprintf('check_bnm_portrait: %d blocks checked in P8\n', nchk);
    pass = all(ok);
end
