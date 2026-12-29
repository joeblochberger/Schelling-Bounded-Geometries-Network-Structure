function h = bnm_portrait(ax, rhoR, rhoG, rho_max, T, varargin)
%BNM_PORTRAIT  Block-neighborhood phase portrait with a measured trajectory
%   h = BNM_PORTRAIT(ax, rhoR, rhoG, rho_max, T, ...), handles in h
%   x axis red block density rho_R, y axis green block density rho_G
%     red nullcline            rho_G = alpha_R*rho_R*(1 - rho_R)
%     green nullcline          rho_R = alpha_G*rho_G*(1 - rho_G)
%     inaccessible region      rho_R + rho_G > rho_max, shaded
%     maximum mobile boundary  rho_R + rho_G = rho_max, dashed
%     red unhappy threshold    rho_G = k*rho_R, k = (1-T)/T, red unhappy above
%     green unhappy threshold  rho_R = k*rho_G, green unhappy to the right
%     flow arrows              BNM_RATES, accessible region only
%     trajectory               (rhoR(t), rhoG(t)) colored by time step,
%                              circle at start, square at stop
%
%   Block-neighborhood model
%     red tolerance     largest accepted green-to-red ratio, uniform on [0, alpha_R]
%     red pool          block capacity
%     content share     c_R = max(0, 1 - rho_G/(alpha_R*rho_R)), c_G alike
%     rates             d rho_R/dt = c_R - rho_R,  d rho_G/dt = c_G - rho_G
%     red nullcline     d rho_R/dt = 0 with c_R > 0
%     lattice link      tolerance T accepts a ratio up to k = (1-T)/T
%     default alpha     2k, uniform-spread mean equal to k
%     crossing          inside the unit square only for T < 2/3
%     thresholds        lattice rule on block densities, mean-field
%                       stand-in for the 3x3 Moore neighborhood
%
%   OPTIONS (name-value)
%     'alpha_R','alpha_G'  tolerance spread maxima       (2*(1-T)/T)
%     'tIdx'      time step of each sample               (0:numel(rhoR)-1)
%     'upto'      draw samples 1..upto (movie frames)    (numel(rhoR))
%     'arrows'    draw flow arrows                       (true)
%     'legend'    draw the legend                        (true)
%     'colorbar'  draw the time-step colorbar            (true)
%     'darkBG'    dark axes                              (false)
%     'title'     title string, '' for automatic         ('')
%     'fontSize'  axes font size                         (10)
%
%   See also BNM_PORTRAIT_UPDATE, BNM_BLOCK, BNM_RATES, RUN_MASK_PORTRAITS,
%   CHECK_BNM_PORTRAIT.
    n = numel(rhoR);
    k = (1 - T) / max(T, eps);
    ip = inputParser;
    addParameter(ip, 'alpha_R', [], @(x) isempty(x) || isscalar(x));
    addParameter(ip, 'alpha_G', [], @(x) isempty(x) || isscalar(x));
    addParameter(ip, 'tIdx', 0:n-1, @isnumeric);
    addParameter(ip, 'upto', n, @isscalar);
    addParameter(ip, 'arrows', true);
    addParameter(ip, 'legend', true);
    addParameter(ip, 'colorbar', true);
    addParameter(ip, 'darkBG', false);
    addParameter(ip, 'title', '', @ischar);
    addParameter(ip, 'fontSize', 10, @isscalar);
    parse(ip, varargin{:});
    o = ip.Results;
    if isempty(o.alpha_R), o.alpha_R = 2 * k; end
    if isempty(o.alpha_G), o.alpha_G = 2 * k; end
    t = double(o.tIdx(:)');

    cla(ax); hold(ax, 'on');
    fg = [0 0 0]; if o.darkBG, fg = [1 1 1]; end
    h = struct();

    [px, py] = bnm_inaccessible_polygon(rho_max);
    h.inacc = fill(ax, px, py, [0.55 0.58 0.80], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    h.boundary = plot(ax, [rho_max 0], [0 rho_max], '--', 'Color', [0.25 0.30 0.75], 'LineWidth', 1.4);

    if o.arrows
        [GX, GY] = meshgrid(linspace(0.04, 0.96, 13));
        keep = GX + GY < rho_max;
        [U, V] = bnm_rates(GX(keep), GY(keep), o.alpha_R, o.alpha_G);
        L = hypot(U, V); L(L == 0) = 1;
        s = 0.045;
        h.arrows = quiver(ax, GX(keep), GY(keep), s * U ./ L, s * V ./ L, 0, ...
            'Color', [0.6 0.6 0.6], 'LineWidth', 0.5, 'MaxHeadSize', 0.6);
    end

    rr = linspace(0, 1, 401);
    h.null_R = plot(ax, rr, o.alpha_R * rr .* (1 - rr), '-', 'Color', [0.80 0.15 0.15], 'LineWidth', 2);
    h.null_G = plot(ax, o.alpha_G * rr .* (1 - rr), rr, '-', 'Color', [0.10 0.55 0.20], 'LineWidth', 2);

    if T > 0
        e = min(1, 1 / max(k, eps));
        h.thr_R = plot(ax, [0 e], [0 k * e], ':', 'Color', [0.80 0.15 0.15], 'LineWidth', 1.8);
        h.thr_G = plot(ax, [0 k * e], [0 e], '-.', 'Color', [0.10 0.55 0.20], 'LineWidth', 1.4);
    end

    cmap = parula(256);
    tl = [t(1) t(end)]; if tl(2) <= tl(1), tl(2) = tl(1) + 1; end
    h.traj = patch(ax, 'XData', [rhoR(1); NaN], 'YData', [rhoG(1); NaN], ...
        'CData', [t(1); NaN], 'EdgeColor', 'interp', 'FaceColor', 'none', 'LineWidth', 2, ...
        'LineJoin', 'round');
    colormap(ax, cmap); set(ax, 'CLim', tl);
    h.start = plot(ax, rhoR(1), rhoG(1), 'o', 'MarkerSize', 9, 'MarkerFaceColor', cmap(1, :), ...
        'MarkerEdgeColor', fg, 'LineWidth', 1.2);
    h.stop  = plot(ax, rhoR(1), rhoG(1), 's', 'MarkerSize', 9, 'MarkerFaceColor', cmap(1, :), ...
        'MarkerEdgeColor', fg, 'LineWidth', 1.2);
    h.data = struct('x', rhoR(:)', 'y', rhoG(:)', 't', t, 'tl', tl, 'cmap', cmap);

    axis(ax, [0 1 0 1]); axis(ax, 'square'); box(ax, 'on');
    set(ax, 'FontSize', o.fontSize, 'Layer', 'top');
    xlabel(ax, 'Red density in block, \rho_R');
    ylabel(ax, 'Green density in block, \rho_G');
    if isempty(o.title)
        o.title = sprintf('T = %.2f,  \\alpha_R = %.2f,  \\alpha_G = %.2f,  \\rho_{max} = %.2f', ...
            T, o.alpha_R, o.alpha_G, rho_max);
    end
    h.title = title(ax, o.title);
    if o.colorbar
        h.cb = colorbar(ax); ylabel(h.cb, 'Time step');
    end
    if o.legend
        hh = [h.null_R, h.null_G, h.boundary, h.inacc];
        nm = {'Red nullcline', 'Green nullcline', ...
              sprintf('Max mobile boundary, \\rho_R+\\rho_G = %.2f', rho_max), 'Inaccessible region'};
        if isfield(h, 'thr_R')
            hh = [hh, h.thr_R, h.thr_G];
            nm = [nm, {'Red unhappy threshold (above)', 'Green unhappy threshold (right)'}];
        end
        hh = [hh, h.start, h.stop];
        stop = 'Current step';   % movie frames
        if o.upto >= n, stop = sprintf('Stop, t = %d', round(t(end))); end
        nm = [nm, {sprintf('Start, t = %d', round(t(1))), stop}];
        h.legend = legend(ax, hh, nm, 'Location', 'northeast', 'FontSize', max(6, o.fontSize - 2));
    end
    if o.darkBG
        set(ax, 'Color', [0.08 0.08 0.12], 'XColor', 'w', 'YColor', 'w');
        set(get(ax, 'Title'), 'Color', 'w');
        if isfield(h, 'legend'), set(h.legend, 'TextColor', 'w', 'Color', [0.12 0.12 0.16]); end
        if isfield(h, 'cb'), set(h.cb, 'Color', 'w'); end
    end
    bnm_portrait_update(h, o.upto);
end
