function save_png_fig(f, base)
%SAVE_PNG_FIG  Write figure f as base.png (150 dpi) and base.fig
    print(f, [base '.png'], '-dpng', '-r150');
    savefig(f, [base '.fig']);
end
