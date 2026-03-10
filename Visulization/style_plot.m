function style_plot(varargin)
%--------------------------------------------------------------------------
% STYLE_PLOT
%
% Applies publication-quality styling to the current axes and figure.
% Call after all plot commands are done.
%
% Usage:
%   style_plot()                          % defaults
%   style_plot('FontSize', 14)            % custom font size
%   style_plot('FontSize', 14, 'LineWidth', 2, 'Theme', 'dark')
%
% Options:
%   FontSize   : axis tick + label font size   (default: 18)
%   LineWidth  : axis border line width        (default: 2)
%   Theme      : 'light' | 'dark'             (default: 'light')
%   Grid       : 'on' | 'off'                 (default: 'off')
%   MinorTicks : 'on' | 'off'                 (default: 'on')
%--------------------------------------------------------------------------

    p = inputParser;
    addParameter(p, 'FontSize',   18,      @isnumeric);
    addParameter(p, 'LineWidth',  2,       @isnumeric);
    addParameter(p, 'Theme',      'light', @ischar);
    addParameter(p, 'Grid',       'off',   @ischar);
    addParameter(p, 'MinorTicks', 'on',    @ischar);
    parse(p, varargin{:});

    fs  = p.Results.FontSize;
    lw  = p.Results.LineWidth;
    gr  = p.Results.Grid;
    mt  = p.Results.MinorTicks;

    ax  = gca;
    fig = gcf;

    % --- theme -----------------------------------------------------------
    if strcmp(p.Results.Theme, 'dark')
        ax_color  = [0.15 0.15 0.15];
        txt_color = [1 1 1];
        fig_color = [0.1 0.1 0.1];
    else
        ax_color  = [1 1 1];
        txt_color = [0 0 0];
        fig_color = [1 1 1];
    end

    % --- axes styling ----------------------------------------------------
    set(ax, ...
        'FontName',    'Times New Roman', ...
        'FontSize',    fs,                ...
        'FontWeight',  'bold',            ...
        'Box',         'on',              ...
        'TickDir',     'out',             ...
        'TickLength',  [0.02 0.02],       ...
        'LineWidth',   lw,                ...
        'XColor',      txt_color,         ...
        'YColor',      txt_color,         ...
        'Color',       ax_color,          ...
        'XMinorTick',  mt,                ...
        'YMinorTick',  mt,                ...
        'YGrid',       gr,                ...
        'XGrid',       gr);

    % --- figure background -----------------------------------------------
    set(fig, 'Color', fig_color);

    % --- existing labels -------------------------------------------------
    set(get(ax, 'XLabel'), 'FontName', 'Times New Roman', ...
        'FontSize', fs, 'Color', txt_color, 'Interpreter', 'latex');
    set(get(ax, 'YLabel'), 'FontName', 'Times New Roman', ...
        'FontSize', fs, 'Color', txt_color, 'Interpreter', 'latex');
    set(get(ax, 'Title'),  'FontName', 'Times New Roman', ...
        'FontSize', fs, 'Color', txt_color, 'Interpreter', 'latex');

    % --- legend if present -----------------------------------------------
    leg = findobj(fig, 'Type', 'legend');
    if ~isempty(leg)
        set(leg, 'FontName', 'Times New Roman', 'FontSize', fs-4, ...
            'Interpreter', 'latex', 'Box', 'off', ...
            'TextColor', txt_color);
    end
end