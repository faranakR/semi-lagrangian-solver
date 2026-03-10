function save_plot(filename, varargin)
%--------------------------------------------------------------------------
% SAVE_PLOT
%
% Saves current figure as PDF with specified dimensions.
%
% Usage:
%   save_plot('my_figure.pdf')
%   save_plot('my_figure.pdf', 'Width', 15, 'Height', 10)
%
% Options:
%   Width  : paper width  in cm  (default: 18)
%   Height : paper height in cm  (default: 14)
%--------------------------------------------------------------------------

    p = inputParser;
    addParameter(p, 'Width',  18, @isnumeric);
    addParameter(p, 'Height', 14, @isnumeric);
    parse(p, varargin{:});

    fig = gcf;
    set(fig, 'PaperUnits',    'centimeters');
    set(fig, 'PaperSize',     [p.Results.Width p.Results.Height]);
    set(fig, 'PaperPosition', [0 0 p.Results.Width p.Results.Height]);
    print('-dpdf', filename, '-bestfit');

    fprintf('Saved: %s\n', filename);
end