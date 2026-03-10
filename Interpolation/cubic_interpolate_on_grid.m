function func_vec = cubic_interpolate_on_grid(f, grid, target_pt)
%--------------------------------------------------------------------------
% CUBIC_INTERPOLATE_ON_GRID
%
% Evaluates f at target_pt using cubic Lagrange interpolation on the grid.
%
% INPUT
%   f         : @(x, y) function handle returning ncomp x 1
%   grid      : grid struct
%   target_pt : 2x1 point [x; y]
%
% OUTPUT
%   func_vec  : ncomp x 1 interpolated value
%--------------------------------------------------------------------------
    x_vec = grid.xmin:grid.dx:grid.xmax;
    y_vec = grid.ymin:grid.dy:grid.ymax;

    [is_inx, js_inx, theta_x, theta_y] = get_inx(grid, target_pt);

    % cubic Lagrange weights — must sum to 1 (partition of unity)
    w = @(theta) [ -1/6 * theta*(1-theta)*(2-theta), ...
                    1/2 * (1+theta)*(1-theta)*(2-theta), ...
                    1/2 * theta*(1+theta)*(2-theta), ...
                   -1/6 * theta*(1+theta)*(1-theta) ];

    % exact grid point
    if numel(is_inx) == 1 && numel(js_inx) == 1
        func_vec = f(x_vec(is_inx), y_vec(js_inx));

    % x off-grid, y on-grid
    elseif numel(is_inx) == 4 && numel(js_inx) == 1
        f_vals   = get_stencil_x_vals(f, grid, is_inx, js_inx);
        func_vec = f_vals * w(theta_x)';

    % x on-grid, y off-grid
    elseif numel(is_inx) == 1 && numel(js_inx) == 4
        f_vals   = get_stencil_y_vals(f, grid, is_inx, js_inx);
        func_vec = f_vals * w(theta_y)';

    % both off-grid
    elseif numel(is_inx) == 4 && numel(js_inx) == 4
        ncomp    = numel(f(grid.xmin, grid.ymin));
        f_vals   = get_stencil_2d_vals(f, grid, is_inx, js_inx);  % ncomp x 4 x 4
        wx       = w(theta_x)';                                     % 4 x 1
        wy       = w(theta_y)';                                     % 4 x 1
        func_vec = zeros(ncomp, 1);
        for c = 1:ncomp
            g           = squeeze(f_vals(c, :, :)) * wx;           % 4 x 1
            func_vec(c) = wy' * g;                                  % scalar
        end

    else
        error('In cubic_interpolate_on_grid: unexpected index sizes.');
    end
end
