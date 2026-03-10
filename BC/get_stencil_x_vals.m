function f_vals = get_stencil_x_vals(f, grid, is_inx, js_inx)
%--------------------------------------------------------------------------
% GET_STENCIL_X_VALS
%
% Construct the 4-point stencil values in the x-direction at a given grid
% location. The stencil corresponds to
%
%   [f(x_{i-1},y), f(x_i,y), f(x_{i+1},y), f(x_{i+2},y)]
%
% which are required for high-order interpolation schemes (e.g. cubic
% interpolation used in semi-Lagrangian advection).
%
% If the stencil crosses the domain boundary, ghost values are reconstructed
% according to the boundary condition specified in grid.bc_x.
%
% Supported boundary conditions:
%
%   'periodic'
%       Indices are wrapped using periodic indexing, so no ghost-value
%       reconstruction is needed.
%
%   'linear-extrapolation'
%       Missing stencil values are reconstructed using linear extrapolation
%       from the nearest interior points.
%
%   'quadratic-extrapolation'
%       Missing stencil values are reconstructed using quadratic
%       extrapolation for higher accuracy near the boundary.
%
% INPUT
%   f        : function handle f(x,y)
%   grid     : grid structure containing
%                xmin, xmax, dx
%                ymin, ymax, dy
%                bc_x  (x-boundary condition type)
%   is_inx   : vector of x-stencil indices [i-1, i, i+1, i+2]
%   js_inx   : y-index j
%
% OUTPUT
%   f_vals   : row vector containing stencil values
%
%                [f1, f2, f3, f4]
%
%              where
%                f1 = f(x_{i-1}, y)
%                f2 = f(x_i,     y)
%                f3 = f(x_{i+1}, y)
%                f4 = f(x_{i+2}, y)
%
% NOTE
%   Ghost values appear when the stencil extends outside the computational
%   domain. These values are reconstructed using the selected extrapolation
%   rule.
%
%   This function assumes y is on-grid, i.e. js_inx is a scalar index.
%   For the case where y is also off-grid, use the 2D interpolation path
%   in cubic_interpolate_on_grid directly.
%
%--------------------------------------------------------------------------
    if numel(js_inx) ~= 1
        error('In get_stencil_x_vals: y-index is off-grid, use 2D interpolation path.')
    end

    if numel(is_inx) ~= 4
        error('In get_stencil_x_vals: is_inx must be length 4.')
    end

    x_vec = grid.xmin:grid.dx:grid.xmax;
    y_vec = grid.ymin:grid.dy:grid.ymax;

    Nx = numel(x_vec);
    yj = y_vec(js_inx);

    if strcmp(grid.bc_x, 'periodic')
        f1 = f(x_vec(is_inx(1)), yj);
        f2 = f(x_vec(is_inx(2)), yj);
        f3 = f(x_vec(is_inx(3)), yj);
        f4 = f(x_vec(is_inx(4)), yj);

    elseif strcmp(grid.bc_x, 'linear-extrapolation')

        if is_inx(2) == 1
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = f(x_vec(is_inx(4)), yj);
            f1 = 2*f2 - f3;

        elseif is_inx(2) == Nx-1
            f1 = f(x_vec(is_inx(1)), yj);
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = 2*f3 - f2;

        else
            f1 = f(x_vec(is_inx(1)), yj);
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = f(x_vec(is_inx(4)), yj);
        end

    elseif strcmp(grid.bc_x, 'quadratic-extrapolation')

        if is_inx(2) == 1
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = f(x_vec(is_inx(4)), yj);
            f1 = 3*f2 - 3*f3 + f4;

        elseif is_inx(2) == Nx-1
            f1 = f(x_vec(is_inx(1)), yj);
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = f1 - 3*f2 + 3*f3;

        else
            f1 = f(x_vec(is_inx(1)), yj);
            f2 = f(x_vec(is_inx(2)), yj);
            f3 = f(x_vec(is_inx(3)), yj);
            f4 = f(x_vec(is_inx(4)), yj);
        end

    else
        error('Unsupported x-boundary condition type: %s', grid.bc_x);
    end

    f_vals = [f1, f2, f3, f4]; % 2*4 

end