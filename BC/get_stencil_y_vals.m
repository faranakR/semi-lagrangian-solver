function f_vals = get_stencil_y_vals(f, grid, is_inx, js_inx)
%--------------------------------------------------------------------------
% GET_STENCIL_Y_VALS
%
% Same as GET_STENCIL_X_VALS but constructs the 4-point stencil in the
% y-direction:
%
%   [f(x,y_{j-1}), f(x,y_j), f(x,y_{j+1}), f(x,y_{j+2})]
%
% Boundary handling (periodic, linear-extrapolation, quadratic-extrapolation)
% is identical to the x-direction case. See GET_STENCIL_X_VALS documentation
% for full details.
%--------------------------------------------------------------------------
    if numel(is_inx) ~= 1
        error('In get_stencil_y_vals: x-index is off-grid, use 2D interpolation path.')
    end

    if numel(js_inx) ~= 4
        error('In get_stencil_y_vals: js_inx must be length 4.')
    end

    x_vec = grid.xmin:grid.dx:grid.xmax;
    y_vec = grid.ymin:grid.dy:grid.ymax;

    Ny = numel(y_vec);
    xi = x_vec(is_inx);

    if strcmp(grid.bc_y, 'periodic')
        f1 = f(xi, y_vec(js_inx(1)));
        f2 = f(xi, y_vec(js_inx(2)));
        f3 = f(xi, y_vec(js_inx(3)));
        f4 = f(xi, y_vec(js_inx(4)));

    elseif strcmp(grid.bc_y, 'linear-extrapolation')

        if js_inx(2) == 1
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = f(xi, y_vec(js_inx(4)));
            f1 = 2*f2 - f3;

        elseif js_inx(2) == Ny-1
            f1 = f(xi, y_vec(js_inx(1)));
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = 2*f3 - f2;

        else
            f1 = f(xi, y_vec(js_inx(1)));
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = f(xi, y_vec(js_inx(4)));
        end

    elseif strcmp(grid.bc_y, 'quadratic-extrapolation')

        if js_inx(2) == 1
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = f(xi, y_vec(js_inx(4)));
            f1 = 3*f2 - 3*f3 + f4;

        elseif js_inx(2) == Ny-1
            f1 = f(xi, y_vec(js_inx(1)));
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = f1 - 3*f2 + 3*f3;

        else
            f1 = f(xi, y_vec(js_inx(1)));
            f2 = f(xi, y_vec(js_inx(2)));
            f3 = f(xi, y_vec(js_inx(3)));
            f4 = f(xi, y_vec(js_inx(4)));
        end

    else
        error('Unsupported y-boundary condition type: %s', grid.bc_y);
    end

    f_vals = [f1, f2, f3, f4];

end