function f_vals = get_stencil_2d_vals(f, grid, is_inx, js_inx)
%--------------------------------------------------------------------------
% GET_STENCIL_2D_VALS
%
% Constructs the 4x4 stencil values for 2D cubic interpolation.
%
% INPUT
%   f      : @(x, y) returning ncomp x 1
%   grid   : grid struct
%   is_inx : length-4 x stencil indices
%   js_inx : length-4 y stencil indices
%
% OUTPUT
%   f_vals : ncomp x 4 x 4 array
%            dim 1 = components, dim 2 = y stencil, dim 3 = x stencil
%--------------------------------------------------------------------------
    if numel(is_inx) ~= 4 || numel(js_inx) ~= 4
        error('In get_stencil_2d_vals: both is_inx and js_inx must be length 4.');
    end

    x_vec = grid.xmin:grid.dx:grid.xmax;
    y_vec = grid.ymin:grid.dy:grid.ymax;
    Ny    = length(y_vec);

    % probe to get number of components
    ncomp  = numel(f(x_vec(2), y_vec(2)));
    f_vals = zeros(ncomp, 4, 4);

    % --- build valid rows ------------------------------------------------
    for k = 1:4
        if js_inx(k) >= 1 && js_inx(k) <= Ny
            f_vals(:, k, :) = get_stencil_x_vals(f, grid, is_inx, js_inx(k));
        end
    end

    % --- fill ghost rows -------------------------------------------------
    if strcmp(grid.bc_y, 'periodic')
        for k = 1:4
            if js_inx(k) < 1 || js_inx(k) > Ny
                j_wrapped       = periodic_index(js_inx(k), Ny);
                f_vals(:, k, :) = get_stencil_x_vals(f, grid, is_inx, j_wrapped);
            end
        end

    elseif strcmp(grid.bc_y, 'linear-extrapolation')
        if js_inx(1) < 1
            f_vals(:, 1, :) = 2*f_vals(:, 2, :) - f_vals(:, 3, :);
        end
        if js_inx(4) > Ny
            f_vals(:, 4, :) = 2*f_vals(:, 3, :) - f_vals(:, 2, :);
        end

    elseif strcmp(grid.bc_y, 'quadratic-extrapolation')
        if js_inx(1) < 1
            f_vals(:, 1, :) = 3*f_vals(:, 2, :) - 3*f_vals(:, 3, :) + f_vals(:, 4, :);
        end
        if js_inx(4) > Ny
            f_vals(:, 4, :) = 3*f_vals(:, 3, :) - 3*f_vals(:, 2, :) + f_vals(:, 1, :);
        end

    else
        error('In get_stencil_2d_vals: invalid bc_y type.');
    end
end
