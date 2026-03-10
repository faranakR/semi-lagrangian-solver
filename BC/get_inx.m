function [is_inx, js_inx, theta_x, theta_y] = get_inx(grid, target_pt)
%--------------------------------------------------------------------------
% GET_INX
%
% Finds stencil indices and interpolation weights for target_pt on grid.
% Out-of-domain points are wrapped (periodic) or clamped (extrapolation).
%
% INPUT
%   grid      : grid struct
%   target_pt : 2x1 point [x; y]
%
% OUTPUT
%   is_inx  : x stencil indices (scalar if on-grid, length-4 if off-grid)
%   js_inx  : y stencil indices
%   theta_x : fractional offset in x ([] if on-grid)
%   theta_y : fractional offset in y
%--------------------------------------------------------------------------
    x_vec = grid.xmin:grid.dx:grid.xmax;
    y_vec = grid.ymin:grid.dy:grid.ymax;
    Nx    = length(x_vec);
    Ny    = length(y_vec);

    theta_x = [];
    theta_y = [];

    % --- wrap or clamp out-of-domain points ------------------------------
    if strcmp(grid.bc_x, 'periodic')
        target_pt(1) = grid.xmin + mod(target_pt(1) - grid.xmin, grid.xmax - grid.xmin);
    else
        target_pt(1) = max(grid.xmin, min(grid.xmax, target_pt(1)));
    end

    if strcmp(grid.bc_y, 'periodic')
        target_pt(2) = grid.ymin + mod(target_pt(2) - grid.ymin, grid.ymax - grid.ymin);
    else
        target_pt(2) = max(grid.ymin, min(grid.ymax, target_pt(2)));
    end

    % --- x direction -----------------------------------------------------
    for i = 1:Nx-1
        if target_pt(1) == x_vec(i)
            is_inx  = i;
            theta_x = 0;
            break;
        elseif target_pt(1) > x_vec(i) && target_pt(1) < x_vec(i+1)
            theta_x = (target_pt(1) - x_vec(i)) / grid.dx;
            if strcmp(grid.bc_x, 'periodic')
                is_inx = periodic_index(i-1:i+2, Nx);
            else
                is_inx = i-1:i+2;
            end
            break;
        end
    end
    if target_pt(1) == x_vec(end)
        is_inx  = Nx;
        theta_x = 0;
    end

    % --- y direction -----------------------------------------------------
    for j = 1:Ny-1
        if target_pt(2) == y_vec(j)
            js_inx  = j;
            theta_y = 0;
            break;
        elseif target_pt(2) > y_vec(j) && target_pt(2) < y_vec(j+1)
            theta_y = (target_pt(2) - y_vec(j)) / grid.dy;
            if strcmp(grid.bc_y, 'periodic')
                js_inx = periodic_index(j-1:j+2, Ny);
            else
                js_inx = j-1:j+2;
            end
            break;
        end
    end
    if target_pt(2) == y_vec(end)
        js_inx  = Ny;
        theta_y = 0;
    end
end
