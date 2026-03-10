function ftn = semi_lagrangian_solve(grid, params, varargin)
%--------------------------------------------------------------------------
% SEMI_LAGRANGIAN_SOLVE
%
% Core semi-Lagrangian time loop. Called by semi_lagrangian_solve_main,
% run_sl_example, convergence_in_space, convergence_in_time.
%
% Usage:
%   ftn = semi_lagrangian_solve(grid, params)
%   ftn = semi_lagrangian_solve(grid, params, 'callback', @(ftn,t,dt,step,Nsteps) ...)
%   ftn = semi_lagrangian_solve(grid, params, 'callback_interval', 5)
%
% INPUT
%   grid   : grid struct with fields Nx, Ny, dx, dy, xmin, xmax, ymin, ymax, bc_x, bc_y
%   params : struct with fields V, R_xyt, G_xyt, IC, CFL, Tf
%
% Options:
%   callback          : @(ftn, t, dt, step, Nsteps) — called every callback_interval steps
%   callback_interval : how often to call callback   (default: 10)
%
% OUTPUT
%   ftn : final solution array (ncomp x Nx x Ny)
%--------------------------------------------------------------------------
    p = inputParser;
    addParameter(p, 'callback',          [],  @(x) isempty(x) || isa(x, 'function_handle'));
    addParameter(p, 'callback_interval', 10,  @isnumeric);
    parse(p, varargin{:});

    callback = p.Results.callback;
    cb_int   = p.Results.callback_interval;

    x = grid.xmin:grid.dx:grid.xmax;
    y = grid.ymin:grid.dy:grid.ymax;

    % --- compute dt via max velocity over grid ---------------------------
    [X, Y]  = meshgrid(x, y);
    Vij     = arrayfun(@(xi, yj) params.V(xi, yj, 0), X, Y, 'UniformOutput', false);
    V0_max  = max(abs(cell2mat(reshape(Vij, 1, []))), [], 2);
    dt      = params.CFL * min(grid.dx / V0_max(1), grid.dy / V0_max(2));

    % --- initialize f on grid --------------------------------------------
    ncomp = numel(params.IC(x(1), y(1)));
    ftn   = zeros(ncomp, grid.Nx, grid.Ny);
    for i = 1:grid.Nx
        for j = 1:grid.Ny
            ftn(:, i, j) = params.IC(x(i), y(j));
        end
    end

    % --- time loop -------------------------------------------------------
    ftnp1  = zeros(ncomp, grid.Nx, grid.Ny);
    t      = 0;
    step   = 0;
    Nsteps = ceil(params.Tf / dt);

    fprintf('Starting solve: nx=%d, dt=%.4e, Nsteps~%d\n', grid.Nx, dt, Nsteps);

    while t < params.Tf
        dt   = min(dt, params.Tf - t);
        step = step + 1;

        R_interp = func_interpolator(params.R_xyt, t + 0.5*dt, grid);
        G_interp = func_interpolator(params.G_xyt, t + 0.5*dt, grid);

        f_handle = @(xi, yj) ftn(:, round((xi - grid.xmin)/grid.dx) + 1, ...
                                     round((yj - grid.ymin)/grid.dy) + 1);

        for i = 1:grid.Nx
            xi = x(i);
            for j = 1:grid.Ny
                yj    = y(j);
                x_arr = [xi; yj];
                x_dep = find_departure_pt(params.V, x_arr, t, dt, grid);
                x_mid = (x_dep + x_arr) / 2;

                Int_RG         = dt * (R_interp(x_mid) - G_interp(x_mid));
                ftnp1(:, i, j) = cubic_interpolate_on_grid(f_handle, grid, x_dep) + Int_RG;
            end
        end

        ftn = ftnp1;
        t   = t + dt;

        % --- callback ----------------------------------------------------
        if ~isempty(callback) && (mod(step, cb_int) == 0 || step == 1)
            callback(ftn, t, dt, step, Nsteps);
        end
    end

    fprintf('Done. Total steps: %d\n', step);
end
