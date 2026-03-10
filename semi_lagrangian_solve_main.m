function semi_lagrangian_solve_main(varargin)
%--------------------------------------------------------------------------
% SEMI_LAGRANGIAN_SOLVE_MAIN
%
% Solves the 2D advection equation on [-1,1]x[-1,1] using a
% semi-Lagrangian scheme with cubic interpolation.
%
% Usage:
%   semi_lagrangian_solve_main()
%   semi_lagrangian_solve_main('nx', 128, 'CFL', 0.5)
%   semi_lagrangian_solve_main('f_exact', @(x,y,t) ...)
%
% Options:
%   nx       : grid points in x              (default: 64)
%   ny       : grid points in y              (default: 64)
%   CFL      : CFL number                    (default: 0.9)
%   Tf       : final time                    (default: 10)
%   vel_type : 'const' | 'oscillatory' | 'space-varying'  (default: 'const')
%   interpol : 'cubic'                       (default: 'cubic')
%   bc_x     : 'periodic' | 'linear-extrapolation' | 'quadratic-extrapolation'
%   bc_y     : same options                  (default: 'periodic')
%   f_exact  : optional @(x,y,t) for error monitoring     (default: [])
%--------------------------------------------------------------------------
    clc; close all;
    run('~/MATLAB-Drive/num practice/setup_paths.m')

    % --- input parser ----------------------------------------------------
    p = inputParser;
    addParameter(p, 'nx',       64,          @isnumeric);
    addParameter(p, 'ny',       64,          @isnumeric);
    addParameter(p, 'CFL',      0.9,         @isnumeric);
    addParameter(p, 'Tf',       10,          @isnumeric);
    addParameter(p, 'vel_type', 'const',     @ischar);
    addParameter(p, 'interpol', 'cubic',     @ischar);
    addParameter(p, 'bc_x',     'periodic',  @ischar);
    addParameter(p, 'bc_y',     'periodic',  @ischar);
    addParameter(p, 'f_exact',  [],          @(x) isempty(x) || isa(x, 'function_handle'));
    parse(p, varargin{:});

    nx       = p.Results.nx;
    ny       = p.Results.ny;
    C        = p.Results.CFL;
    Tf       = p.Results.Tf;
    vel_type = p.Results.vel_type;
    interpol = p.Results.interpol;
    bc_x     = p.Results.bc_x;
    bc_y     = p.Results.bc_y;
    f_exact  = p.Results.f_exact;

    % --- validate inputs -------------------------------------------------
    valid_vel    = {'const', 'oscillatory', 'space-varying'};
    valid_bc     = {'periodic', 'linear-extrapolation', 'quadratic-extrapolation'};
    valid_interp = {'cubic'};

    assert(ismember(vel_type, valid_vel),     'Invalid vel_type. Options: %s', strjoin(valid_vel,    ' | '));
    assert(ismember(bc_x,    valid_bc),       'Invalid bc_x.    Options: %s', strjoin(valid_bc,     ' | '));
    assert(ismember(bc_y,    valid_bc),       'Invalid bc_y.    Options: %s', strjoin(valid_bc,     ' | '));
    assert(ismember(interpol, valid_interp),  'Invalid interpol. Options: %s', strjoin(valid_interp, ' | '));

    % --- functions -------------------------------------------------------
    R  = @(x, y, t) [0; 0];
    G  = @(x, y, t) [0; 0];
    f0 = @(x, y)    [sin(pi*x) .* cos(pi*y); cos(pi*x) .* sin(pi*y)];

    % --- grid ------------------------------------------------------------
    xmin = -1;  xmax = 1;
    ymin = -1;  ymax = 1;
    dx   = (xmax - xmin) / (nx - 1);
    dy   = (ymax - ymin) / (ny - 1);

    grid = struct('Nx', nx,  'Ny', ny,  'dx', dx,  'dy', dy,  ...
                  'xmin', xmin, 'xmax', xmax,                  ...
                  'ymin', ymin, 'ymax', ymax,                  ...
                  'bc_x', bc_x, 'bc_y', bc_y);

    % --- velocity field --------------------------------------------------
    if strcmp(vel_type, 'const')
        V = @(x, y, t) [0.4; 0.3];
    elseif strcmp(vel_type, 'oscillatory')
        V = @(x, y, t) [sin(2*pi*t); cos(2*pi*t)];
    elseif strcmp(vel_type, 'space-varying')
        V = @(x, y, t) [-sin(pi*x).*cos(pi*y); cos(pi*x).*sin(pi*y)];
    end

    % --- params struct ---------------------------------------------------
    params = struct('V', V, 'R_xyt', R, 'G_xyt', G, 'IC', f0, ...
                    'CFL', C, 'Tf', Tf, 'Interpol', interpol,  ...
                    'Velocity_field_type', vel_type);

    % --- grid vectors for callback ---------------------------------------
    x = grid.xmin:grid.dx:grid.xmax;
    y = grid.ymin:grid.dy:grid.ymax;

    % --- callback --------------------------------------------------------
    cb = @(ftn, t, dt, step, Nsteps) print_progress(ftn, t, dt, step, Nsteps, x, y, f_exact);

    % --- solve -----------------------------------------------------------
    semi_lagrangian_solve(grid, params, 'callback', cb, 'callback_interval', 10);
end

% -------------------------------------------------------------------------
function print_progress(ftn, t, dt, step, Nsteps, x, y, f_exact)
    if ~isempty(f_exact)
        stats = compute_error(ftn, f_exact, x, y, t);
        fprintf('step %4d / %4d | t = %.4f | L2 = %.4e | Linf = %.4e\n', ...
                step, Nsteps, t, stats.L2, stats.Linf);
    else
        fprintf('step %4d / %4d | t = %.4f | dt = %.2e\n', ...
                step, Nsteps, t, dt);
    end
end
