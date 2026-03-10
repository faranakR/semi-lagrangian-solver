function run_sl_example(varargin)
%--------------------------------------------------------------------------
% RUN_SL_EXAMPLE
%
% Loads a test problem, runs the SL solver, computes error vs exact
% solution, and plots numerical vs exact vs error.
%
% Usage:
%   run_sl_example()
%   run_sl_example('problem', 'smooth_2d_const', 'nx', 128)
%
% Options:
%   problem : name from get_test_problem     (default: 'smooth_2d_const')
%   nx      : grid points in x              (default: 64)
%   ny      : grid points in y              (default: 64)
%   CFL     : CFL number                    (default: 0.9)
%   bc_x    : 'periodic' | 'linear-extrapolation' | 'quadratic-extrapolation'
%   bc_y    : same options                  (default: 'periodic')
%--------------------------------------------------------------------------
    run('~/MATLAB-Drive/num practice/setup_paths.m')

    p = inputParser;
    addParameter(p, 'problem', 'smooth_2d_const', @ischar);
    addParameter(p, 'nx',      64,                @isnumeric);
    addParameter(p, 'ny',      64,                @isnumeric);
    addParameter(p, 'CFL',     0.9,               @isnumeric);
    addParameter(p, 'bc_x',    'periodic',        @ischar);
    addParameter(p, 'bc_y',    'periodic',        @ischar);
    parse(p, varargin{:});

    nx   = p.Results.nx;
    ny   = p.Results.ny;
    C    = p.Results.CFL;
    bc_x = p.Results.bc_x;
    bc_y = p.Results.bc_y;

    % --- load test problem -----------------------------------------------
    prob = get_test_problem(p.Results.problem);
    fprintf('Running: %s\n', prob.description);

    % --- grid ------------------------------------------------------------
    xmin = -1;  xmax = 1;
    ymin = -1;  ymax = 1;
    dx   = (xmax - xmin) / (nx - 1);
    dy   = (ymax - ymin) / (ny - 1);

    grid = struct('Nx', nx,  'Ny', ny,  'dx', dx,  'dy', dy,  ...
                  'xmin', xmin, 'xmax', xmax,                  ...
                  'ymin', ymin, 'ymax', ymax,                  ...
                  'bc_x', bc_x, 'bc_y', bc_y);

    x = xmin:dx:xmax;
    y = ymin:dy:ymax;

    % --- params ----------------------------------------------------------
    R      = @(x, y, t) [0; 0];
    G      = @(x, y, t) [0; 0];
    params = struct('V', prob.V, 'R_xyt', R, 'G_xyt', G, 'IC', prob.f0, ...
                    'CFL', C, 'Tf', prob.Tf);

    % --- callback: print progress + error --------------------------------
    cb = @(ftn, t, dt, step, Nsteps) print_progress(ftn, t, dt, step, Nsteps, x, y, prob.f_exact);

    % --- solve -----------------------------------------------------------
    ftn = semi_lagrangian_solve(grid, params, 'callback', cb, 'callback_interval', 10);

    % --- final error -----------------------------------------------------
    stats = compute_error(ftn, prob.f_exact, x, y, prob.Tf);
    fprintf('\nFinal errors at t = %.4f:\n', prob.Tf);
    fprintf('  L2   error: %.4e\n', stats.L2);
    fprintf('  Linf error: %.4e\n', stats.Linf);

    % --- plot ------------------------------------------------------------
    f_ex = zeros(2, nx, ny);
    for i = 1:nx
        for j = 1:ny
            f_ex(:, i, j) = prob.f_exact(x(i), y(j), prob.Tf);
        end
    end

    figure;
    subplot(1, 3, 1);
    imagesc(x, y, squeeze(ftn(1, :, :))');
    colorbar; axis xy equal tight;
    xlabel('$x$'); ylabel('$y$');
    title('Numerical');
    style_plot('FontSize', 13);

    subplot(1, 3, 2);
    imagesc(x, y, squeeze(f_ex(1, :, :))');
    colorbar; axis xy equal tight;
    xlabel('$x$'); ylabel('$y$');
    title('Exact');
    style_plot('FontSize', 13);

    subplot(1, 3, 3);
    imagesc(x, y, squeeze(abs(ftn(1,:,:) - f_ex(1,:,:)))');
    colorbar; axis xy equal tight;
    xlabel('$x$'); ylabel('$y$');
    title('$|$Error$|$');
    style_plot('FontSize', 13);

    sgtitle(sprintf('%s  |  L2 err = %.2e', prob.description, stats.L2), 'FontSize', 13);
    save_plot(sprintf('sl_%s_nx%d.pdf', p.Results.problem, nx), 'Width', 24, 'Height', 8);
end

% -------------------------------------------------------------------------
function print_progress(ftn, t, dt, step, Nsteps, x, y, f_exact)
    stats = compute_error(ftn, f_exact, x, y, t);
    fprintf('step %4d / %4d | t = %.4f | L2 = %.4e | Linf = %.4e\n', ...
            step, Nsteps, t, stats.L2, stats.Linf);
end
