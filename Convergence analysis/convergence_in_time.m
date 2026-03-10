function results = convergence_in_time(prob, dt_vals, nx, bc_x, bc_y)
%--------------------------------------------------------------------------
% CONVERGENCE_IN_TIME
%
% Runs the SL solver at multiple dt values on a fixed grid and computes errors.
% Prints a convergence table with computed and expected orders.
%
% Usage:
%   prob    = get_test_problem('smooth_2d_const');
%   results = convergence_in_time(prob, [0.1, 0.05, 0.025, 0.0125], 128, 'periodic', 'periodic');
%   plot_convergence(results, 'time');
%
% INPUT
%   prob    : test problem struct from get_test_problem
%   dt_vals : vector of timesteps, e.g. [0.1, 0.05, 0.025, 0.0125]
%   nx      : fixed grid resolution (use fine grid to isolate time error)
%   bc_x    : boundary condition in x
%   bc_y    : boundary condition in y
%
% OUTPUT
%   results.dt_vals   : timesteps used
%   results.err_L2    : L2 errors
%   results.err_Linf  : Linf errors
%   results.rate_L2   : computed L2 convergence rates (NaN at first entry)
%   results.rate_Linf : computed Linf convergence rates
%--------------------------------------------------------------------------
    xmin = -1;  xmax = 1;
    ymin = -1;  ymax = 1;
    ny   = nx;
    dx   = (xmax - xmin) / (nx - 1);
    dy   = (ymax - ymin) / (ny - 1);

    grid = struct('Nx', nx,  'Ny', ny,  'dx', dx,  'dy', dy,  ...
                  'xmin', xmin, 'xmax', xmax,                  ...
                  'ymin', ymin, 'ymax', ymax,                  ...
                  'bc_x', bc_x, 'bc_y', bc_y);

    x = xmin:dx:xmax;
    y = ymin:dy:ymax;

    R = @(x, y, t) [0; 0];
    G = @(x, y, t) [0; 0];

    err_L2   = zeros(size(dt_vals));
    err_Linf = zeros(size(dt_vals));

    fprintf('\n--- Temporal Convergence: %s ---\n', prob.description);
    fprintf('Expected order: O(dt^2) for implicit midpoint SL\n\n');
    fprintf('%12s  %12s  %12s  %10s  %10s\n', 'dt', 'L2 err', 'Linf err', 'L2 rate', 'Linf rate');
    fprintf('%s\n', repmat('-', 1, 65));

    for k = 1:length(dt_vals)
        dt_fixed = dt_vals(k);

        % Override CFL by passing a large CFL and letting dt be fixed
        % We pass CFL as a dummy and override dt inside via a wrapper
        % Simplest: build a custom params with a fake velocity that gives desired dt
        % Better: pass dt directly — we rebuild params with CFL = dt*Vmax/dx
        [X, Y]  = meshgrid(x, y);
        Vij     = arrayfun(@(xi, yj) prob.V(xi, yj, 0), X, Y, 'UniformOutput', false);
        V0_max  = max(abs(cell2mat(reshape(Vij, 1, []))), [], 2);
        CFL_k = dt_fixed / min(dx/V0_max(1), dy/V0_max(2));

        paramsk = struct('V', prob.V, 'R_xyt', R, 'G_xyt', G, 'IC', prob.f0, ...
                         'CFL', CFL_k, 'Tf', prob.Tf);

        Nsteps_k = ceil(prob.Tf / dt_fixed);
        cb = @(ftn, t, dt, step, Nsteps) fprintf( ...
             '  [dt=%.4f] step %4d / %4d | t = %.4f\n', dt_fixed, step, Nsteps, t);

        ftnk = semi_lagrangian_solve(grid, paramsk, 'callback', cb, 'callback_interval', 20);

        stats       = compute_error(ftnk, prob.f_exact, x, y, prob.Tf);
        err_L2(k)   = stats.L2;
        err_Linf(k) = stats.Linf;

        if k == 1
            fprintf('%12.4e  %12.4e  %12.4e  %10s  %10s\n', dt_fixed, err_L2(k), err_Linf(k), '---', '---');
        else
            rate_L2   = log2(err_L2(k-1)   / err_L2(k));
            rate_Linf = log2(err_Linf(k-1) / err_Linf(k));
            fprintf('%12.4e  %12.4e  %12.4e  %10.2f  %10.2f\n', dt_fixed, err_L2(k), err_Linf(k), rate_L2, rate_Linf);
        end
    end

    rate_L2_all   = [NaN, log2(err_L2(1:end-1)   ./ err_L2(2:end))];
    rate_Linf_all = [NaN, log2(err_Linf(1:end-1) ./ err_Linf(2:end))];

    fprintf('%s\n', repmat('-', 1, 65));
    fprintf('Mean computed L2   order: %.2f  (expected: ~2)\n', mean(rate_L2_all(2:end)));
    fprintf('Mean computed Linf order: %.2f  (expected: ~2)\n', mean(rate_Linf_all(2:end)));

    results.dt_vals   = dt_vals;
    results.err_L2    = err_L2;
    results.err_Linf  = err_Linf;
    results.rate_L2   = rate_L2_all;
    results.rate_Linf = rate_Linf_all;
end
