function results = convergence_in_space(prob, nx_vals, C, bc_x, bc_y)
%--------------------------------------------------------------------------
% CONVERGENCE_IN_SPACE
%
% Runs the SL solver at multiple grid resolutions and computes errors.
% Prints a convergence table with computed and expected orders.
%
% Usage:
%   prob    = get_test_problem('smooth_2d_const');
%   results = convergence_in_space(prob, [16, 32, 64, 128], 0.9, 'periodic', 'periodic');
%   plot_convergence(results, 'space');
%
% INPUT
%   prob    : test problem struct from get_test_problem
%   nx_vals : vector of grid sizes, e.g. [16, 32, 64, 128]
%   C       : CFL number
%   bc_x    : boundary condition in x
%   bc_y    : boundary condition in y
%
% OUTPUT
%   results.nx_vals   : grid sizes used
%   results.err_L2    : L2 errors
%   results.err_Linf  : Linf errors
%   results.rate_L2   : computed L2 convergence rates (NaN at first entry)
%   results.rate_Linf : computed Linf convergence rates
%--------------------------------------------------------------------------
    xmin = -1;  xmax = 1;
    ymin = -1;  ymax = 1;

    err_L2   = zeros(size(nx_vals));
    err_Linf = zeros(size(nx_vals));

    R = @(x, y, t) [0; 0];
    G = @(x, y, t) [0; 0];

    fprintf('\n--- Spatial Convergence: %s ---\n', prob.description);
    fprintf('Expected order: O(h^3) for cubic semi-Lagrangian\n\n');
    fprintf('%6s  %12s  %12s  %10s  %10s\n', 'nx', 'L2 err', 'Linf err', 'L2 rate', 'Linf rate');
    fprintf('%s\n', repmat('-', 1, 58));

    for k = 1:length(nx_vals)
        nx  = nx_vals(k);
        ny  = nx;
        dx  = (xmax - xmin) / (nx - 1);
        dy  = (ymax - ymin) / (ny - 1);

        gridk  = struct('Nx', nx,  'Ny', ny,  'dx', dx,  'dy', dy,  ...
                        'xmin', xmin, 'xmax', xmax,                  ...
                        'ymin', ymin, 'ymax', ymax,                  ...
                        'bc_x', bc_x, 'bc_y', bc_y);

        xk = xmin:dx:xmax;
        yk = ymin:dy:ymax;

        paramsk = struct('V', prob.V, 'R_xyt', R, 'G_xyt', G, 'IC', prob.f0, ...
                         'CFL', C, 'Tf', prob.Tf);

        % silent callback — just print step progress
        cb = @(ftn, t, dt, step, Nsteps) fprintf( ...
             '  [nx=%3d] step %4d / %4d | t = %.4f\n', nx, step, Nsteps, t);

        ftnk = semi_lagrangian_solve(gridk, paramsk, 'callback', cb, 'callback_interval', 20);

        stats       = compute_error(ftnk, prob.f_exact, xk, yk, prob.Tf);
        err_L2(k)   = stats.L2;
        err_Linf(k) = stats.Linf;

        if k == 1
            fprintf('%6d  %12.4e  %12.4e  %10s  %10s\n', nx, err_L2(k), err_Linf(k), '---', '---');
        else
            rate_L2   = log2(err_L2(k-1)   / err_L2(k));
            rate_Linf = log2(err_Linf(k-1) / err_Linf(k));
            fprintf('%6d  %12.4e  %12.4e  %10.2f  %10.2f\n', nx, err_L2(k), err_Linf(k), rate_L2, rate_Linf);
        end
    end

    rate_L2_all   = [NaN, log2(err_L2(1:end-1)   ./ err_L2(2:end))];
    rate_Linf_all = [NaN, log2(err_Linf(1:end-1) ./ err_Linf(2:end))];

    fprintf('%s\n', repmat('-', 1, 58));
    fprintf('Mean computed L2   order: %.2f  (expected: ~3)\n', mean(rate_L2_all(2:end)));
    fprintf('Mean computed Linf order: %.2f  (expected: ~3)\n', mean(rate_Linf_all(2:end)));

    results.nx_vals   = nx_vals;
    results.err_L2    = err_L2;
    results.err_Linf  = err_Linf;
    results.rate_L2   = rate_L2_all;
    results.rate_Linf = rate_Linf_all;
end
