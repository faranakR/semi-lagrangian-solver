function plot_convergence(results, type)
%--------------------------------------------------------------------------
% PLOT_CONVERGENCE
%
% Plots convergence results from convergence_in_space or convergence_in_time.
%
% Usage:
%   plot_convergence(results, 'space')
%   plot_convergence(results, 'time')
%
% INPUT
%   results : output struct from convergence_in_space or convergence_in_time
%   type    : 'space' or 'time'
%--------------------------------------------------------------------------
    if strcmp(type, 'space')
        h    = 2 ./ (results.nx_vals - 1);
        xlab = '$h$';
        fname = 'convergence_space.pdf';
        expected_order = 3;
    elseif strcmp(type, 'time')
        h    = results.dt_vals;
        xlab = '$\Delta t$';
        fname = 'convergence_time.pdf';
        expected_order = 2;
    else
        error('plot_convergence: type must be ''space'' or ''time''.');
    end

    ref2 = results.err_L2(1) * (h / h(1)).^2;
    ref3 = results.err_L2(1) * (h / h(1)).^3;

    figure;
    loglog(h, results.err_L2,   'o-',  'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', '$L_2$');
    hold on;
    loglog(h, results.err_Linf, 's--', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', '$L_\infty$');
    loglog(h, ref2, 'k:',  'LineWidth', 1.5, 'DisplayName', '$O(h^2)$');
    loglog(h, ref3, 'k--', 'LineWidth', 1.5, 'DisplayName', '$O(h^3)$');

    xlabel(xlab);
    ylabel('Relative error');
    title(sprintf('%s convergence  (expected $O(h^%d)$)', type, expected_order));
    legend('Location', 'southeast');
    style_plot('FontSize', 14);
    save_plot(fname, 'Width', 14, 'Height', 10);
end
