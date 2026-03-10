function x_dep = find_departure_pt(f_xyt, x_arr, t, dt, grid)
%--------------------------------------------------------------------------
% FIND_DEPARTURE_PT
%
% Finds the departure point of a characteristic arriving at x_arr at time t
% using a second-order implicit midpoint method solved by fixed-point iteration.
%
% Solves:
%   x_dep = x_arr - dt * f( 0.5*(x_arr + x_dep), t + 0.5*dt )
%
% where f_xyt is any function of the form f(x, y, t) -> [2x1 vector]
%
% INPUT
%   f_xyt  : function handle @(x, y, t) — e.g. velocity field V
%   x_arr  : 2x1 arrival point [xi; yj]
%   t      : current time t^n
%   dt     : timestep
%   grid   : grid struct (needed for interpolation)
%
% OUTPUT
%   x_dep  : 2x1 departure point
%
%--------------------------------------------------------------------------

    % --- initial guess ---
    x_dep0 = x_arr - (dt/2) * f_xyt(x_arr(1), x_arr(2), t+dt);

    % --- wrap f at midpoint time and interpolate off-grid ----------------
    f_interpolated = func_interpolator(f_xyt, t + 0.5*dt, grid);

    F     = @(x_dep) x_arr - dt * f_interpolated(0.5*(x_dep + x_arr));

    % --- fixed-point equation --------------------------------------------
    x_dep = fixed_point_iter(F, x_dep0);

end