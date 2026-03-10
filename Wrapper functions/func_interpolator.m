function f_interp = func_interpolator(f, t, grid)
% Returns a function handle that evaluates f(x, y, t) at any off-grid point
% via cubic interpolation, with t fixed.
%
% INPUT
%   f    : function handle @(x, y, t)
%   t    : time at which to fix f
%   grid : grid struct
%
% OUTPUT
%   f_interp : function handle @(x_pt) -> interpolated value at 2x1 point x_pt

    f_wrapped  = @(x, y) f(x, y, t);
    f_interp   = @(x_pt) cubic_interpolate_on_grid(f_wrapped, grid, x_pt);
end