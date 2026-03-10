function prob = get_test_problem(name)
%--------------------------------------------------------------------------
% GET_TEST_PROBLEM
%
% Returns a struct with all components of a named test problem for the
% 2D advection equation. Each problem has an analytical solution for
% error computation and convergence testing.
%
% Usage:
%   prob = get_test_problem('smooth_const_2d')
%
% Available problems:
%
%   1D in x (y-trivial):
%     'smooth_1dx_const'       — sine wave, constant velocity in x
%     'nonsmooth_1dx_const'    — square wave, constant velocity in x
%
%   1D in y (x-trivial):
%     'smooth_1dy_const'       — sine wave, constant velocity in y
%     'nonsmooth_1dy_const'    — square wave, constant velocity in y
%
%   2D smooth:
%     'smooth_2d_const'        — 2D sine, constant velocity
%     'smooth_2d_rotation'     — 2D Gaussian, solid body rotation
%
%   2D non-smooth:
%     'nonsmooth_2d_const'     — 2D square wave, constant velocity
%     'nonsmooth_2d_rotation'  — disk, solid body rotation
%
% OUTPUT
%   prob : struct with fields
%     prob.name        : problem name string
%     prob.f0          : @(x, y)    initial condition
%     prob.f_exact     : @(x, y, t) analytical solution
%     prob.V           : @(x, y, t) velocity field
%     prob.vel_type    : 'const' | 'oscillatory' | 'space-varying'
%     prob.bc_x        : boundary condition in x
%     prob.bc_y        : boundary condition in y
%     prob.Tf          : suggested final time
%     prob.description : string description
%--------------------------------------------------------------------------

    switch name

        % ------------------------------------------------------------------
        case 'smooth_1dx_const'
        % 1D sine wave advected in x with constant velocity.
        % Exact: f(x, y, t) = sin(pi*(x - u0*t))
        % ------------------------------------------------------------------
            u0 = 0.5;
            prob.name        = name;
            prob.description = '1D smooth sine wave, constant velocity in x';
            prob.V           = @(x, y, t) [u0; 0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            prob.f0          = @(x, y)    [sin(pi*x); 0];
            prob.f_exact     = @(x, y, t) [sin(pi*(x - u0*t)); 0];

        % ------------------------------------------------------------------
        case 'nonsmooth_1dx_const'
        % 1D square wave advected in x with constant velocity.
        % Exact: f(x, y, t) = square(x - u0*t)
        % ------------------------------------------------------------------
            u0 = 0.5;
            prob.name        = name;
            prob.description = '1D non-smooth square wave, constant velocity in x';
            prob.V           = @(x, y, t) [u0; 0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            prob.f0          = @(x, y)    [double(abs(x) < 0.5); 0];
            prob.f_exact     = @(x, y, t) [double(abs(mod(x - u0*t + 1, 2) - 1) < 0.5); 0];

        % ------------------------------------------------------------------
        case 'smooth_1dy_const'
        % 1D sine wave advected in y with constant velocity.
        % Exact: f(x, y, t) = sin(pi*(y - v0*t))
        % ------------------------------------------------------------------
            v0 = 0.5;
            prob.name        = name;
            prob.description = '1D smooth sine wave, constant velocity in y';
            prob.V           = @(x, y, t) [0; v0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            prob.f0          = @(x, y)    [0; sin(pi*y)];
            prob.f_exact     = @(x, y, t) [0; sin(pi*(y - v0*t))];

        % ------------------------------------------------------------------
        case 'nonsmooth_1dy_const'
        % 1D square wave advected in y with constant velocity.
        % ------------------------------------------------------------------
            v0 = 0.5;
            prob.name        = name;
            prob.description = '1D non-smooth square wave, constant velocity in y';
            prob.V           = @(x, y, t) [0; v0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            prob.f0          = @(x, y)    [0; double(abs(y) < 0.5)];
            prob.f_exact     = @(x, y, t) [0; double(abs(mod(y - v0*t + 1, 2) - 1) < 0.5)];

        % ------------------------------------------------------------------
        case 'smooth_2d_const'
        % 2D smooth sine wave advected with constant velocity.
        % Exact: f(x, y, t) = sin(pi*(x-u0*t)) * cos(pi*(y-v0*t))
        % ------------------------------------------------------------------
            u0 = 0.4;  v0 = 0.3;
            prob.name        = name;
            prob.description = '2D smooth sine-cosine wave, constant velocity';
            prob.V           = @(x, y, t) [u0; v0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            prob.f0          = @(x, y)    [sin(pi*x) .* cos(pi*y); ...
                                           cos(pi*x) .* sin(pi*y)];
            prob.f_exact     = @(x, y, t) [sin(pi*(x - u0*t)) .* cos(pi*(y - v0*t)); ...
                                           cos(pi*(x - u0*t)) .* sin(pi*(y - v0*t))];

        % ------------------------------------------------------------------
        case 'smooth_2d_rotation'
        % 2D Gaussian advected under solid body rotation.
        % V = (-y, x) * omega, period T = 2*pi/omega
        % Exact: Gaussian returns to IC after one full period.
        % ------------------------------------------------------------------
            omega  = 1.0;
            x0     = 0.5;   y0 = 0.0;   % center of Gaussian
            sigma  = 0.15;
            prob.name        = name;
            prob.description = '2D smooth Gaussian, solid body rotation';
            prob.V           = @(x, y, t) omega * [-y; x];
            prob.vel_type    = 'space-varying';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2*pi / omega;
            % exact: rotate center by -omega*t
            prob.f0          = @(x, y) gaussian2d(x, y, x0, y0, sigma);
            prob.f_exact     = @(x, y, t) gaussian2d(x, y, ...
                                   x0*cos(omega*t) - y0*sin(omega*t), ...
                                   x0*sin(omega*t) + y0*cos(omega*t), sigma);

        % ------------------------------------------------------------------
        case 'nonsmooth_2d_const'
        % 2D square wave (product of 1D boxes) advected with constant velocity.
        % ------------------------------------------------------------------
            u0 = 0.4;  v0 = 0.3;
            prob.name        = name;
            prob.description = '2D non-smooth square wave, constant velocity';
            prob.V           = @(x, y, t) [u0; v0];
            prob.vel_type    = 'const';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2.0;
            box              = @(x, y)    double(abs(x) < 0.3 & abs(y) < 0.3);
            box_adv          = @(x, y, t) double(abs(mod(x - u0*t + 1, 2) - 1) < 0.3 & ...
                                                 abs(mod(y - v0*t + 1, 2) - 1) < 0.3);
            prob.f0          = @(x, y)    [box(x, y);     box(x, y)];
            prob.f_exact     = @(x, y, t) [box_adv(x, y, t); box_adv(x, y, t)];

        % ------------------------------------------------------------------
        case 'nonsmooth_2d_rotation'
        % 2D disk advected under solid body rotation.
        % Exact: disk returns to IC after one full period.
        % ------------------------------------------------------------------
            omega  = 1.0;
            x0     = 0.5;   y0 = 0.0;
            r0     = 0.2;
            prob.name        = name;
            prob.description = '2D non-smooth disk, solid body rotation';
            prob.V           = @(x, y, t) omega * [-y; x];
            prob.vel_type    = 'space-varying';
            prob.bc_x        = 'periodic';
            prob.bc_y        = 'periodic';
            prob.Tf          = 2*pi / omega;
            prob.f0          = @(x, y)    disk2d(x, y, x0, y0, r0);
            prob.f_exact     = @(x, y, t) disk2d(x, y, ...
                                   x0*cos(omega*t) - y0*sin(omega*t), ...
                                   x0*sin(omega*t) + y0*cos(omega*t), r0);

        otherwise
            error('get_test_problem: unknown problem name: %s', name);
    end
end

% -------------------------------------------------------------------------
function val = gaussian2d(x, y, cx, cy, sigma)
    val = exp(-((x - cx).^2 + (y - cy).^2) / (2*sigma^2));
    val = [val; val];
end

function val = disk2d(x, y, cx, cy, r)
    val = double((x - cx).^2 + (y - cy).^2 <= r^2);
    val = [val; val];
end