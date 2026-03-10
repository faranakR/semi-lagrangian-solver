# Semi-Lagrangian Advection Solver

A 2D semi-Lagrangian solver for the advection equation on $[-1,1] \times [-1,1]$, implemented in MATLAB with cubic Lagrange interpolation.

## Features

- Semi-Lagrangian time stepping with implicit midpoint departure point
- Cubic Lagrange interpolation in 2D
- Boundary conditions: periodic, linear extrapolation, quadratic extrapolation
- Built-in test problem bank with analytical solutions
- Spatial and temporal convergence analysis
- Callback system for runtime error monitoring

## Scheme

The advection equation solved is:

$$\frac{\partial f}{\partial t} + \mathbf{V} \cdot \nabla f = R - G$$

At each time step:
1. Find departure point $\mathbf{x}_{dep}$ via implicit midpoint fixed-point iteration
2. Interpolate $f^n$ at $\mathbf{x}_{dep}$ using cubic Lagrange interpolation
3. Update: $f^{n+1}(\mathbf{x}) = f^n(\mathbf{x}_{dep}) + \Delta t (R - G)$ evaluated at midpoint

## File Structure

```
semi-lagrangian-solver/
├── setup_paths.m                    % add all subfolders to MATLAB path
│
├── semi_lagrangian_solve.m          % core time loop (callback support)
├── semi_lagrangian_solve_main.m     % entry point with input parsing
├── run_sl_example.m                 % run test problem + plot vs exact
│
├── BC/
│   ├── get_inx.m                    % stencil indices + interpolation weights
│   ├── get_stencil_x_vals.m         % 1D x stencil values
│   ├── get_stencil_y_vals.m         % 1D y stencil values
│   ├── get_stencil_2d_vals.m        % 2D stencil values (ncomp x 4 x 4)
│   └── periodic_index.m             % periodic index wrapping
│
├── Interpolation/
│   └── cubic_interpolate_on_grid.m  % cubic Lagrange interpolation
│
├── Iterative solvers/
│   ├── fixed_point_iter.m           % vector-valued fixed-point iteration
│   ├── newton_iter.m                % vector-valued Newton iteration
│   └── test_iters_main.m
│
├── diffrentiators/
│   └── numerical_diff.m             % numerical differentiation
│
├── Wrapper functions/
│   └── func_interpolator.m          % wraps f(x,y,t) for interpolation
│   └── find_departure_pt.m          % finds departure point via fixed-point
│
├── Test/
│   └── get_test_problem.m           % test problem bank
│
├── Convergence analysis/
│   ├── compute_error.m              % L2 and Linf error
│   ├── convergence_in_space.m       % spatial convergence study
│   ├── convergence_in_time.m        % temporal convergence study
│   └── plot_convergence.m           % convergence plot with reference lines
│
└── Visulization/
    ├── style_plot.m                 % plot styling
    └── save_plot.m                  % save figure to PDF
```

## Quick Start

```matlab
% add paths
run('~/MATLAB-Drive/semi-lagrangian-solver/setup_paths.m')

% run a single example and plot vs exact solution
run_sl_example()
run_sl_example('problem', 'smooth_2d_const', 'nx', 128)

% spatial convergence study
prob    = get_test_problem('smooth_2d_const');
r_space = convergence_in_space(prob, [16, 32, 64, 128], 0.9, 'periodic', 'periodic');
plot_convergence(r_space, 'space');

% temporal convergence study
prob_short        = get_test_problem('smooth_2d_const');
prob_short.Tf     = 0.5;
r_time = convergence_in_time(prob_short, [0.2, 0.1, 0.05, 0.025], 256, 'periodic', 'periodic');
plot_convergence(r_time, 'time');
```

## Test Problems

| Name | Description | Velocity | BC |
|------|-------------|----------|----|
| `smooth_1dx_const` | Sine wave in x | constant | periodic |
| `nonsmooth_1dx_const` | Square wave in x | constant | periodic |
| `smooth_1dy_const` | Sine wave in y | constant | periodic |
| `nonsmooth_1dy_const` | Square wave in y | constant | periodic |
| `smooth_2d_const` | 2D sine-cosine wave | constant | periodic |
| `smooth_2d_rotation` | Gaussian, solid body rotation | rotating | periodic |
| `nonsmooth_2d_const` | Box function | constant | periodic |
| `nonsmooth_2d_rotation` | Disk, solid body rotation | rotating | periodic |

## Convergence Results

For `smooth_2d_const` with periodic BC:

| nx | L2 error | Rate |
|----|----------|------|
| 16 | 6.47e-03 | — |
| 32 | 6.86e-04 | 3.24 |
| 64 | 7.78e-05 | 3.14 |
| 128 | 9.68e-06 | 3.01 |

Spatial order ~3 as expected for cubic semi-Lagrangian. Temporal order ~2 from implicit midpoint rule.

## Options

### `semi_lagrangian_solve_main`

| Parameter | Options | Default |
|-----------|---------|---------|
| `nx`, `ny` | integer | 64 |
| `CFL` | float | 0.9 |
| `Tf` | float | 10 |
| `vel_type` | `const`, `oscillatory`, `space-varying` | `const` |
| `bc_x`, `bc_y` | `periodic`, `linear-extrapolation`, `quadratic-extrapolation` | `periodic` |
| `f_exact` | function handle `@(x,y,t)` | `[]` |

### `run_sl_example`

| Parameter | Options | Default |
|-----------|---------|---------|
| `problem` | any name from `get_test_problem` | `smooth_2d_const` |
| `nx`, `ny` | integer | 64 |
| `CFL` | float | 0.9 |
| `bc_x`, `bc_y` | same as above | `periodic` |
