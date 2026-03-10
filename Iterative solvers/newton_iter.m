function r_final = newton_iter(f, fprime, r0)
% Newton iteration to find root of f.
% fprime is optional — if not provided, uses numerical differentiation.
% f and fprime must be function handles. Wrap if parameterized.
% r0 can be a scalar or a vector.

    if nargin < 2
        fprime = numerical_diff(f);
    end

    tol      = 1e-6;
    max_iter = 1000;

    n        = numel(r0);
    r        = zeros(n, max_iter + 1);
    r(:, 1)  = r0;
    e        = Inf;
    i        = 1;

    while e > tol && i < max_iter

        Jr = fprime(r(:, i));

        if norm(Jr) < 1e-14
            warning('newton_iter: derivative too small at iteration %d, returning NaN.', i);
            r_final = NaN(n, 1);
            return;
        end

        r(:, i+1) = r(:, i) - Jr \ f(r(:, i));

        if ~all(isfinite(r(:, i+1)))
            warning('newton_iter: diverged at iteration %d, returning NaN.', i);
            r_final = NaN(n, 1);
            return;
        end

        e = norm(r(:, i+1) - r(:, i));
        i = i + 1;
    end

    r_final = r(:, i);
end
