function p_final = fixed_point_iter(f, p0)
% Fixed-point iteration to find p such that f(p) = p.
% f must be a function handle. Wrap if parameterized.
% p0 can be a scalar or a vector.

    tol      = 1e-6;
    max_iter = 1000;

    n        = numel(p0);
    p        = zeros(n, max_iter + 1);
    p(:, 1)  = p0;
    e        = Inf;
    i        = 1;

    while e > tol && i < max_iter

        p(:, i+1) = f(p(:, i));

        if ~all(isfinite(p(:, i+1)))
            warning('fixed_point_iter: diverged at iteration %d, returning NaN.', i);
            p_final = NaN(n, 1);
            return;
        end

        e = norm(p(:, i+1) - p(:, i));
        i = i + 1;
    end

    p_final = p(:, i);
end
