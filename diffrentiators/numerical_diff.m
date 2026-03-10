function fp = numerical_diff(f)
% Returns a function handle for the derivative of f.
% Uses centered finite difference with adaptive step.
% f must be a function handle (wrap if parameterized).
% Falls back to h = sqrt(eps) when x = 0.

    fp = @(x) diff_at(f, x);
end

function val = diff_at(f, x)
    h   = sqrt(eps) * max(abs(x), 1);
    val = (f(x + h) - f(x - h)) / (2 * h);
end