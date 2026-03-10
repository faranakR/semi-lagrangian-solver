function stats = compute_error(ftn, f_exact, x, y, t)
%--------------------------------------------------------------------------
% COMPUTE_ERROR
%
% Computes L2 and Linf errors between numerical and exact solution.
%
% INPUT
%   ftn     : numerical solution   (ncomp x Nx x Ny)
%   f_exact : @(x, y, t) exact solution returning ncomp x 1
%   x, y    : grid vectors
%   t       : current time
%
% OUTPUT
%   stats.L2   : relative L2 error
%   stats.Linf : absolute Linf error
%--------------------------------------------------------------------------
    nx    = length(x);
    ny    = length(y);
    ncomp = size(ftn, 1);

    f_ex = zeros(ncomp, nx, ny);
    for i = 1:nx
        for j = 1:ny
            f_ex(:, i, j) = f_exact(x(i), y(j), t);
        end
    end

    stats.L2   = norm(ftn(:) - f_ex(:)) / norm(f_ex(:));
    stats.Linf = max(abs(ftn(:) - f_ex(:)));
end
