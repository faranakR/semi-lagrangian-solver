function inx = periodic_index(inx, N)
    % N accounts for duplicated boundary value
    inx = mod(inx - 1, N - 1) + 1;
end