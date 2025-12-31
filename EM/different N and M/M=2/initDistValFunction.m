function [alpha, A, tX] = initDistValFunction(m)
alpha = rand(1, m);
alpha = alpha / sum(alpha);

    A = zeros(m, m);
    tX = zeros(m, 1);
    for i = 1:m
        row = rand(1, m);
       
        row = row / sum(row) * (0.8 + 0.2 * rand);
        A(i, :) = row;
        tX(i) = 1 - sum(row);
    end
end
