function GR = gelman_rubin(chains)


num_chains = size(chains, 1);
num_iterations = size(chains, 2);


if num_chains < 2 || num_iterations < 2
    GR = NaN;
    return;
end


finite_cols = all(isfinite(chains), 1);
chains = chains(:, finite_cols);
num_iterations = size(chains, 2);
if num_iterations < 2
    GR = NaN;
    return;
end

W = mean(var(chains, 0, 2));


chain_means = mean(chains, 2);
overall_mean = mean(chain_means);
B = (num_iterations / (num_chains - 1)) * sum((chain_means - overall_mean).^2);

if ~(isfinite(W) && isfinite(B))
    GR = NaN;
    return;
end


epsW = 1e-15;
epsB = 1e-15;
if W <= epsW
    if B <= epsB
        GR = 1;
    else
        GR = Inf;
    end
    return;
end

V_hat = W * (num_iterations - 1)/num_iterations + B/num_iterations;
V_hat = max(V_hat, 0); 
GR = sqrt(V_hat / W);


if isfinite(GR)
    GR = max(1, GR);
end
end

 