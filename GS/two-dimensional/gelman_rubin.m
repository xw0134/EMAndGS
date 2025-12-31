function Rhat = gelman_rubin(chains)


    if nargin < 1 || isempty(chains) || ~isnumeric(chains)
        Rhat = NaN;
        return;
    end

    num_chains = size(chains, 1);
    num_iterations = size(chains, 2);
    if num_chains < 2 || num_iterations < 2
        Rhat = NaN;
        return;
    end

   
    finite_cols = all(isfinite(chains), 1);
    chains = chains(:, finite_cols);
    num_iterations = size(chains, 2);
    if num_iterations < 2
        Rhat = NaN;
        return;
    end

    
    W = mean(var(chains, 0, 2));

    chain_means = mean(chains, 2);
    overall_mean = mean(chain_means);
    B = (num_iterations / (num_chains - 1)) * sum((chain_means - overall_mean).^2);

   
    tol = 1e-12;
    if W <= tol
        if B <= tol
            Rhat = 1;    
        else
            Rhat = Inf;  
        end
        return;
    end

    V_hat = ((num_iterations - 1) / num_iterations) * W + (1 / num_iterations) * B;
    ratio = V_hat / W;
    if ~isfinite(ratio) || ratio < 0
        Rhat = NaN;
    else
        Rhat = sqrt(ratio);
    end
end


