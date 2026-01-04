function ess = calculate_ess(chains)
% Calculate Effective Sample Size (ESS), avoiding dependency on additional toolbox autocorrelation functions
[num_chains, num_iterations] = size(chains);
if num_iterations < 2
    ess = num_chains * num_iterations;
    return;
end

max_lag = min(1000, num_iterations-1); % Control lag length

acf_vals = zeros(num_chains, max_lag+1);
for i = 1:num_chains
    acf_vals(i, :) = compute_autocorr(chains(i, :), max_lag);
end
mean_acf = mean(acf_vals, 1);

% Geyer's initial positive sequence (accumulate pairwise autocorrelations until negative sum appears)
tau = 1;
for lag = 1:2:max_lag-1
    pair_sum = mean_acf(lag+1) + mean_acf(lag+2);
    if pair_sum < 0
        break;
    end
    tau = tau + 2*pair_sum;
end

ess = num_chains * num_iterations / tau;
ess = min(ess, num_chains * num_iterations); % Do not allow ESS to exceed total sample count
end

function acf_vals = compute_autocorr(series, max_lag)
% Basic autocorrelation function, avoiding dependency on Econometrics Toolbox
series = series(:);
series = series - mean(series);
n = numel(series);
denom = sum(series.^2);

acf_vals = zeros(1, max_lag+1);
acf_vals(1) = 1;

if denom == 0
    return;
end

for lag = 1:max_lag
    acf_vals(lag+1) = (series(1:n-lag)' * series(1+lag:n)) / denom;
end
end