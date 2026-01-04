function samples = dirichlet_sample(alpha, n, seed)

if nargin > 2 && ~isempty(seed)
    rng(seed, 'twister'); 
end

samples = gamrnd(repmat(alpha, n, 1), 1, n, length(alpha));
samples = samples ./ sum(samples, 2);