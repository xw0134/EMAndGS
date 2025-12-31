function [R_Z_1, convergence_results, runtime_info] = compute_markov_chain_new(...
    pi_l, delta_l, delta_2, delta_3, ...
    gamma_li, rho_li, ...
    eta_lp, eta_lp2, eta_lp3, ...
    xi_lp, xi_lp2, xi_lp3, ...
    M, max_iterations, tolerance, ...
    zs_alpha_l, zs_beta_l, zs_beta_2, zs_beta_3, ...
    zs_A_li, zs_B_lp, zs_B_lp2, zs_B_lp3, ...
    seed, burn_in_ratio, crn_arg) 
    
   
    if nargin < 25 || isempty(burn_in_ratio)
        burn_in_ratio = 0.4; 
    end
    
  
    use_crn = true;
    fixed_sample_seed = [];
    if nargin >= 26 && ~isempty(crn_arg)
        if islogical(crn_arg) || (isscalar(crn_arg) && isnumeric(crn_arg) && (crn_arg == 0 || crn_arg == 1))
            use_crn = logical(crn_arg);
        elseif isnumeric(crn_arg) && isscalar(crn_arg)
            fixed_sample_seed = crn_arg;
            use_crn = true; 
        else
            error('compute_markov_chain_new:InvalidCRNArg', ...
                'The 26th argument must be logical use_crn or a numeric scalar fixed_sample_seed.');
        end
    end

start_time = tic;


if nargin < 24 || isempty(seed)
    seed = 12345; 
end


saved_state = rng;

rng(seed, 'twister'); 


runtime_info = struct();
runtime_info.cpu_accelerated_parts = {'Sample generation (GenerateSamplesParallel)', 'Markov chain simulation', 'Parameter updates'};
runtime_info.total_runtime = 0;
runtime_info.per_chain_runtime = zeros(3, 1);
runtime_info.effective_posterior_samples = []; 
runtime_info.use_crn = use_crn;
runtime_info.fixed_sample_seed = [];
runtime_info.gpu_used = false;
runtime_info.gpu_accelerated_parts = {};
true_R_Z = 0; 


function Z_l_comp = compute_Z_l(alpha, A, tX, beta, B, m, n)
    
    alpha = alpha(:)';
    beta  = beta(:)';
    tX    = tX(:);
    e_n = ones(n, 1);
    alpha_beta = kron(beta, alpha);
    B_A = kron(B, A);
    e_tX = kron(e_n, tX);         
    
    
    Mmat = eye(m*n) - B_A;
    cond_thresh = 1e8;
    if rcond(Mmat) < 1/cond_thresh
        lambda = 1e-8;
        Mmat = Mmat + lambda * eye(m*n);
    end
    Z_l_comp = alpha_beta * (Mmat \ e_tX);
end


m = size(gamma_li, 1);
n = size(eta_lp, 1);


num_chains = 3;


chains_R_Z = zeros(num_chains, max_iterations);
chains_R_Z_l1 = zeros(num_chains, max_iterations);
chains_R_Z_l2 = zeros(num_chains, max_iterations);
chains_R_Z_l3 = zeros(num_chains, max_iterations);
chains_alpha = cell(num_chains, 1);
chains_beta = cell(num_chains, 1);
chains_B_lp = cell(num_chains, 1);
chains_A_li = cell(num_chains, 1);

burn_in = floor(max_iterations * burn_in_ratio);


if ~isempty(fixed_sample_seed)
    sample_seed_O = fixed_sample_seed;
else
    if use_crn
        sample_seed_O = seed + 10000;
    else
        sample_seed_O = seed + 10000 + M;
    end
end
runtime_info.fixed_sample_seed = sample_seed_O;
saved_state_O = rng;
rng(sample_seed_O, 'twister');


samples_alpha_fixed = GenerateSamplesParallel(zs_alpha_l, zs_A_li(:, 1:m), zs_A_li(:, m+1), M, sample_seed_O);
samples_beta_fixed  = GenerateSamplesParallel(zs_beta_l,  zs_B_lp(:, 1:n),  zs_B_lp(:, n+1),  M, sample_seed_O + 1);


n2 = size(eta_lp2, 1);
n3 = size(eta_lp3, 1);
samples_beta2_fixed = GenerateSamplesParallel(zs_beta_2, zs_B_lp2(:, 1:n2), zs_B_lp2(:, n2+1), M, sample_seed_O + 2);
samples_beta3_fixed = GenerateSamplesParallel(zs_beta_3, zs_B_lp3(:, 1:n3), zs_B_lp3(:, n3+1), M, sample_seed_O + 3);

rng(saved_state_O);


for chain = 1:num_chains
   
    chain_start_time = tic;
    
    
    chain_seed = seed + chain;
    rng(chain_seed, 'twister');
    
    
    alpha_l = dirichlet_sample(pi_l, 1, chain_seed);
    beta_l =dirichlet_sample(delta_l, 1, chain_seed + 1);
    beta_2 = dirichlet_sample(delta_2, 1, chain_seed + 2);
    beta_3 = dirichlet_sample(delta_3, 1, chain_seed + 3);
    
   
    A_li = zeros(m, m+1);
    for i = 1:m
        A_li(i, :) = dirichlet_sample([gamma_li(i, :) rho_li(i)], 1, chain_seed + 10*i);
    end
    
  
    B_lp = zeros(n, n+1);
    for p = 1:n
        B_lp(p, :) = dirichlet_sample([eta_lp(p, :) xi_lp(p)], 1, chain_seed + 20*p);
    end

    
    B_lp2 = zeros(n2, n2+1);
    for p = 1:n2
        B_lp2(p, :) = dirichlet_sample([eta_lp2(p, :) xi_lp2(p)], 1, chain_seed + 30*p);
    end

   
    B_lp3 = zeros(n3, n3+1);
    for p = 1:n3
        B_lp3(p, :) = dirichlet_sample([eta_lp3(p, :) xi_lp3(p)], 1, chain_seed + 40*p);
    end
    
    
    chains_alpha{chain} = zeros(max_iterations, length(alpha_l));
    chains_beta{chain} = zeros(max_iterations, length(beta_l));
    chains_B_lp{chain} = zeros(max_iterations, size(B_lp, 1)*size(B_lp, 2));
    chains_A_li{chain} = zeros(max_iterations, size(A_li, 1)*size(A_li, 2));
    
   
    for iteration = 1:max_iterations
        
        iter_seed = chain_seed + 1000*iteration;
        rng(iter_seed, 'twister');
        
        
        [T_alpha, N_ij_l, N_i_l] = simulate_markov_chain_from_samples(A_li(:, 1:m), alpha_l, A_li(:, m+1), samples_alpha_fixed);
        [S_p_l, Q_pq_l, K_p_l] = simulate_markov_chain_from_samples(B_lp(:, 1:n), beta_l, B_lp(:, n+1), samples_beta_fixed);
        [S_p_2, Q_pq_2, K_p_2] = simulate_markov_chain_from_samples(B_lp2(:, 1:n2), beta_2, B_lp2(:, n2+1), samples_beta2_fixed);
        [S_p_3, Q_pq_3, K_p_3] = simulate_markov_chain_from_samples(B_lp3(:, 1:n3), beta_3, B_lp3(:, n3+1), samples_beta3_fixed);
        
       
        pi_l_updated = pi_l + T_alpha;
        alpha_l = dirichlet_sample(pi_l_updated, 1, iter_seed + 10);
        for i = 1:m
            gamma_l_i_updated = gamma_li(i, :) + N_ij_l(i, :);
            gamma_l_i_updated(end+1) = rho_li(i) + N_i_l(i);
            A_li(i, :) = dirichlet_sample(gamma_l_i_updated, 1, iter_seed + 10 + i);
        end
        
        delta_l_updated = delta_l + S_p_l;
        beta_l = dirichlet_sample(delta_l_updated, 1, iter_seed + 20);
        for p = 1:n
            eta_l_p_updated = eta_lp(p, :) + Q_pq_l(p, :);
            eta_l_p_updated(end+1) = xi_lp(p) + K_p_l(p);
            B_lp(p, :) = dirichlet_sample(eta_l_p_updated, 1, iter_seed + 20 + p);
        end
        
        delta_2_updated = delta_2 + S_p_2;
        beta_2 = dirichlet_sample(delta_2_updated, 1, iter_seed + 30);
        for p = 1:n2
            eta_2_p_updated = eta_lp2(p, :) + Q_pq_2(p, :);
            eta_2_p_updated(end+1) = xi_lp2(p) + K_p_2(p);
            B_lp2(p, :) = dirichlet_sample(eta_2_p_updated, 1, iter_seed + 30 + p);
        end
        
        delta_3_updated = delta_3 + S_p_3;
        beta_3 = dirichlet_sample(delta_3_updated, 1, iter_seed + 40);
        for p = 1:n3
            eta_3_p_updated = eta_lp3(p, :) + Q_pq_3(p, :);
            eta_3_p_updated(end+1) = xi_lp3(p) + K_p_3(p);
            B_lp3(p, :) = dirichlet_sample(eta_3_p_updated, 1, iter_seed + 40 + p);
        end
        
       
        R_Z_l_1 = 1 - compute_Z_l(alpha_l, A_li(:, 1:m), A_li(:, m+1), beta_l, B_lp(:, 1:n), m, n);
        R_Z_l_2 = 1 - compute_Z_l(alpha_l, A_li(:, 1:m), A_li(:, m+1), beta_2, B_lp2(:, 1:n2), m, n2);
        R_Z_l_3 = 1 - compute_Z_l(alpha_l, A_li(:, 1:m), A_li(:, m+1), beta_3, B_lp3(:, 1:n3), m, n3);
        R_Z_chain = 1 - (R_Z_l_1 * R_Z_l_2 * R_Z_l_3);
        
       
        chains_R_Z(chain, iteration) = R_Z_chain;
        chains_R_Z_l1(chain, iteration) = R_Z_l_1;
        chains_R_Z_l2(chain, iteration) = R_Z_l_2;
        chains_R_Z_l3(chain, iteration) = R_Z_l_3;
        chains_alpha{chain}(iteration, :) = alpha_l;
        chains_beta{chain}(iteration, :) = beta_l;
        chains_B_lp{chain}(iteration, :) = B_lp(:)';
        chains_A_li{chain}(iteration, :) = A_li(:)';
        
       
    end
    
  
    runtime_info.per_chain_runtime(chain) = toc(chain_start_time);
end


all_chains_R_Z_l1 = chains_R_Z_l1;
all_chains_R_Z_l2 = chains_R_Z_l2;
all_chains_R_Z_l3 = chains_R_Z_l3;

R_Z_1 = mean(chains_R_Z(:, burn_in+1:end), 'all');

convergence_results = struct();


convergence_results.GR_R_Z = gelman_rubin(chains_R_Z(:, burn_in+1:end)); 
convergence_results.GR_R_Z_l1 = gelman_rubin(all_chains_R_Z_l1(:, burn_in+1:end)); 
convergence_results.GR_R_Z_l2 = gelman_rubin(all_chains_R_Z_l2(:, burn_in+1:end)); 
convergence_results.GR_R_Z_l3 = gelman_rubin(all_chains_R_Z_l3(:, burn_in+1:end));


convergence_results.ESS_R_Z = calculate_ess(chains_R_Z(:, burn_in+1:end)); 
convergence_results.ESS_R_Z_l1 = calculate_ess(all_chains_R_Z_l1(:, burn_in+1:end)); 
convergence_results.ESS_R_Z_l2 = calculate_ess(all_chains_R_Z_l2(:, burn_in+1:end));
convergence_results.ESS_R_Z_l3 = calculate_ess(all_chains_R_Z_l3(:, burn_in+1:end));


convergence_results.num_chains = num_chains;
convergence_results.chain_length = max_iterations;
convergence_results.burn_in = burn_in;
convergence_results.burn_in_ratio = burn_in_ratio;
convergence_results.thinning = 1;
convergence_results.fixed_sample_seed = sample_seed_O;


convergence_results.chains_R_Z = chains_R_Z;
convergence_results.chains_R_Z_l1 = all_chains_R_Z_l1;
convergence_results.chains_R_Z_l2 = all_chains_R_Z_l2;
convergence_results.chains_R_Z_l3 = all_chains_R_Z_l3;
convergence_results.chains_alpha = chains_alpha;
convergence_results.chains_beta = chains_beta;
convergence_results.chains_B_lp = chains_B_lp;
convergence_results.chains_A_li = chains_A_li;

runtime_info.effective_posterior_samples = convergence_results.ESS_R_Z;


runtime_info.total_runtime = toc(start_time);

rng(saved_state);
end

