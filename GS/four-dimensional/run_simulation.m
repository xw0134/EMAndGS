
clear all;
clc;
close all;


run('modified_params.m');



seed = 20251229;
rng(seed, 'twister'); 

sample_sizes = [50 100 150 200]; 

num_replications = 20;


max_iterations = 10000; 
tolerance = 1e-6;


burn_in_ratio = 0.40;   
thinning = 1;           
use_crn = true;      




results = struct('sample_size', {}, 'R_Z_1', {}, 'R_Z_2', {}, 'R_Z_3', {}, 'r_hat', {}, 'Rs_hat', {}, ...
    'convergence_results_1', {}, 'convergence_results_2', {}, 'convergence_results_3', {}, ...
    'runtime_info_1', {}, 'runtime_info_2', {}, 'runtime_info_3', {}, ...
    'bias_Rs', {}, 'rmse_Rs', {}, 'mae_Rs', {}, 'ci_95_Rs', {}, 'GR_Rs', {});

true_Rs = 0.999519; 



for i = 1:length(sample_sizes)
    fprintf('Running simulation for sample size M = %d...\n', sample_sizes(i));
    
    
    current_burn_in = floor(max_iterations * burn_in_ratio);

   
    mae_rep = zeros(num_replications, 1);
    rmse_rep = zeros(num_replications, 1);
    bias_rep = zeros(num_replications, 1);
    post_mean_rep = zeros(num_replications, 1);

    L_rep = zeros(num_replications, 1);   
    U_rep = zeros(num_replications, 1); 
    
    R_Z_1_rep = zeros(num_replications, 1);
    R_Z_2_rep = zeros(num_replications, 1);
    R_Z_3_rep = zeros(num_replications, 1);
    Rs_hat_rep = zeros(num_replications, 1);
    GR_Rs_rep = zeros(num_replications, 1);
    ci_95_Rs_rep = zeros(num_replications, 2);
    seed_scenario_1_rep = zeros(num_replications, 1);
    seed_scenario_2_rep = zeros(num_replications, 1);
    seed_scenario_3_rep = zeros(num_replications, 1);


    r_hat_rep = cell(num_replications, 1);
    merged_samples_rep = cell(num_replications, 1);
    all_chains_Rs_rep = cell(num_replications, 1);
    convergence_results_1_rep = cell(num_replications, 1);
    convergence_results_2_rep = cell(num_replications, 1);
    convergence_results_3_rep = cell(num_replications, 1);
    runtime_info_1_rep = cell(num_replications, 1);
    runtime_info_2_rep = cell(num_replications, 1);
    runtime_info_3_rep = cell(num_replications, 1);

    parfor rep = 1:num_replications
        seed_base_rep = seed + 100000 * rep; 
    
    
    seed_scenario_1 = seed_base_rep + 1;
    [R_Z_1, convergence_results_1, runtime_info_1] = compute_markov_chain_new(... 
        pi_l_1, delta_l_1, delta_l_2, delta_l_3, ...
        gamma_li_1, rho_li_1, ...
        eta_lp_1, eta_lp_2, eta_lp_3, ...
        xi_lp_1, xi_lp_2, xi_lp_3, ...
        sample_sizes(i), max_iterations, tolerance, ...
        zs_alpha_l, zs_beta_l, zs_beta_2, zs_beta_3, ...
        zs_A_li, zs_B_lp, zs_B_lp2, zs_B_lp3, ...
        seed_scenario_1, burn_in_ratio, use_crn); % deterministic seed; fixed burn-in; CRN on/off
    
    
    seed_scenario_2 = seed_base_rep + 11;
    [R_Z_2, convergence_results_2, runtime_info_2] = compute_markov_chain_new(... 
        pi_2_1, delta_2_1, delta_2_2, delta_2_3, ...
        gamma_li_2, rho_li_2, ...
        eta_2p_1, eta_2p_2, eta_2p_3, ...
        xi_2p_1, xi_2p_2, xi_2p_3, ...
        sample_sizes(i), max_iterations, tolerance, ...
        zs_alpha2_l, zs_beta2_l, zs_beta2_2, zs_beta2_3, ...
        zs_A2_li, zs_B2_lp, zs_B2_lp2, zs_B2_lp3, ...
        seed_scenario_2, burn_in_ratio, use_crn); 
    
    seed_scenario_3 = seed_base_rep + 21;
    [R_Z_3, convergence_results_3, runtime_info_3] = compute_markov_chain_new(... 
        pi_3_1, delta_3_1, delta_3_2, delta_3_3, ...
        gamma_li_3, rho_li_3, ...
        eta_3p_1, eta_3p_2, eta_3p_3, ...
        xi_3p_1, xi_3p_2, xi_3p_3, ...
        sample_sizes(i), max_iterations, tolerance, ...
        zs_alpha3_l, zs_beta3_l, zs_beta3_2, zs_beta3_3, ...
        zs_A3_li, zs_B3_lp, zs_B3_lp2, zs_B3_lp3, ...
        seed_scenario_3, burn_in_ratio, use_crn); 
    
   
    r_hat = zeros(3, 1);
    r_hat(1) = R_Z_1;
    r_hat(2) = (1 - R_Z_1) * R_Z_2;
    r_hat(3) = (1 - R_Z_1) * (1 - R_Z_2) * R_Z_3;
    
  
    Rs_hat = sum(r_hat);
    
    
    num_chains = 3;
    all_chains_Rs = zeros(num_chains, max_iterations);
    
   
    for chain = 1:num_chains
       
        R_Z_1_chain = convergence_results_1.chains_R_Z(chain, :);
        R_Z_2_chain = convergence_results_2.chains_R_Z(chain, :);
        R_Z_3_chain = convergence_results_3.chains_R_Z(chain, :);
        
       
        for iter = 1:max_iterations
            r_hat1 = R_Z_1_chain(iter);
            r_hat2 = (1 - R_Z_1_chain(iter)) * R_Z_2_chain(iter);
            r_hat3 = (1 - R_Z_1_chain(iter)) * (1 - R_Z_2_chain(iter)) * R_Z_3_chain(iter);
            all_chains_Rs(chain, iter) = r_hat1 + r_hat2 + r_hat3;
        end
    end
    
  
    GR_Rs = gelman_rubin(all_chains_Rs(:, current_burn_in+1:end));
    
  
    merged_samples = all_chains_Rs(:, current_burn_in+1:end);
    merged_samples_vector = merged_samples(:);
    
   
    posterior_mean_Rs = mean(merged_samples_vector);
    

    bias_Rs = posterior_mean_Rs - true_Rs;
    
    
    rmse_Rs = sqrt(mean((merged_samples_vector - true_Rs).^2));
    
  
    mae_Rs = mean(abs(merged_samples_vector - true_Rs));
    
  
    ci_95_Rs = quantile(merged_samples_vector, [0.025, 0.975]);

    
    mae_rep(rep) = mae_Rs;
    rmse_rep(rep) = rmse_Rs;
    bias_rep(rep) = bias_Rs;
    post_mean_rep(rep) = posterior_mean_Rs;

   
    R_Z_1_rep(rep) = R_Z_1;
    R_Z_2_rep(rep) = R_Z_2;
    R_Z_3_rep(rep) = R_Z_3;
    Rs_hat_rep(rep) = Rs_hat;
    GR_Rs_rep(rep) = GR_Rs;
    ci_95_Rs_rep(rep, :) = ci_95_Rs;
    seed_scenario_1_rep(rep) = seed_scenario_1;
    seed_scenario_2_rep(rep) = seed_scenario_2;
    seed_scenario_3_rep(rep) = seed_scenario_3;
     ci_rep = quantile(merged_samples_vector, [0.025, 0.975]);
        L_rep(rep) = ci_rep(1);
        U_rep(rep) = ci_rep(2);
    
  
    if rep == num_replications
        r_hat_rep{rep} = r_hat;
        merged_samples_rep{rep} = merged_samples;
        all_chains_Rs_rep{rep} = all_chains_Rs;
        convergence_results_1_rep{rep} = convergence_results_1;
        convergence_results_2_rep{rep} = convergence_results_2;
        convergence_results_3_rep{rep} = convergence_results_3;
        runtime_info_1_rep{rep} = runtime_info_1;
        runtime_info_2_rep{rep} = runtime_info_2;
        runtime_info_3_rep{rep} = runtime_info_3;
    end

    end 

    
    R_Z_1 = R_Z_1_rep(end);
    R_Z_2 = R_Z_2_rep(end);
    R_Z_3 = R_Z_3_rep(end);
    Rs_hat = Rs_hat_rep(end);
    GR_Rs = GR_Rs_rep(end);
    ci_95_Rs = ci_95_Rs_rep(end, :);
    seed_scenario_1 = seed_scenario_1_rep(end);
    seed_scenario_2 = seed_scenario_2_rep(end);
    seed_scenario_3 = seed_scenario_3_rep(end);
    r_hat = r_hat_rep{end};
    merged_samples = merged_samples_rep{end};
    all_chains_Rs = all_chains_Rs_rep{end};
    convergence_results_1 = convergence_results_1_rep{end};
    convergence_results_2 = convergence_results_2_rep{end};
    convergence_results_3 = convergence_results_3_rep{end};
    runtime_info_1 = runtime_info_1_rep{end};
    runtime_info_2 = runtime_info_2_rep{end};
    runtime_info_3 = runtime_info_3_rep{end};

    mae_Rs = mean(mae_rep);
    rmse_Rs = mean(rmse_rep);
    bias_Rs = mean(bias_rep);
    posterior_mean_Rs = mean(post_mean_rep);
     L_bar = mean(L_rep);
    U_bar = mean(U_rep);
    
    results(i).sample_size = sample_sizes(i);
    results(i).R_Z_1 = R_Z_1;
    results(i).R_Z_2 = R_Z_2;
    results(i).R_Z_3 = R_Z_3;
    results(i).r_hat = r_hat;
    results(i).Rs_hat = Rs_hat;
    results(i).convergence_results_1 = convergence_results_1;
    results(i).convergence_results_2 = convergence_results_2;
    results(i).convergence_results_3 = convergence_results_3;
    results(i).runtime_info_1 = runtime_info_1;
    results(i).runtime_info_2 = runtime_info_2;
    results(i).runtime_info_3 = runtime_info_3;
    results(i).bias_Rs = bias_Rs;
    results(i).rmse_Rs = rmse_Rs;
    results(i).mae_Rs = mae_Rs;
    results(i).ci_95_Rs = ci_95_Rs;
    results(i).GR_Rs = GR_Rs;
    results(i).all_chains_Rs = all_chains_Rs;
    results(i).true_Rs = true_Rs;
    results(i).seed_base = seed;
    results(i).seed_scenario_1 = seed_scenario_1;
    results(i).seed_scenario_2 = seed_scenario_2;
    results(i).seed_scenario_3 = seed_scenario_3;
    results(i).burn_in_ratio = burn_in_ratio;
    results(i).burn_in = current_burn_in;
    results(i).thinning = thinning;
    results(i).use_crn = use_crn;

   
    results(i).num_replications = num_replications;
    results(i).mae_Rs_rep = mae_rep;
    results(i).rmse_Rs_rep = rmse_rep;
    results(i).bias_Rs_rep = bias_rep;
    
   
    fprintf('\n========================================\n');
    fprintf('Simulation Results for Sample Size M = %d\n', sample_sizes(i));
    fprintf('========================================\n\n');
    
  
    
    fprintf('[System Total Reliability]\n');
    fprintf('  Rs_hat (point estimate)      = %.6f\n', Rs_hat);
    fprintf('  posterior_mean_Rs            = %.6f\n', posterior_mean_Rs);
    fprintf('  True value                   = %.6f\n', true_Rs);
    fprintf('  Bias                         = %.6f\n', bias_Rs);
    fprintf('  RMSE                         = %.6f\n', rmse_Rs);
    fprintf('  MAE                          = %.6f\n', mae_Rs);
    fprintf('  95%% CI (avg endpoints over %d reps) = [%.6f, %.6f]\n', num_replications, L_bar, U_bar);
    fprintf('  95%% CI                       = [%.6f, %.6f]\n', ci_95_Rs(1), ci_95_Rs(2));
    fprintf('  R-hat (Rs)                   = %.6f\n', GR_Rs);
    ess_rs = calculate_ess(merged_samples);
    fprintf('  ESS (Rs)                     = %.0f\n\n', ess_rs);
    
    fprintf('[Runtime]\n');
    fprintf('  Scenario/SubSystem 1 (total across chains): %.2f seconds\n', runtime_info_1.total_runtime);
    fprintf('  Scenario/SubSystem 2 (total across chains): %.2f seconds\n', runtime_info_2.total_runtime);
    fprintf('  Scenario/SubSystem 3 (total across chains): %.2f seconds\n', runtime_info_3.total_runtime);
    total_time = runtime_info_1.total_runtime + runtime_info_2.total_runtime + runtime_info_3.total_runtime;
    fprintf('  Total:       %.2f seconds\n\n', total_time);
    fprintf('  GPU used:    %s\n', mat2str(isfield(runtime_info_1, 'gpu_used') && runtime_info_1.gpu_used));
    fprintf('  GPU parts:   %s\n\n', strjoin(runtime_info_1.gpu_accelerated_parts, ', '));
    
    fprintf('[MCMC Configuration]\n');
    fprintf('  Number of chains:  %d\n', convergence_results_1.num_chains);
    fprintf('  Chain length:      %d\n', convergence_results_1.chain_length);
    fprintf('  Burn-in period:    %d (%.1f%%)\n', current_burn_in, burn_in_ratio*100);
    fprintf('  Thinning:          %d\n', thinning);
    fprintf('  Use CRN:           %s\n', mat2str(use_crn));
    fprintf('  Random seed:       %d\n\n', seed);
  
end

fprintf('\n========================================\n');
fprintf('Generating reports and convergence diagnostic plots...\n');
fprintf('========================================\n\n');

    

sample_sizes = [results.sample_size];

if length(sample_sizes) == 1
    
    idx = 1;
else
    
    [~, idx] = max(sample_sizes);
end


subsystem_results = {
    results(idx).convergence_results_1;
    results(idx).convergence_results_2;
    results(idx).convergence_results_3
};

all_chains_Rs = results(idx).all_chains_Rs;
max_iterations = size(all_chains_Rs, 2);


generate_convergence_plots(results);


generate_posterior_diagnostics(results);


generate_combined_gr_plot(subsystem_results, all_chains_Rs, max_iterations);

