
clear all;
clc;
close all;


run('modified_params.m');

seed = 20251226;
rng(seed, 'twister'); 


sample_sizes = [200]; 

max_iterations = 10000;
tolerance = 1e-6;
burn_in_ratio = 0.4;


use_crn = true;
num_reps = 20;
use_parallel = true;
seed_rep_stride = 100000; 

results = struct('sample_size', {}, 'R_Z_1', {}, 'R_Z_2', {}, 'R_Z_3', {}, 'R_Z_4', {}, 'r_hat', {}, 'Rs_hat', {}, ...
    'convergence_results_1', {}, 'convergence_results_2', {}, 'convergence_results_3', {}, 'convergence_results_4', {}, ...
    'runtime_info_1', {}, 'runtime_info_2', {}, 'runtime_info_3', {}, 'runtime_info_4', {}, ...
    'bias_Rs', {}, 'rmse_Rs', {}, 'mae_Rs', {}, 'ci_95_Rs', {}, 'GR_Rs', {}, ...
    'all_chains_Rs', {}, 'true_Rs', {}, ...
    'num_reps', {}, 'use_parallel', {}, 'rep_seed_stride', {}, 'seed', {}, ...
    'seed_scenario_1_last', {}, 'seed_scenario_2_last', {}, 'seed_scenario_3_last', {}, 'seed_scenario_4_last', {}, ...
    'burn_in_ratio', {}, 'burn_in', {}, 'use_crn', {}, 'rep_last', {}, ...
    'R_Z_1_reps', {}, 'R_Z_2_reps', {}, 'R_Z_3_reps', {}, 'R_Z_4_reps', {}, ...
    'Rs_hat_reps', {}, 'posterior_mean_Rs_reps', {}, 'GR_Rs_reps', {}, 'rep_total_runtime', {});

true_Rs = 0.998062;


for i = 1:length(sample_sizes)
    fprintf('Running simulation for sample size M = %d...\n', sample_sizes(i));
    
   
    current_burn_in = floor(max_iterations * burn_in_ratio);

 
    mae_rep = zeros(num_reps, 1);
    rmse_rep = zeros(num_reps, 1);
    bias_rep = zeros(num_reps, 1);
    post_mean_rep = zeros(num_reps, 1);
    ci_low_rep = zeros(num_reps,1);
    ci_high_rep = zeros(num_reps,1);
    R_Z_1_rep = zeros(num_reps, 1);
    R_Z_2_rep = zeros(num_reps, 1);
    R_Z_3_rep = zeros(num_reps, 1);
    R_Z_4_rep = zeros(num_reps, 1);
    Rs_hat_rep = zeros(num_reps, 1);
    GR_Rs_rep = zeros(num_reps, 1);
    r_hat_rep = zeros(4, num_reps);
    all_chains_Rs_rep = cell(num_reps, 1);
    merged_samples_rep = cell(num_reps, 1);
    merged_samples_vector_rep = cell(num_reps, 1);
    convergence_results_1_rep = cell(num_reps, 1);
    convergence_results_2_rep = cell(num_reps, 1);
    convergence_results_3_rep = cell(num_reps, 1);
    convergence_results_4_rep = cell(num_reps, 1);
    runtime_info_1_rep = cell(num_reps, 1);
    runtime_info_2_rep = cell(num_reps, 1);
    runtime_info_3_rep = cell(num_reps, 1);
    runtime_info_4_rep = cell(num_reps, 1);
    seed_scenario_1_rep = zeros(num_reps, 1);
    seed_scenario_2_rep = zeros(num_reps, 1);
    seed_scenario_3_rep = zeros(num_reps, 1);
    seed_scenario_4_rep = zeros(num_reps, 1);
    rep_total_runtime = zeros(num_reps, 1);


   
        parfor rep = 1:num_reps
            seed_base_rep = seed + seed_rep_stride * rep;
            seed_s1 = seed_base_rep + 1;
            seed_s2 = seed_base_rep + 11;
            seed_s3 = seed_base_rep + 21;
            seed_s4 = seed_base_rep + 31;

            [R1, conv1, rt1] = compute_markov_chain_new(...
                pi_l_1, delta_l_1, delta_l_2, ...
                gamma_li_1, rho_li_1, ...
                eta_lp_1, eta_lp_2,  ...
                xi_lp_1, xi_lp_2,  ...
                sample_sizes(i), max_iterations, tolerance, ...
                zs_alpha_l, zs_beta_l, zs_beta_2,  ...
                zs_A_li, zs_B_lp, zs_B_lp2,  ...
                seed_s1, burn_in_ratio, use_crn);

            [R2, conv2, rt2] = compute_markov_chain_new(...
                pi_2_1, delta_2_1, delta_2_2,  ...
                gamma_li_2, rho_li_2, ...
                eta_2p_1, eta_2p_2,  ...
                xi_2p_1, xi_2p_2,  ...
                sample_sizes(i), max_iterations, tolerance, ...
                zs_alpha2_l, zs_beta2_l, zs_beta2_2,  ...
                zs_A2_li, zs_B2_lp, zs_B2_lp2,  ...
                seed_s2, burn_in_ratio, use_crn);

            [R3, conv3, rt3] = compute_markov_chain_new(...
                pi_3_1, delta_3_1, delta_3_2,  ...
                gamma_li_3, rho_li_3, ...
                eta_3p_1, eta_3p_2,  ...
                xi_3p_1, xi_3p_2,  ...
                sample_sizes(i), max_iterations, tolerance, ...
                zs_alpha3_l, zs_beta3_l, zs_beta3_2,  ...
                zs_A3_li, zs_B3_lp, zs_B3_lp2,  ...
                seed_s3, burn_in_ratio, use_crn);

            [R4, conv4, rt4] = compute_markov_chain_new(...
                pi_4_1, delta_4_1, delta_4_2, ...
                gamma_li_4, rho_li_4, ...
                eta_4p_1, eta_4p_2, ...
                xi_4p_1, xi_4p_2,  ...
                sample_sizes(i), max_iterations, tolerance, ...
                zs_alpha4_l, zs_beta4_l, zs_beta4_2,  ...
                zs_A4_li, zs_B4_lp, zs_B4_lp2,  ...
                seed_s4, burn_in_ratio, use_crn);

            r_hat_local = zeros(4, 1);
            r_hat_local(1) = R1;
            r_hat_local(2) = (1 - R1) * R2;
            r_hat_local(3) = (1 - R1) * (1 - R2) * R3;
            r_hat_local(4) = (1 - R1) * (1 - R2) * (1 - R3) * R4;
            Rs_hat_local = sum(r_hat_local);

            R1_chain = conv1.chains_R_Z;
            R2_chain = conv2.chains_R_Z;
            R3_chain = conv3.chains_R_Z;
            R4_chain = conv4.chains_R_Z;
            all_chains_Rs_local = R1_chain ...
                + (1 - R1_chain) .* R2_chain ...
                + (1 - R1_chain) .* (1 - R2_chain) .* R3_chain ...
                + (1 - R1_chain) .* (1 - R2_chain) .* (1 - R3_chain) .* R4_chain;

            GR_Rs_local = gelman_rubin(all_chains_Rs_local(:, current_burn_in+1:end));
            merged_local = all_chains_Rs_local(:, current_burn_in+1:end);
            merged_vec_local = merged_local(:);
            post_mean_local = mean(merged_vec_local);

            bias_local = post_mean_local - true_Rs;
            rmse_local = sqrt(mean((merged_vec_local - true_Rs).^2));
            mae_local = mean(abs(merged_vec_local - true_Rs));

            R_Z_1_rep(rep) = R1;
            R_Z_2_rep(rep) = R2;
            R_Z_3_rep(rep) = R3;
            R_Z_4_rep(rep) = R4;
            Rs_hat_rep(rep) = Rs_hat_local;
            GR_Rs_rep(rep) = GR_Rs_local;
            r_hat_rep(:, rep) = r_hat_local;
            all_chains_Rs_rep{rep} = all_chains_Rs_local;
            merged_samples_rep{rep} = merged_local;
            merged_samples_vector_rep{rep} = merged_vec_local;
            convergence_results_1_rep{rep} = conv1;
            convergence_results_2_rep{rep} = conv2;
            convergence_results_3_rep{rep} = conv3;
            convergence_results_4_rep{rep} = conv4;
            runtime_info_1_rep{rep} = rt1;
            runtime_info_2_rep{rep} = rt2;
            runtime_info_3_rep{rep} = rt3;
            runtime_info_4_rep{rep} = rt4;
            seed_scenario_1_rep(rep) = seed_s1;
            seed_scenario_2_rep(rep) = seed_s2;
            seed_scenario_3_rep(rep) = seed_s3;
            seed_scenario_4_rep(rep) = seed_s4;
            rep_total_runtime(rep) = rt1.total_runtime + rt2.total_runtime + rt3.total_runtime + rt4.total_runtime;
            ci_rep = quantile(merged_vec_local, [0.025, 0.975]);
            ci_low_rep(rep) = ci_rep(1);
            ci_high_rep(rep) = ci_rep(2);
            mae_rep(rep) = mae_local;
            rmse_rep(rep) = rmse_local;
            bias_rep(rep) = bias_local;
            post_mean_rep(rep) = post_mean_local;
        end
  
    end

    
    mae_Rs = mean(mae_rep);
    rmse_Rs = mean(rmse_rep);
    bias_Rs = mean(bias_rep);
    posterior_mean_Rs = mean(post_mean_rep);
    ci_95_Rs_meanRep = [mean(ci_low_rep), mean(ci_high_rep)];
    
    rep_last = num_reps;
    convergence_results_1 = convergence_results_1_rep{rep_last};
    convergence_results_2 = convergence_results_2_rep{rep_last};
    convergence_results_3 = convergence_results_3_rep{rep_last};
    convergence_results_4 = convergence_results_4_rep{rep_last};
    runtime_info_1 = runtime_info_1_rep{rep_last};
    runtime_info_2 = runtime_info_2_rep{rep_last};
    runtime_info_3 = runtime_info_3_rep{rep_last};
    runtime_info_4 = runtime_info_4_rep{rep_last};
    seed_scenario_1_last = seed_scenario_1_rep(rep_last);
    seed_scenario_2_last = seed_scenario_2_rep(rep_last);
    seed_scenario_3_last = seed_scenario_3_rep(rep_last);
    seed_scenario_4_last = seed_scenario_4_rep(rep_last);
    all_chains_Rs = all_chains_Rs_rep{rep_last};
    merged_samples = merged_samples_rep{rep_last};
    merged_samples_vector = merged_samples_vector_rep{rep_last};
    GR_Rs = GR_Rs_rep(rep_last);


    R_Z_1 = mean(R_Z_1_rep);
    R_Z_2 = mean(R_Z_2_rep);
    R_Z_3 = mean(R_Z_3_rep);
    R_Z_4 = mean(R_Z_4_rep);

    r_hat = zeros(4, 1);
    r_hat(1) = R_Z_1;
    r_hat(2) = (1 - R_Z_1) * R_Z_2;
    r_hat(3) = (1 - R_Z_1) * (1 - R_Z_2) * R_Z_3;
    r_hat(4) = (1 - R_Z_1) * (1 - R_Z_2) * (1 - R_Z_3) * R_Z_4;
    Rs_hat = sum(r_hat);

    
    ci_95_Rs = quantile(merged_samples_vector, [0.025, 0.975]);
    
    
    results(i).sample_size = sample_sizes(i);
    results(i).R_Z_1 = R_Z_1;
    results(i).R_Z_2 = R_Z_2;
    results(i).R_Z_3 = R_Z_3;
    results(i).R_Z_4 = R_Z_4;
    results(i).r_hat = r_hat;
    results(i).Rs_hat = Rs_hat;
    results(i).convergence_results_1 = convergence_results_1;
    results(i).convergence_results_2 = convergence_results_2;
    results(i).convergence_results_3 = convergence_results_3;
    results(i).convergence_results_4 = convergence_results_4;
    results(i).runtime_info_1 = runtime_info_1;
    results(i).runtime_info_2 = runtime_info_2;
    results(i).runtime_info_3 = runtime_info_3;
    results(i).runtime_info_4 = runtime_info_4;
    results(i).bias_Rs = bias_Rs;
    results(i).rmse_Rs = rmse_Rs;
    results(i).mae_Rs = mae_Rs;
    results(i).ci_95_Rs = ci_95_Rs;
    results(i).GR_Rs = GR_Rs;
    results(i).all_chains_Rs = all_chains_Rs;
    results(i).true_Rs = true_Rs;
    results(i).num_reps = num_reps;
    results(i).use_parallel = use_parallel;
    results(i).rep_seed_stride = seed_rep_stride;
    results(i).seed = seed;
    results(i).seed_scenario_1_last = seed_scenario_1_last;
    results(i).seed_scenario_2_last = seed_scenario_2_last;
    results(i).seed_scenario_3_last = seed_scenario_3_last;
    results(i).seed_scenario_4_last = seed_scenario_4_last;
    results(i).burn_in_ratio = burn_in_ratio;
    results(i).burn_in = current_burn_in;
    results(i).use_crn = use_crn;
    results(i).rep_last = rep_last;
    results(i).R_Z_1_reps = R_Z_1_rep;
    results(i).R_Z_2_reps = R_Z_2_rep;
    results(i).R_Z_3_reps = R_Z_3_rep;
    results(i).R_Z_4_reps = R_Z_4_rep;
    results(i).Rs_hat_reps = Rs_hat_rep;
    results(i).posterior_mean_Rs_reps = post_mean_rep;
    results(i).GR_Rs_reps = GR_Rs_rep;
    results(i).rep_total_runtime = rep_total_runtime;
    results(i).ci_95_Rs_meanRep = ci_95_Rs_meanRep;
    
    fprintf('\n========================================\n');
    fprintf('Simulation Results for Sample Size M = %d\n', sample_sizes(i));

  

     fprintf('[Subsystem Reliability Estimates]\n');
    fprintf('  R_Z_1 (mean over rep) = %.6f\n', R_Z_1);
    fprintf('  R_Z_2 (mean over rep) = %.6f\n', R_Z_2);
    fprintf('  R_Z_3 (mean over rep) = %.6f\n', R_Z_3);
    fprintf('  R_Z_4 (mean over rep) = %.6f\n\n', R_Z_4);
   
    
    fprintf('\n');
    
    fprintf('[System Total Reliability]\n');
    fprintf('  Rs_hat (mean over rep, plugin)     = %.6f\n', Rs_hat);
    fprintf('  posterior_mean_Rs (mean over rep)  = %.6f\n', posterior_mean_Rs);
    fprintf('  True value                   = %.6f\n', true_Rs);
    fprintf('  Bias (over rep)              = %.6f\n', bias_Rs);
    fprintf('  MAE (over rep)               = %.6f\n', mae_Rs);
    fprintf('  RMSE (over rep)              = %.6f\n', rmse_Rs);
    fprintf('  ci_95_Rs_meanRep         = [%.6f, %.6f]\n', ci_95_Rs_meanRep (1), ci_95_Rs_meanRep (2));
    fprintf('  95%% CI (last rep posterior)  = [%.6f, %.6f]\n', ci_95_Rs(1), ci_95_Rs(2));
    fprintf('  GR (Rs, last rep)            = %.4f\n', GR_Rs);
    ess_rs = calculate_ess(merged_samples);
    fprintf('  ESS (Rs, last rep)           = %.0f\n\n', ess_rs);
    
    fprintf('[Runtime]\n');
    fprintf('  Subsystem 1 (last rep): %.2f seconds\n', runtime_info_1.total_runtime);
    fprintf('  Subsystem 2 (last rep): %.2f seconds\n', runtime_info_2.total_runtime);
    fprintf('  Subsystem 3 (last rep): %.2f seconds\n', runtime_info_3.total_runtime);
    fprintf('  Subsystem 4 (last rep): %.2f seconds\n', runtime_info_4.total_runtime);
    fprintf('  Total (last rep):       %.2f seconds\n', rep_total_runtime(rep_last));
    fprintf('  Mean total over rep:    %.2f seconds\n', mean(rep_total_runtime));
    fprintf('  Effective posterior samples (ESS): R_Z_1=%.0f, R_Z_2=%.0f, R_Z_3=%.0f, R_Z_4=%.0f, Rs=%.0f\n\n', ...
        convergence_results_1.ESS_R_Z, convergence_results_2.ESS_R_Z, convergence_results_3.ESS_R_Z, convergence_results_4.ESS_R_Z, ess_rs);
    
    fprintf('[MCMC Configuration]\n');
    fprintf('  Number of chains:  %d\n', convergence_results_1.num_chains);
    fprintf('  Chain length:      %d\n', convergence_results_1.chain_length);
    fprintf('  Burn-in period:    %d (%.1f%%)\n', convergence_results_1.burn_in, convergence_results_1.burn_in_ratio*100);
    fprintf('  Thinning:          %d\n', convergence_results_1.thinning);
    fprintf('  Random seed:       %d\n\n', seed);
  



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
    results(idx).convergence_results_4
};


all_chains_Rs = results(idx).all_chains_Rs;
max_iterations = size(all_chains_Rs, 2);
generate_convergence_plots(results);


generate_posterior_diagnostics(results);


generate_combined_gr_plot(subsystem_results, all_chains_Rs, max_iterations);

fprintf('\n========================================\n');
fprintf('Simulation completed!\n');
fprintf('========================================\n\n');


