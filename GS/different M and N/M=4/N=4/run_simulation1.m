
clear all;
clc;
close all;


run('modified_params.m');


seed = 20251229;
rng(seed, 'twister');

sample_sizes = [200];

max_iterations = 10000;
tolerance = 1e-6;
burn_in_ratio = 0.40;
thinning = 1; 

use_crn = true;


num_reps = 20;             
use_parallel = true;       
seed_rep_stride = 100000;  


true_Rs = 0.999999;

results = struct('sample_size', {}, ...
    'R_Z_1', {}, 'R_Z_2', {}, 'R_Z_3', {}, 'R_Z_4', {}, ...
    'r_hat', {}, 'Rs_hat', {}, 'all_chains_Rs', {}, 'true_Rs', {}, ...
    'convergence_results_1', {}, 'convergence_results_2', {}, 'convergence_results_3', {}, 'convergence_results_4', {}, ...
    'runtime_info_1', {}, 'runtime_info_2', {}, 'runtime_info_3', {}, 'runtime_info_4', {}, ...
    'bias_Rs', {}, 'rmse_Rs', {}, 'mae_Rs', {}, 'ci_95_Rs', {}, 'GR_Rs', {}, 'ESS_Rs', {}, ...
    'posterior_mean_Rs', {}, 'burn_in', {}, 'burn_in_ratio', {}, ...
    'num_chains', {}, 'chain_length', {}, 'thinning', {}, ...
    'num_reps', {}, 'use_parallel', {}, 'rep_seed_stride', {}, 'use_crn', {}, ...
    'R_Z_1_reps', {}, 'R_Z_2_reps', {}, 'R_Z_3_reps', {}, 'R_Z_4_reps', {}, ...
    'Rs_hat_reps', {}, 'posterior_mean_Rs_reps', {}, ...
    'rep_total_runtime', {}, ...
    'seed', {}, 'seed_sub1_last', {}, 'seed_sub2_last', {}, 'seed_sub3_last', {}, 'seed_sub4_last', {}, ...
    'rep_last', {});

num_subsystems = 4;
num_chains = 3;
for s = 1:length(sample_sizes)
    M = sample_sizes(s);
    fprintf('Running simulation for sample size M = %d...\n', M);

    current_burn_in = floor(max_iterations * burn_in_ratio);


    R_Z_1_rep = zeros(num_reps, 1);
    R_Z_2_rep = zeros(num_reps, 1);
    R_Z_3_rep = zeros(num_reps, 1);
    R_Z_4_rep = zeros(num_reps, 1);
    Rs_hat_rep = zeros(num_reps, 1);
    GR_Rs_rep = zeros(num_reps, 1);
    ESS_Rs_rep = zeros(num_reps, 1);
    post_mean_rep = zeros(num_reps, 1);
    bias_rep = zeros(num_reps, 1);
    rmse_rep = zeros(num_reps, 1);
    mae_rep = zeros(num_reps, 1);
    rep_total_runtime = zeros(num_reps, 1);
    ci_low_rep = zeros(num_reps,1);
    ci_high_rep = zeros(num_reps,1);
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
    seed_sub1_rep = zeros(num_reps, 1);
    seed_sub2_rep = zeros(num_reps, 1);
    seed_sub3_rep = zeros(num_reps, 1);
    seed_sub4_rep = zeros(num_reps, 1);

    

    
        parfor rep = 1:num_reps
            
            seed_base_rep = seed + seed_rep_stride * rep;
            seed_sub1 = seed_base_rep + 1;
            seed_sub2 = seed_base_rep + 11;
            seed_sub3 = seed_base_rep + 21;
            seed_sub4 = seed_base_rep + 31;

    
            [R1, conv1, rt1] = compute_markov_chain_new(...
                pi_l_1, delta_l_1, delta_l_2, delta_l_3, ...
                gamma_li_1, rho_li_1, ...
                eta_lp_1, eta_lp_2, eta_lp_3, ...
                xi_lp_1, xi_lp_2, xi_lp_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha_l, zs_beta_l, zs_beta_2, zs_beta_3, ...
                zs_A_li, zs_B_lp, zs_B_lp2, zs_B_lp3, ...
                seed_sub1, burn_in_ratio, use_crn, ...
                delta_l_4, eta_lp_4, xi_lp_4, zs_beta_4, zs_B_lp4);

            [R2, conv2, rt2] = compute_markov_chain_new(...
                pi_2_1, delta_2_1, delta_2_2, delta_2_3, ...
                gamma_li_2, rho_li_2, ...
                eta_2p_1, eta_2p_2, eta_2p_3, ...
                xi_2p_1, xi_2p_2, xi_2p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha2_l, zs_beta2_l, zs_beta2_2, zs_beta2_3, ...
                zs_A2_li, zs_B2_lp, zs_B2_lp2, zs_B2_lp3, ...
                seed_sub2, burn_in_ratio, use_crn, ...
                delta_2_4, eta_2p_4, xi_2p_4, zs_beta2_4, zs_B2_lp4);

            [R3, conv3, rt3] = compute_markov_chain_new(...
                pi_3_1, delta_3_1, delta_3_2, delta_3_3, ...
                gamma_li_3, rho_li_3, ...
                eta_3p_1, eta_3p_2, eta_3p_3, ...
                xi_3p_1, xi_3p_2, xi_3p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha3_l, zs_beta3_l, zs_beta3_2, zs_beta3_3, ...
                zs_A3_li, zs_B3_lp, zs_B3_lp2, zs_B3_lp3, ...
                seed_sub3, burn_in_ratio, use_crn, ...
                delta_3_4, eta_3p_4, xi_3p_4, zs_beta3_4, zs_B3_lp4);

            [R4, conv4, rt4] = compute_markov_chain_new(...
                pi_4_1, delta_4_1, delta_4_2, delta_4_3, ...
                gamma_li_4, rho_li_4, ...
                eta_4p_1, eta_4p_2, eta_4p_3, ...
                xi_4p_1, xi_4p_2, xi_4p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha4_l, zs_beta4_l, zs_beta4_2, zs_beta4_3, ...
                zs_A4_li, zs_B4_lp, zs_B4_lp2, zs_B4_lp3, ...
                seed_sub4, burn_in_ratio, use_crn, ...
                delta_4_4, eta_4p_4, xi_4p_4, zs_beta4_4, zs_B4_lp4);

           
            r_hat_local = zeros(num_subsystems, 1);
            r_hat_local(1) = R1;
            r_hat_local(2) = (1 - R1) * R2;
            r_hat_local(3) = (1 - R1) * (1 - R2) * R3;
            r_hat_local(4) = (1 - R1) * (1 - R2) * (1 - R3) * R4;
            Rs_hat_local = sum(r_hat_local);

      
            R1_chain = conv1.chains_R_Z;
            R2_chain = conv2.chains_R_Z;
            R3_chain = conv3.chains_R_Z;
            R4_chain = conv4.chains_R_Z;
            all_chains_Rs_local = R1_chain + (1 - R1_chain) .* R2_chain + ...
                (1 - R1_chain) .* (1 - R2_chain) .* R3_chain + ...
                (1 - R1_chain) .* (1 - R2_chain) .* (1 - R3_chain) .* R4_chain;

           
            merged_local = all_chains_Rs_local(:, current_burn_in+1:end);
            merged_vec_local = merged_local(:);
            posterior_mean_local = mean(merged_vec_local);
            bias_local = posterior_mean_local - true_Rs;
            rmse_local = sqrt(mean((merged_vec_local - true_Rs).^2));
            mae_local = mean(abs(merged_vec_local - true_Rs));
            GR_Rs_local = gelman_rubin(merged_local);
            fprintf('GR raw print (more digits): %.12f\n', GR_Rs_local);
            fprintf('Per-chain std: %s\n', mat2str(std(merged_local,0,2)', 6));
            fprintf('Max abs diff chain1-chain2: %.3e\n', max(abs(merged_local(1,:) - merged_local(2,:))));
            fprintf('Max abs diff chain1-chain3: %.3e\n', max(abs(merged_local(1,:) - merged_local(3,:))));
            ess_local = calculate_ess(merged_local);

            R_Z_1_rep(rep) = R1;
            R_Z_2_rep(rep) = R2;
            R_Z_3_rep(rep) = R3;
            R_Z_4_rep(rep) = R4;
            Rs_hat_rep(rep) = Rs_hat_local;
            GR_Rs_rep(rep) = GR_Rs_local;
            ESS_Rs_rep(rep) = ess_local;
            post_mean_rep(rep) = posterior_mean_local;
            bias_rep(rep) = bias_local;
            rmse_rep(rep) = rmse_local;
            mae_rep(rep) = mae_local;
            ci_rep = quantile(merged_vec_local, [0.025, 0.975]);
            ci_low_rep(rep) = ci_rep(1);
            ci_high_rep(rep) = ci_rep(2);
            rep_total_runtime(rep) = rt1.total_runtime + rt2.total_runtime + rt3.total_runtime + rt4.total_runtime;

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
            seed_sub1_rep(rep) = seed_sub1;
            seed_sub2_rep(rep) = seed_sub2;
            seed_sub3_rep(rep) = seed_sub3;
            seed_sub4_rep(rep) = seed_sub4;
        end
   
    end

    bias_Rs = mean(bias_rep);
    rmse_Rs = mean(rmse_rep);
    mae_Rs  = mean(mae_rep);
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
    all_chains_Rs = all_chains_Rs_rep{rep_last};
    merged_samples = merged_samples_rep{rep_last};
    merged_samples_vector = merged_samples_vector_rep{rep_last};
    GR_Rs = GR_Rs_rep(rep_last);
    ess_rs = ESS_Rs_rep(rep_last);
    seed_sub1 = seed_sub1_rep(rep_last);
    seed_sub2 = seed_sub2_rep(rep_last);
    seed_sub3 = seed_sub3_rep(rep_last);
    seed_sub4 = seed_sub4_rep(rep_last);

  
    R_Z_1 = mean(R_Z_1_rep);
    R_Z_2 = mean(R_Z_2_rep);
    R_Z_3 = mean(R_Z_3_rep);
    R_Z_4 = mean(R_Z_4_rep);

    r_hat = zeros(num_subsystems, 1);
    r_hat(1) = R_Z_1;
    r_hat(2) = (1 - R_Z_1) * R_Z_2;
    r_hat(3) = (1 - R_Z_1) * (1 - R_Z_2) * R_Z_3;
    r_hat(4) = (1 - R_Z_1) * (1 - R_Z_2) * (1 - R_Z_3) * R_Z_4;
    Rs_hat = sum(r_hat);

    ci_95_Rs = quantile(merged_samples_vector, [0.025, 0.975]);

  
    results(s).sample_size = M;
    results(s).R_Z_1 = R_Z_1;
    results(s).R_Z_2 = R_Z_2;
    results(s).R_Z_3 = R_Z_3;
    results(s).R_Z_4 = R_Z_4;
    results(s).r_hat = r_hat;
    results(s).Rs_hat = Rs_hat;
    results(s).all_chains_Rs = all_chains_Rs;
    results(s).true_Rs = true_Rs;

    results(s).convergence_results_1 = convergence_results_1;
    results(s).convergence_results_2 = convergence_results_2;
    results(s).convergence_results_3 = convergence_results_3;
    results(s).convergence_results_4 = convergence_results_4;

    results(s).runtime_info_1 = runtime_info_1;
    results(s).runtime_info_2 = runtime_info_2;
    results(s).runtime_info_3 = runtime_info_3;
    results(s).runtime_info_4 = runtime_info_4;

    results(s).bias_Rs = bias_Rs;
    results(s).rmse_Rs = rmse_Rs;
    results(s).mae_Rs = mae_Rs;
    results(s).ci_95_Rs = ci_95_Rs;
    results(s).GR_Rs = GR_Rs;
    results(s).ESS_Rs = ess_rs;
    results(s).posterior_mean_Rs = posterior_mean_Rs;
    results(s).ci_95_Rs_meanRep = ci_95_Rs_meanRep;
    results(s).burn_in = current_burn_in;
    results(s).burn_in_ratio = burn_in_ratio;
    results(s).num_chains = num_chains;
    results(s).chain_length = max_iterations;
    results(s).thinning = thinning;
    results(s).num_reps = num_reps;
   
    results(s).rep_seed_stride = seed_rep_stride;
    results(s).use_crn = use_crn;
    results(s).R_Z_1_reps = R_Z_1_rep;
    results(s).R_Z_2_reps = R_Z_2_rep;
    results(s).R_Z_3_reps = R_Z_3_rep;
    results(s).R_Z_4_reps = R_Z_4_rep;
    results(s).Rs_hat_reps = Rs_hat_rep;
    results(s).posterior_mean_Rs_reps = post_mean_rep;
    results(s).rep_total_runtime = rep_total_runtime;
    results(s).seed = seed;
    results(s).seed_sub1_last = seed_sub1;
    results(s).seed_sub2_last = seed_sub2;
    results(s).seed_sub3_last = seed_sub3;
    results(s).seed_sub4_last = seed_sub4;
    results(s).rep_last = rep_last;

   
    fprintf('\n========================================\n');
    fprintf('System reliability results (4 subsystems / 4 components, M = %d)\n', M);
    fprintf('========================================\n\n');


    fprintf('[System Reliability Rs]\n');
    fprintf('  Rs_hat (rep-mean plugin)      = %.6f\n', Rs_hat);
    fprintf('  posterior_mean_Rs (rep-mean)  = %.6f\n', posterior_mean_Rs);
    fprintf('  true_Rs (for bias/rmse)       = %.6f\n', true_Rs);
    fprintf('  Bias (over rep)              = %.6f\n', bias_Rs);
    fprintf('  RMSE (over rep)              = %.6f\n', rmse_Rs);
    fprintf('  MAE (over rep)               = %.6f\n', mae_Rs);
    fprintf('  ci_95_Rs_meanRep         = [%.6f, %.6f]\n', ci_95_Rs_meanRep (1), ci_95_Rs_meanRep (2));
    fprintf('  95%% CI (last rep posterior)   = [%.6f, %.6f]\n', ci_95_Rs(1), ci_95_Rs(2));
    fprintf('  Gelman-Rubin R-hat (last rep) = %.4f\n', GR_Rs);
    fprintf('  ESS (last rep)               = %.0f\n\n', ess_rs);

    fprintf('[Subsystem level (4 parallel components in each subsystem)]\n');
    fprintf('  R_Z_1 = %.6f | R-hat=%.4f | ESS=%.0f\n', R_Z_1, convergence_results_1.GR_R_Z, convergence_results_1.ESS_R_Z);
    fprintf('  R_Z_2 = %.6f | R-hat=%.4f | ESS=%.0f\n', R_Z_2, convergence_results_2.GR_R_Z, convergence_results_2.ESS_R_Z);
    fprintf('  R_Z_3 = %.6f | R-hat=%.4f | ESS=%.0f\n', R_Z_3, convergence_results_3.GR_R_Z, convergence_results_3.ESS_R_Z);
    fprintf('  R_Z_4 = %.6f | R-hat=%.4f | ESS=%.0f\n\n', R_Z_4, convergence_results_4.GR_R_Z, convergence_results_4.ESS_R_Z);

    fprintf('[MCMC configuration]\n');
    fprintf('  Number of chains:   %d\n', num_chains);
    fprintf('  Chain length:       %d\n', max_iterations);
    fprintf('  Burn-in:            %d (%.1f%%)\n', current_burn_in, burn_in_ratio*100);
    fprintf('  thinning:           %d\n\n', thinning);

    fprintf('[Runtime (scenario-level total runtime)]\n');
    fprintf('  last rep sub1: %.2f s | sub2: %.2f s | sub3: %.2f s | sub4: %.2f s\n', ...
        runtime_info_1.total_runtime, runtime_info_2.total_runtime, runtime_info_3.total_runtime, runtime_info_4.total_runtime);
    fprintf('  last rep total (4 subsystems): %.2f s\n', rep_total_runtime(rep_last));
    fprintf('  mean total (over rep):        %.2f s\n\n', mean(rep_total_runtime));

    fprintf('[Effective posterior samples]\n');
    fprintf('  ESS(Rs) = %.0f; subsystem ESS(R_Z_k) are reported above\n\n', ess_rs);

   

=
fprintf('\n========================================\n');
fprintf('Generating reports and convergence diagnostic plots...\n');
fprintf('========================================\n\n');

generate_convergence_plots(results);
generate_posterior_diagnostics(results);

sample_sizes_vec = [results.sample_size];
if numel(sample_sizes_vec) == 1
    idx = 1;
else
    [~, idx] = max(sample_sizes_vec);
end
subsystem_results = {results(idx).convergence_results_1, results(idx).convergence_results_2, ...
    results(idx).convergence_results_3, results(idx).convergence_results_4};
generate_combined_gr_plot(subsystem_results, results(idx).all_chains_Rs, results(idx).chain_length);

fprintf('\n========================================\n');
fprintf('Simulation completed.\n');
fprintf('========================================\n\n');

