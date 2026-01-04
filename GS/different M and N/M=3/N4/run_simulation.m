

clear; clc; close all;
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

true_Rs = 0.999896;

num_subsystems = 4;

results = struct('sample_size', {}, ...
    'num_subsystems', {}, ...
    'R_Z_1', {}, 'R_Z_2', {}, 'R_Z_3', {}, 'R_Z_4', {}, 'R_Z', {}, ...
    'r_hat', {}, 'Rs_hat', {}, ...
    'all_chains_Rs', {}, 'true_Rs', {}, ...
    'convergence_results', {}, 'runtime_info', {}, ...
    'convergence_results_1', {}, 'convergence_results_2', {}, 'convergence_results_3', {}, 'convergence_results_4', {}, ...
    'runtime_info_1', {}, 'runtime_info_2', {}, 'runtime_info_3', {}, 'runtime_info_4', {}, ...
    'posterior_mean_Rs', {}, 'posterior_draws_Rs', {}, 'ci_95_Rs', {}, ...
    'bias_Rs', {}, 'rmse_Rs', {}, 'mae_Rs', {}, ...
    'GR_Rs', {}, 'ESS_Rs', {}, ...
    'mcmc_config', {}, ...
    'num_reps', {}, 'use_parallel', {}, 'rep_seed_stride', {}, ...
    'R_Z_1_reps', {}, 'R_Z_2_reps', {}, 'R_Z_3_reps', {}, 'R_Z_4_reps', {}, ...
    'Rs_hat_reps', {}, 'posterior_mean_Rs_reps', {}, ...
    'rep_last', {}, ...
    'seed_s1_last', {}, 'seed_s2_last', {}, 'seed_s3_last', {}, 'seed_s4_last', {});

for i = 1:numel(sample_sizes)
    M = sample_sizes(i);
    fprintf('Running simulation for sample size M = %d...\n', M);

    burn_in = floor(max_iterations * burn_in_ratio);

    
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
    r_hat_rep = zeros(num_subsystems, num_reps);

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

    seed_s1_rep = zeros(num_reps, 1);
    seed_s2_rep = zeros(num_reps, 1);
    seed_s3_rep = zeros(num_reps, 1);
    seed_s4_rep = zeros(num_reps, 1);
    rep_total_runtime = zeros(num_reps, 1);

    
        parfor rep = 1:num_reps
            seed_base_rep = seed + seed_rep_stride * rep;
            seed_s1 = seed_base_rep + 1;
            seed_s2 = seed_base_rep + 11;
            seed_s3 = seed_base_rep + 21;
            seed_s4 = seed_base_rep + 31;

            [R1, conv1, rt1] = compute_markov_chain_new( ...
                pi_l_1, delta_l_1, delta_l_2, delta_l_3, ...
                gamma_li_1, rho_li_1, ...
                eta_lp_1, eta_lp_2, eta_lp_3, ...
                xi_lp_1, xi_lp_2, xi_lp_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha_l, zs_beta_l, zs_beta_2, zs_beta_3, ...
                zs_A_li, zs_B_lp, zs_B_lp2, zs_B_lp3, ...
                seed_s1, burn_in_ratio, use_crn);

            [R2, conv2, rt2] = compute_markov_chain_new( ...
                pi_2_1, delta_2_1, delta_2_2, delta_2_3, ...
                gamma_li_2, rho_li_2, ...
                eta_2p_1, eta_2p_2, eta_2p_3, ...
                xi_2p_1, xi_2p_2, xi_2p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha2_l, zs_beta2_l, zs_beta2_2, zs_beta2_3, ...
                zs_A2_li, zs_B2_lp, zs_B2_lp2, zs_B2_lp3, ...
                seed_s2, burn_in_ratio, use_crn);

            [R3, conv3, rt3] = compute_markov_chain_new( ...
                pi_3_1, delta_3_1, delta_3_2, delta_3_3, ...
                gamma_li_3, rho_li_3, ...
                eta_3p_1, eta_3p_2, eta_3p_3, ...
                xi_3p_1, xi_3p_2, xi_3p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha3_l, zs_beta3_l, zs_beta3_2, zs_beta3_3, ...
                zs_A3_li, zs_B3_lp, zs_B3_lp2, zs_B3_lp3, ...
                seed_s3, burn_in_ratio, use_crn);

            [R4, conv4, rt4] = compute_markov_chain_new( ...
                pi_4_1, delta_4_1, delta_4_2, delta_4_3, ...
                gamma_li_4, rho_li_4, ...
                eta_4p_1, eta_4p_2, eta_4p_3, ...
                xi_4p_1, xi_4p_2, xi_4p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha4_l, zs_beta4_l, zs_beta4_2, zs_beta4_3, ...
                zs_A4_li, zs_B4_lp, zs_B4_lp2, zs_B4_lp3, ...
                seed_s4, burn_in_ratio, use_crn);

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
            all_chains_Rs_local = R1_chain ...
                + (1 - R1_chain) .* R2_chain ...
                + (1 - R1_chain) .* (1 - R2_chain) .* R3_chain ...
                + (1 - R1_chain) .* (1 - R2_chain) .* (1 - R3_chain) .* R4_chain;

            GR_Rs_local = gelman_rubin(all_chains_Rs_local(:, burn_in+1:end));
            merged_local = all_chains_Rs_local(:, burn_in+1:end);
            merged_vec_local = merged_local(:);
            ci_rep = quantile(merged_vec_local, [0.025, 0.975]);
            ci_low_rep(rep) = ci_rep(1);
            ci_high_rep(rep) = ci_rep(2);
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

            seed_s1_rep(rep) = seed_s1;
            seed_s2_rep(rep) = seed_s2;
            seed_s3_rep(rep) = seed_s3;
            seed_s4_rep(rep) = seed_s4;
            rep_total_runtime(rep) = rt1.total_runtime + rt2.total_runtime + rt3.total_runtime + rt4.total_runtime;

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
    seed_s1_last = seed_s1_rep(rep_last);
    seed_s2_last = seed_s2_rep(rep_last);
    seed_s3_last = seed_s3_rep(rep_last);
    seed_s4_last = seed_s4_rep(rep_last);
    all_chains_Rs = all_chains_Rs_rep{rep_last};
    merged_samples = merged_samples_rep{rep_last};
    merged_vec = merged_samples_vector_rep{rep_last};
    GR_Rs = GR_Rs_rep(rep_last);

 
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

    
    ci_95_Rs = quantile(merged_vec, [0.025, 0.975]);
    ESS_Rs = calculate_ess(merged_samples);

    mcmc_config = struct();
    mcmc_config.num_chains = convergence_results_1.num_chains;
    mcmc_config.chain_length = max_iterations;
    mcmc_config.burn_in = burn_in;
    mcmc_config.burn_in_ratio = burn_in_ratio;
    mcmc_config.thinning = thinning;
    mcmc_config.seed = seed;
    mcmc_config.use_crn = use_crn;
    mcmc_config.gpu_enabled = false;
    mcmc_config.gpu_accelerated_parts = {};

    runtime_total_last = runtime_info_1.total_runtime + runtime_info_2.total_runtime + runtime_info_3.total_runtime + runtime_info_4.total_runtime;
    runtime_total_mean_rep = mean(rep_total_runtime);

    posterior_draws_Rs = mcmc_config.num_chains * floor((max_iterations - burn_in) / thinning);

    results(i).sample_size = M;
    results(i).num_subsystems = num_subsystems;
    results(i).R_Z_1 = R_Z_1;
    results(i).R_Z_2 = R_Z_2;
    results(i).R_Z_3 = R_Z_3;
    results(i).R_Z_4 = R_Z_4;
    results(i).R_Z = [R_Z_1; R_Z_2; R_Z_3; R_Z_4];
    results(i).r_hat = r_hat;
    results(i).Rs_hat = Rs_hat;
    results(i).all_chains_Rs = all_chains_Rs;
    results(i).true_Rs = true_Rs;
    results(i).ci_95_Rs_meanRep = ci_95_Rs_meanRep;
   
    results(i).convergence_results_1 = convergence_results_1;
    results(i).convergence_results_2 = convergence_results_2;
    results(i).convergence_results_3 = convergence_results_3;
    results(i).convergence_results_4 = convergence_results_4;
    results(i).runtime_info_1 = runtime_info_1;
    results(i).runtime_info_2 = runtime_info_2;
    results(i).runtime_info_3 = runtime_info_3;
    results(i).runtime_info_4 = runtime_info_4;

    results(i).convergence_results = {convergence_results_1, convergence_results_2, convergence_results_3, convergence_results_4};
    results(i).runtime_info = {runtime_info_1, runtime_info_2, runtime_info_3, runtime_info_4};

    results(i).posterior_mean_Rs = posterior_mean_Rs;
    results(i).posterior_draws_Rs = posterior_draws_Rs;
    results(i).ci_95_Rs = ci_95_Rs;
    results(i).bias_Rs = bias_Rs;
    results(i).rmse_Rs = rmse_Rs;
    results(i).mae_Rs = mae_Rs;
    results(i).GR_Rs = GR_Rs;
    results(i).ESS_Rs = ESS_Rs;
    results(i).mcmc_config = mcmc_config;
    results(i).num_reps = num_reps;
    results(i).rep_seed_stride = seed_rep_stride;
    results(i).R_Z_1_reps = R_Z_1_rep;
    results(i).R_Z_2_reps = R_Z_2_rep;
    results(i).R_Z_3_reps = R_Z_3_rep;
    results(i).R_Z_4_reps = R_Z_4_rep;
    results(i).Rs_hat_reps = Rs_hat_rep;
    results(i).posterior_mean_Rs_reps = post_mean_rep;
    results(i).rep_last = rep_last;
    results(i).seed_s1_last = seed_s1_last;
    results(i).seed_s2_last = seed_s2_last;
    results(i).seed_s3_last = seed_s3_last;
    results(i).seed_s4_last = seed_s4_last;

    fprintf('\n========================================\n');
    fprintf('Simulation Results (Four subsystems, 3 components each) | M = %d\n', M);
    fprintf('========================================\n\n');

    fprintf('[Subsystem Reliability Estimates]\n');
    fprintf('  R_Z_1 (mean over rep) = %.6f  (LAST rep: Rhat = %.4f, ESS = %.0f)\n', R_Z_1, convergence_results_1.GR_R_Z, convergence_results_1.ESS_R_Z);
    fprintf('  R_Z_2 (mean over rep) = %.6f  (LAST rep: Rhat = %.4f, ESS = %.0f)\n', R_Z_2, convergence_results_2.GR_R_Z, convergence_results_2.ESS_R_Z);
    fprintf('  R_Z_3 (mean over rep) = %.6f  (LAST rep: Rhat = %.4f, ESS = %.0f)\n', R_Z_3, convergence_results_3.GR_R_Z, convergence_results_3.ESS_R_Z);
    fprintf('  R_Z_4 (mean over rep) = %.6f  (LAST rep: Rhat = %.4f, ESS = %.0f)\n\n', R_Z_4, convergence_results_4.GR_R_Z, convergence_results_4.ESS_R_Z);

    fprintf('[System Total Reliability (cold-standby)]\n');
    fprintf('  Rs_hat (mean over rep, plug-in) = %.6f\n', Rs_hat);
    fprintf('  posterior_mean_Rs (mean over rep) = %.6f\n', posterior_mean_Rs);
    fprintf('  True Rs (user-provided)           = %.6f\n', true_Rs);
    fprintf('  Bias (over rep)                   = %.6f\n', bias_Rs);
    fprintf('  RMSE (over rep)                   = %.6f\n', rmse_Rs);
    fprintf('  MAE (over rep)                    = %.6f\n', mae_Rs);
    fprintf('  ci_95_Rs_meanRep         = [%.6f, %.6f]\n', ci_95_Rs_meanRep (1), ci_95_Rs_meanRep (2));
    fprintf('  95%% CI (LAST rep posterior)        = [%.6f, %.6f]\n', ci_95_Rs(1), ci_95_Rs(2));
    fprintf('  Rhat (Rs, LAST rep)               = %.4f\n', GR_Rs);
    fprintf('  ESS (Rs, LAST rep)                = %.0f\n', ESS_Rs);
    fprintf('  Nominal posterior samples         = %d\n\n', posterior_draws_Rs);

    fprintf('[Replication / Seed Policy]\n');
    fprintf('  num_reps:          %d\n', num_reps);
    fprintf('  seed:              %d\n', seed);
    fprintf('  seed_base(rep):    seed + %d * rep\n', seed_rep_stride);
    fprintf('  scenario seeds:    seed_s1=seed_base+1, seed_s2=seed_base+11, seed_s3=seed_base+21, seed_s4=seed_base+31\n');
    fprintf('  CRN (fixed O policy): use_crn=%d (if false, fixed-O seed adds +M)\n\n', use_crn);

    fprintf('[Runtime Definition]\n');
    fprintf('  Each subsystem runtime = total time for that scenario (all chains, all iterations)\n');
    fprintf('  Subsystem 1 (LAST rep): %.2f seconds\n', runtime_info_1.total_runtime);
    fprintf('  Subsystem 2 (LAST rep): %.2f seconds\n', runtime_info_2.total_runtime);
    fprintf('  Subsystem 3 (LAST rep): %.2f seconds\n', runtime_info_3.total_runtime);
    fprintf('  Subsystem 4 (LAST rep): %.2f seconds\n', runtime_info_4.total_runtime);
    fprintf('  Total (LAST rep):       %.2f seconds\n', runtime_total_last);
    fprintf('  Mean total over rep:    %.2f seconds\n\n', runtime_total_mean_rep);

    fprintf('[MCMC Configuration]\n');
    fprintf('  Number of chains:  %d\n', mcmc_config.num_chains);
    fprintf('  Chain length:      %d\n', mcmc_config.chain_length);
    fprintf('  Burn-in period:    %d (%.1f%%)\n', mcmc_config.burn_in, mcmc_config.burn_in_ratio*100);
    fprintf('  Thinning:          %d\n', mcmc_config.thinning);
    fprintf('  Random seed:       %d\n', mcmc_config.seed);
    fprintf('  CRN (shared fixed observation O): %d\n', mcmc_config.use_crn);
    fprintf('  GPU enabled:       %d\n\n', mcmc_config.gpu_enabled);

fprintf('\n========================================\n');
fprintf('Generating reports and convergence diagnostic plots...\n');
fprintf('========================================\n\n');


sample_sizes_all = [results.sample_size];
if numel(sample_sizes_all) == 1
    idx = 1;
else
    [~, idx] = max(sample_sizes_all);
end

subsystem_results = { ...
    results(idx).convergence_results_1, ...
    results(idx).convergence_results_2, ...
    results(idx).convergence_results_3, ...
    results(idx).convergence_results_4 ...
};
all_chains_Rs = results(idx).all_chains_Rs;
max_iterations = size(all_chains_Rs, 2);
generate_convergence_plots(results);
generate_posterior_diagnostics(results);
generate_combined_gr_plot(subsystem_results, all_chains_Rs, max_iterations);
