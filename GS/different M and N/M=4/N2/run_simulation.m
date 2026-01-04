
clear; clc; close all;

run('modified_params.m');


seed = 20251229;
rng(seed, 'twister');


sample_sizes    = [200];
max_iterations  = 10000;
tolerance       = 1e-6;
burn_in_ratio   = 0.40;
thinning        = 1;   
use_crn         = true;  

num_reps         = 20;
use_parallel     = true;    
seed_rep_stride  = 100000;  
num_subsystems = 2;
num_components = 4;

true_Rs = 0.997949;

results = struct('sample_size', {}, ...
    'num_subsystems', {}, 'num_components', {}, ...
    'R_Z_1', {}, 'R_Z_2', {}, 'R_Z', {}, ...
    'r_hat', {}, 'Rs_hat', {}, ...
    'subsystem_results', {}, ...
    'runtime_info', {}, ...
    'all_chains_Rs', {}, ...
    'true_Rs', {}, ...
    'posterior_mean_Rs', {}, 'ci_95_Rs', {}, ...
    'bias_Rs', {}, 'rmse_Rs', {}, 'mae_Rs', {}, ...
    'GR_Rs', {}, 'ESS_Rs', {}, ...
    'mcmc_config', {}, ...
    'num_reps', {}, 'use_parallel', {}, 'rep_seed_stride', {}, ...
    'R_Z_1_reps', {}, 'R_Z_2_reps', {}, 'Rs_hat_reps', {}, 'posterior_mean_Rs_reps', {});

for i = 1:numel(sample_sizes)
    M = sample_sizes(i);
    fprintf('Running simulation for sample size M = %d ...\n', M);

    burn_in = floor(max_iterations * burn_in_ratio);

   
    mae_rep = zeros(num_reps, 1);
    rmse_rep = zeros(num_reps, 1);
    bias_rep = zeros(num_reps, 1);
    post_mean_rep = zeros(num_reps, 1);
    ci_low_rep = zeros(num_reps,1);
    ci_high_rep = zeros(num_reps,1);
    
    R_Z_1_rep = zeros(num_reps, 1);
    R_Z_2_rep = zeros(num_reps, 1);
    Rs_hat_rep = zeros(num_reps, 1);
    GR_Rs_rep = zeros(num_reps, 1);
    ESS_Rs_rep = zeros(num_reps, 1);
    r_hat_rep = zeros(num_subsystems, num_reps);
    all_chains_Rs_rep = cell(num_reps, 1);
    merged_samples_rep = cell(num_reps, 1);
    merged_vec_rep = cell(num_reps, 1);
    conv1_rep = cell(num_reps, 1);
    conv2_rep = cell(num_reps, 1);
    rt1_rep = cell(num_reps, 1);
    rt2_rep = cell(num_reps, 1);
    seed_s1_rep = zeros(num_reps, 1);
    seed_s2_rep = zeros(num_reps, 1);
    obs_seed_s1_rep = zeros(num_reps, 1);
    obs_seed_s2_rep = zeros(num_reps, 1);
    rep_total_runtime = zeros(num_reps, 1);

  
        parfor rep = 1:num_reps
            seed_base_rep = seed + seed_rep_stride * rep;
            seed_s1 = seed_base_rep + 1;
            seed_s2 = seed_base_rep + 11;

           
      
                obs_seed_s1 = seed_s1 + 9999;
                obs_seed_s2 = seed_s2 + 9999;
          

            [R1, conv1, rt1] = compute_markov_chain_new( ...
                pi_l_1, delta_l_1, delta_l_2, delta_l_3, ...
                gamma_li_1, rho_li_1, ...
                eta_lp_1, eta_lp_2, eta_lp_3, ...
                xi_lp_1, xi_lp_2, xi_lp_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha_l, zs_beta_l, zs_beta_2, zs_beta_3, ...
                zs_A_li, zs_B_lp, zs_B_lp2, zs_B_lp3, ...
                seed_s1, burn_in_ratio, obs_seed_s1, ...
                delta_l_4, eta_lp_4, xi_lp_4, zs_beta_4, zs_B_lp4);

            [R2, conv2, rt2] = compute_markov_chain_new( ...
                pi_2_1, delta_2_1, delta_2_2, delta_2_3, ...
                gamma_li_2, rho_li_2, ...
                eta_2p_1, eta_2p_2, eta_2p_3, ...
                xi_2p_1, xi_2p_2, xi_2p_3, ...
                M, max_iterations, tolerance, ...
                zs_alpha2_l, zs_beta2_l, zs_beta2_2, zs_beta2_3, ...
                zs_A2_li, zs_B2_lp, zs_B2_lp2, zs_B2_lp3, ...
                seed_s2, burn_in_ratio, obs_seed_s2, ...
                delta_2_4, eta_2p_4, xi_2p_4, zs_beta2_4, zs_B2_lp4);

            r_hat_local = zeros(num_subsystems, 1);
            r_hat_local(1) = R1;
            r_hat_local(2) = (1 - R1) * R2;
            Rs_hat_local = sum(r_hat_local);

          
            R1_chain = conv1.chains_R_Z;
            R2_chain = conv2.chains_R_Z;
            all_chains_Rs_local = R1_chain + (1 - R1_chain) .* R2_chain;

            merged_local = all_chains_Rs_local(:, burn_in+1:end);
            merged_vec_local = merged_local(:);

            GR_Rs_local = gelman_rubin(merged_local);
            ESS_Rs_local = calculate_ess(merged_local);

            post_mean_local = mean(merged_vec_local);
            bias_local = post_mean_local - true_Rs;
            rmse_local = sqrt(mean((merged_vec_local - true_Rs).^2));
            mae_local = mean(abs(merged_vec_local - true_Rs));

            % Store outputs for this replication
            R_Z_1_rep(rep) = R1;
            R_Z_2_rep(rep) = R2;
            Rs_hat_rep(rep) = Rs_hat_local;
            GR_Rs_rep(rep) = GR_Rs_local;
            ESS_Rs_rep(rep) = ESS_Rs_local;
            r_hat_rep(:, rep) = r_hat_local;
            all_chains_Rs_rep{rep} = all_chains_Rs_local;
            merged_samples_rep{rep} = merged_local;
            merged_vec_rep{rep} = merged_vec_local;
            conv1_rep{rep} = conv1;
            conv2_rep{rep} = conv2;
            rt1_rep{rep} = rt1;
            rt2_rep{rep} = rt2;
            seed_s1_rep(rep) = seed_s1;
            seed_s2_rep(rep) = seed_s2;
            obs_seed_s1_rep(rep) = obs_seed_s1;
            obs_seed_s2_rep(rep) = obs_seed_s2;
            rep_total_runtime(rep) = rt1.total_runtime + rt2.total_runtime;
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
    conv1 = conv1_rep{rep_last};
    conv2 = conv2_rep{rep_last};
    rt1 = rt1_rep{rep_last};
    rt2 = rt2_rep{rep_last};
    all_chains_Rs = all_chains_Rs_rep{rep_last};
    merged_samples = merged_samples_rep{rep_last};
    merged_vec = merged_vec_rep{rep_last};
    GR_Rs = GR_Rs_rep(rep_last);
    ESS_Rs = ESS_Rs_rep(rep_last);
    seed_s1_last = seed_s1_rep(rep_last);
    seed_s2_last = seed_s2_rep(rep_last);
    obs_seed_s1_last = obs_seed_s1_rep(rep_last);
    obs_seed_s2_last = obs_seed_s2_rep(rep_last);

    R_Z_1 = mean(R_Z_1_rep);
    R_Z_2 = mean(R_Z_2_rep);
    r_hat = zeros(num_subsystems, 1);
    r_hat(1) = R_Z_1;
    r_hat(2) = (1 - R_Z_1) * R_Z_2;
    Rs_hat = sum(r_hat);

  
    ci_95_Rs = quantile(merged_vec, [0.025, 0.975]);

   
    runtime_last = rt1.total_runtime + rt2.total_runtime;
    runtime_mean = mean(rep_total_runtime);

    num_chains = conv1.num_chains;
    nominal_post_samples = num_chains * floor((max_iterations - burn_in) / thinning);
    gpu_enabled = false;
    gpu_parts = {};

    mcmc_config = struct();
    mcmc_config.num_chains = num_chains;
    mcmc_config.chain_length = max_iterations;
    mcmc_config.burn_in = burn_in;
    mcmc_config.burn_in_ratio = burn_in_ratio;
    mcmc_config.thinning = thinning;
    mcmc_config.seed = seed;
    mcmc_config.num_reps = num_reps;
    mcmc_config.use_parallel_replication = use_parallel;
    mcmc_config.rep_seed_stride = seed_rep_stride;
    mcmc_config.seed_policy = 'seed_base(rep)=seed+stride*rep; seed_s1=base+1; seed_s2=base+11';
    mcmc_config.use_crn = use_crn;
    mcmc_config.obs_seed_policy = 'If use_crn=true: sample_seed_O=seed_s+10000; implemented via obs_seed=sample_seed_O-1 (because compute_markov_chain_new uses obs_seed+(1..)).';
    mcmc_config.seed_scenario1_last = seed_s1_last;
    mcmc_config.seed_scenario2_last = seed_s2_last;
    mcmc_config.obs_seed_subsystem1_last = obs_seed_s1_last;
    mcmc_config.obs_seed_subsystem2_last = obs_seed_s2_last;
    mcmc_config.crn_fixed_observation_O = use_crn;
    mcmc_config.gpu_enabled = gpu_enabled;
    mcmc_config.gpu_accelerated_parts = gpu_parts;
    mcmc_config.runtime_definition = 'Per-rep runtime is the sum over subsystems (all chains, all iterations). Scenario mean runtime averages over replications.';
    mcmc_config.nominal_posterior_samples = nominal_post_samples;
    mcmc_config.effective_posterior_samples_Rs_last = ESS_Rs;

    % Store results
    results(i).sample_size = M;
    results(i).num_subsystems = num_subsystems;
    results(i).num_components = num_components;
    results(i).R_Z_1 = R_Z_1;
    results(i).R_Z_2 = R_Z_2;
    results(i).R_Z = [R_Z_1; R_Z_2];
    results(i).r_hat = r_hat;
    results(i).Rs_hat = Rs_hat;
    results(i).subsystem_results = {conv1, conv2};        
    results(i).runtime_info = {rt1, rt2};                
    results(i).all_chains_Rs = all_chains_Rs;           
    results(i).true_Rs = true_Rs;
    results(i).posterior_mean_Rs = posterior_mean_Rs;    
    results(i).ci_95_Rs = ci_95_Rs;                     
    results(i).bias_Rs = bias_Rs;                       
    results(i).rmse_Rs = rmse_Rs;                        
    results(i).mae_Rs = mae_Rs;                        
    results(i).GR_Rs = GR_Rs;                           
    results(i).ESS_Rs = ESS_Rs;                          
    results(i).mcmc_config = mcmc_config;
    results(i).num_reps = num_reps;
    results(i).ci_95_Rs_meanRep = ci_95_Rs_meanRep;
    results(i).rep_seed_stride = seed_rep_stride;
    results(i).R_Z_1_reps = R_Z_1_rep;
    results(i).R_Z_2_reps = R_Z_2_rep;
    results(i).Rs_hat_reps = Rs_hat_rep;
    results(i).posterior_mean_Rs_reps = post_mean_rep;


    fprintf('\n========================================\n');
    fprintf('Simulation Results  | M = %d\n', M);
    fprintf('========================================\n\n');

    fprintf('[Subsystem reliability estimates]\n');
    fprintf('  R_Z_1 = %.6f  (last rep: Rhat=%.4f, ESS=%.0f)\n', R_Z_1, conv1.GR_R_Z, conv1.ESS_R_Z);
    fprintf('  R_Z_2  = %.6f  (last rep: Rhat=%.4f, ESS=%.0f)\n\n', R_Z_2, conv2.GR_R_Z, conv2.ESS_R_Z);

    fprintf('[System reliability ]\n');
    fprintf('  Rs_hat  = %.6f\n', Rs_hat);
    fprintf('  posterior_mean_Rs = %.6f\n', posterior_mean_Rs);
    fprintf('  true_Rs           = %.6f\n', true_Rs);
    fprintf('  bias                  = %.6f\n', bias_Rs);
    fprintf('  rmse                   = %.6f\n', rmse_Rs);
    fprintf('  mae                    = %.6f\n', mae_Rs);
    fprintf('  ci_95_Rs_meanRep         = [%.6f, %.6f]\n', ci_95_Rs_meanRep (1), ci_95_Rs_meanRep (2));
    fprintf('  95%% CI       = [%.6f, %.6f]\n', ci_95_Rs(1), ci_95_Rs(2));
    fprintf('  Rhat              = %.4f\n', GR_Rs);
    fprintf('  ESS                = %.0f\n', ESS_Rs);

    fprintf('[Runtime]\n');
    fprintf('  runtime definition: %s\n', mcmc_config.runtime_definition);
    fprintf('  Subsystem 1 total runtime : %.2f seconds\n', rt1.total_runtime);
    fprintf('  Subsystem 2 total runtime : %.2f seconds\n', rt2.total_runtime);
    fprintf('  Total runtime (last rep):            %.2f seconds\n', runtime_last);
    fprintf('  Mean total runtime over rep:         %.2f seconds\n\n', runtime_mean);

    fprintf('[MCMC configuration]\n');
    fprintf('  number of chains:            %d\n', mcmc_config.num_chains);
    fprintf('  chain length:                %d\n', mcmc_config.chain_length);
    fprintf('  burn-in:                     %d (%.1f%%)\n', mcmc_config.burn_in, mcmc_config.burn_in_ratio*100);
    fprintf('  thinning:                    %d\n', mcmc_config.thinning);
    fprintf('  random seed:                 %d\n', mcmc_config.seed);
    fprintf('  GPU enabled:                 %d\n\n', mcmc_config.gpu_enabled);


fprintf('\n========================================\n');
fprintf('Generating convergence diagnostic plots and posterior diagnostics...\n');
fprintf('========================================\n\n');

generate_convergence_plots(results);
generate_posterior_diagnostics(results);

fprintf('\n========================================\n');
fprintf('Simulation completed!\n');
fprintf('========================================\n\n');
