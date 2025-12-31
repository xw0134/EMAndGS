m = 2;
n = 2;


seed_master = 20251225;

tol = 1e-6;
true_value = 0.999004;

num_experiments = 200;             
sample_sizes = [50 100 150 200];   
max_iters = 1000;

BOOTSTRAP_CI_ENABLED = true;
BOOTSTRAP_B = 2000;                
bootstrap_seed_master = 20251226;   


PLOT_ESTIMATE_MEAN_BOOTSTRAP_CI_FIGURE = true;

if BOOTSTRAP_CI_ENABLED
    fprintf('Bootstrap CI is ENABLED. To disable anytime, set: BOOTSTRAP_CI_ENABLED = false;\n');
    fprintf('Bootstrap settings: B = %d (percentile 95%% CI for estimate_mean)\n', BOOTSTRAP_B);
end

if ~PLOT_ESTIMATE_MEAN_BOOTSTRAP_CI_FIGURE
    fprintf('Estimate-mean bootstrap CI FIGURE is DISABLED. To enable, set: PLOT_ESTIMATE_MEAN_BOOTSTRAP_CI_FIGURE = true;\n');
else
    fprintf('To hide the estimate-mean bootstrap CI FIGURE anytime, set: PLOT_ESTIMATE_MEAN_BOOTSTRAP_CI_FIGURE = false;\n');
end


alpha1=[   0.4735  ,  0.5265];
A1=[ 0.7633 ,   0.0609;
    0.0869  ,  0.7144];
Tx1=[0.1758;
    0.1987];
beta1=[ 0.4981 ,   0.5019];
B1=[0.1970   , 0.6486;
    0.0772   , 0.7560];
Ty1=[0.1544;
    0.1668];

beta1_2=[ 0.3153 ,   0.6847];
B1_2=[0.7361   , 0.1144;
    0.4424  ,  0.3666];
Ty1_2=[0.1495;
    0.1910];

beta1_3=[  0.4725 ,   0.5275];
B1_3=[0.5101 ,   0.3008;
    0.5885 ,   0.2409];
Ty1_3=[
    0.1891;
    0.1706];




alpha2=[  0.8571 ,   0.1429];
A2=[ 0.0582  ,  0.8022;
    0.3648 ,   0.5059];
Tx2=[ 0.1397;
    0.1293];
beta2=[   0.5349,    0.4651];
B2=[ 0.4655 ,   0.3742;
    0.0610   , 0.7728];
Ty2=[0.1603;
    0.1662];

beta2_2=[   0.4845  ,  0.5155];
B2_2=[ 0.3851 ,   0.4699;
    0.3104   , 0.5695];
Ty2_2=[0.1450;
    0.1201];

beta2_3=[   0.7382 ,   0.2618

];
B2_3=[ 0.3973  ,  0.4825;
    0.4714 ,   0.3418];
Ty2_3=[ 0.1202;
    0.1868
];



alpha3=[   0.4815,    0.5185];
A3=[0.1291   , 0.7038;
    0.4000    ,0.4583];
Tx3=[
    0.1671;
    0.1417];
beta3=[  0.7698 ,   0.2302];
B3=[ 0.3821,    0.5046;
    0.1594 ,   0.6775
];
Ty3=[  0.1133;
    0.1631];


beta3_2=[   0.2974    ,0.7026
];
B3_2=[ 0.5598   , 0.2608;
    0.0828  ,  0.7377];
Ty3_2=[0.1794;
    0.1794];

beta3_3=[ 0.4012,    0.5988
];
B3_3=[0.2231 ,   0.6254;
    0.1317   , 0.6783];
Ty3_3=[0.1516;
    0.1899];


use_parfor = license('test', 'Distrib_Computing_Toolbox');

num_sizes = numel(sample_sizes);
estimate_mean = zeros(num_sizes, 1);
signed_bias = zeros(num_sizes, 1);
abs_bias = zeros(num_sizes, 1);
mae = zeros(num_sizes, 1);
rmse = zeros(num_sizes, 1);
std_Rs = zeros(num_sizes, 1);
stderr_mean = zeros(num_sizes, 1);
dd_mean = zeros(num_sizes, 1);
sj_mean = zeros(num_sizes, 1);
estimate_mean_ci_low = nan(num_sizes, 1);
estimate_mean_ci_high = nan(num_sizes, 1);

for sIdx = 1:num_sizes
    num_samples = sample_sizes(sIdx);

   
    Rs_hat = zeros(num_experiments, 1);
    sj = zeros(num_experiments, 1);
    dd = zeros(num_experiments, 1); 
    if use_parfor
        parfor i = 1:num_experiments
            
            rng(seed_master + 100000 * sIdx + i, 'twister');
            tStart = tic;

           
            Rs = 0;
            r_local = zeros(3, 1);

            
            sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
            sy1_1 = GenerateSamples(beta1,   B1,   Ty1,   num_samples);
            sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);
            sy1_3 = GenerateSamples(beta1_3, B1_3, Ty1_3, num_samples);

            sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
            sy2_1 = GenerateSamples(beta2,   B2,   Ty2,   num_samples);
            sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);
            sy2_3 = GenerateSamples(beta2_3, B2_3, Ty2_3, num_samples);

            sx3 = GenerateSamples(alpha3, A3, Tx3, num_samples);
            sy3_1 = GenerateSamples(beta3,   B3,   Ty3,   num_samples);
            sy3_2 = GenerateSamples(beta3_2, B3_2, Ty3_2, num_samples);
            sy3_3 = GenerateSamples(beta3_3, B3_3, Ty3_3, num_samples);

           
            [alpha1_hat, A1_hat, tX1_hat] = initDistValFunction(m);
            [b1_1_hat, B1_1_hat, tY1_1_hat] = initDistValFunction(n);
            [b1_2_hat, B1_2_hat, tY1_2_hat] = initDistValFunction(n);
            [b1_3_hat, B1_3_hat, tY1_3_hat] = initDistValFunction(n);

            [alpha2_hat, A2_hat, tX2_hat] = initDistValFunction(m);
            [b2_1_hat, B2_1_hat, tY2_1_hat] = initDistValFunction(n);
            [b2_2_hat, B2_2_hat, tY2_2_hat] = initDistValFunction(n);
            [b2_3_hat, B2_3_hat, tY2_3_hat] = initDistValFunction(n);

            [alpha3_hat, A3_hat, tX3_hat] = initDistValFunction(m);
            [b3_1_hat, B3_1_hat, tY3_1_hat] = initDistValFunction(n);
            [b3_2_hat, B3_2_hat, tY3_2_hat] = initDistValFunction(n);
            [b3_3_hat, B3_3_hat, tY3_3_hat] = initDistValFunction(n);

            for t = 1:max_iters
               
                [alpha1_hat, A1_hat, tX1_hat] = EM_algorithmSingle(sx1, m, alpha1_hat, A1_hat, tX1_hat);
                [b1_1_hat, B1_1_hat, tY1_1_hat] = EM_algorithmSingle(sy1_1, n, b1_1_hat, B1_1_hat, tY1_1_hat);
                [b1_2_hat, B1_2_hat, tY1_2_hat] = EM_algorithmSingle(sy1_2, n, b1_2_hat, B1_2_hat, tY1_2_hat);
                [b1_3_hat, B1_3_hat, tY1_3_hat] = EM_algorithmSingle(sy1_3, n, b1_3_hat, B1_3_hat, tY1_3_hat);

                [alpha2_hat, A2_hat, tX2_hat] = EM_algorithmSingle(sx2, m, alpha2_hat, A2_hat, tX2_hat);
                [b2_1_hat, B2_1_hat, tY2_1_hat] = EM_algorithmSingle(sy2_1, n, b2_1_hat, B2_1_hat, tY2_1_hat);
                [b2_2_hat, B2_2_hat, tY2_2_hat] = EM_algorithmSingle(sy2_2, n, b2_2_hat, B2_2_hat, tY2_2_hat);
                [b2_3_hat, B2_3_hat, tY2_3_hat] = EM_algorithmSingle(sy2_3, n, b2_3_hat, B2_3_hat, tY2_3_hat);

                [alpha3_hat, A3_hat, tX3_hat] = EM_algorithmSingle(sx3, m, alpha3_hat, A3_hat, tX3_hat);
                [b3_1_hat, B3_1_hat, tY3_1_hat] = EM_algorithmSingle(sy3_1, n, b3_1_hat, B3_1_hat, tY3_1_hat);
                [b3_2_hat, B3_2_hat, tY3_2_hat] = EM_algorithmSingle(sy3_2, n, b3_2_hat, B3_2_hat, tY3_2_hat);
                [b3_3_hat, B3_3_hat, tY3_3_hat] = EM_algorithmSingle(sy3_3, n, b3_3_hat, B3_3_hat, tY3_3_hat);

                z_hat1_1 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_1_hat, B1_1_hat, m, n);
                z_hat1_2 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_2_hat, B1_2_hat, m, n);
                z_hat1_3 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_3_hat, B1_3_hat, m, n);
                z_hat1 = 1 - (z_hat1_1 * z_hat1_2 * z_hat1_3);

                z_hat2_1 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_1_hat, B2_1_hat, m, n);
                z_hat2_2 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_2_hat, B2_2_hat, m, n);
                z_hat2_3 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_3_hat, B2_3_hat, m, n);
                z_hat2 = 1 - (z_hat2_1 * z_hat2_2 * z_hat2_3);

                z_hat3_1 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_1_hat, B3_1_hat, m, n);
                z_hat3_2 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_2_hat, B3_2_hat, m, n);
                z_hat3_3 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_3_hat, B3_3_hat, m, n);
                z_hat3 = 1 - (z_hat3_1 * z_hat3_2 * z_hat3_3);

                r_local(1) = z_hat1;
                r_local(2) = (1 - z_hat1) * z_hat2;
                r_local(3) = (1 - z_hat1) * (1 - z_hat2) * z_hat3;

                rs = sum(r_local);
                diff_rs = abs(rs - Rs);
                Rs = rs;
                if diff_rs < tol
                    break;
                end
            end

            sj(i) = toc(tStart);
            dd(i) = t;
            Rs_hat(i) = Rs;
        end
    else
        for i = 1:num_experiments
            rng(seed_master + 100000 * sIdx + i, 'twister');
            tStart = tic;

            Rs = 0;
            r_local = zeros(3, 1);

            % FIXED-SAMPLE mode (serial branch)
            sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
            sy1_1 = GenerateSamples(beta1,   B1,   Ty1,   num_samples);
            sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);
            sy1_3 = GenerateSamples(beta1_3, B1_3, Ty1_3, num_samples);

            sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
            sy2_1 = GenerateSamples(beta2,   B2,   Ty2,   num_samples);
            sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);
            sy2_3 = GenerateSamples(beta2_3, B2_3, Ty2_3, num_samples);

            sx3 = GenerateSamples(alpha3, A3, Tx3, num_samples);
            sy3_1 = GenerateSamples(beta3,   B3,   Ty3,   num_samples);
            sy3_2 = GenerateSamples(beta3_2, B3_2, Ty3_2, num_samples);
            sy3_3 = GenerateSamples(beta3_3, B3_3, Ty3_3, num_samples);

            [alpha1_hat, A1_hat, tX1_hat] = initDistValFunction(m);
            [b1_1_hat, B1_1_hat, tY1_1_hat] = initDistValFunction(n);
            [b1_2_hat, B1_2_hat, tY1_2_hat] = initDistValFunction(n);
            [b1_3_hat, B1_3_hat, tY1_3_hat] = initDistValFunction(n);

            [alpha2_hat, A2_hat, tX2_hat] = initDistValFunction(m);
            [b2_1_hat, B2_1_hat, tY2_1_hat] = initDistValFunction(n);
            [b2_2_hat, B2_2_hat, tY2_2_hat] = initDistValFunction(n);
            [b2_3_hat, B2_3_hat, tY2_3_hat] = initDistValFunction(n);

            [alpha3_hat, A3_hat, tX3_hat] = initDistValFunction(m);
            [b3_1_hat, B3_1_hat, tY3_1_hat] = initDistValFunction(n);
            [b3_2_hat, B3_2_hat, tY3_2_hat] = initDistValFunction(n);
            [b3_3_hat, B3_3_hat, tY3_3_hat] = initDistValFunction(n);

            for t = 1:max_iters
                [alpha1_hat, A1_hat, tX1_hat] = EM_algorithmSingle(sx1, m, alpha1_hat, A1_hat, tX1_hat);
                [b1_1_hat, B1_1_hat, tY1_1_hat] = EM_algorithmSingle(sy1_1, n, b1_1_hat, B1_1_hat, tY1_1_hat);
                [b1_2_hat, B1_2_hat, tY1_2_hat] = EM_algorithmSingle(sy1_2, n, b1_2_hat, B1_2_hat, tY1_2_hat);
                [b1_3_hat, B1_3_hat, tY1_3_hat] = EM_algorithmSingle(sy1_3, n, b1_3_hat, B1_3_hat, tY1_3_hat);

                [alpha2_hat, A2_hat, tX2_hat] = EM_algorithmSingle(sx2, m, alpha2_hat, A2_hat, tX2_hat);
                [b2_1_hat, B2_1_hat, tY2_1_hat] = EM_algorithmSingle(sy2_1, n, b2_1_hat, B2_1_hat, tY2_1_hat);
                [b2_2_hat, B2_2_hat, tY2_2_hat] = EM_algorithmSingle(sy2_2, n, b2_2_hat, B2_2_hat, tY2_2_hat);
                [b2_3_hat, B2_3_hat, tY2_3_hat] = EM_algorithmSingle(sy2_3, n, b2_3_hat, B2_3_hat, tY2_3_hat);

                [alpha3_hat, A3_hat, tX3_hat] = EM_algorithmSingle(sx3, m, alpha3_hat, A3_hat, tX3_hat);
                [b3_1_hat, B3_1_hat, tY3_1_hat] = EM_algorithmSingle(sy3_1, n, b3_1_hat, B3_1_hat, tY3_1_hat);
                [b3_2_hat, B3_2_hat, tY3_2_hat] = EM_algorithmSingle(sy3_2, n, b3_2_hat, B3_2_hat, tY3_2_hat);
                [b3_3_hat, B3_3_hat, tY3_3_hat] = EM_algorithmSingle(sy3_3, n, b3_3_hat, B3_3_hat, tY3_3_hat);

                z_hat1_1 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_1_hat, B1_1_hat, m, n);
                z_hat1_2 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_2_hat, B1_2_hat, m, n);
                z_hat1_3 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_3_hat, B1_3_hat, m, n);
                z_hat1 = 1 - (z_hat1_1 * z_hat1_2 * z_hat1_3);

                z_hat2_1 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_1_hat, B2_1_hat, m, n);
                z_hat2_2 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_2_hat, B2_2_hat, m, n);
                z_hat2_3 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_3_hat, B2_3_hat, m, n);
                z_hat2 = 1 - (z_hat2_1 * z_hat2_2 * z_hat2_3);

                z_hat3_1 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_1_hat, B3_1_hat, m, n);
                z_hat3_2 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_2_hat, B3_2_hat, m, n);
                z_hat3_3 = Scrm(alpha3_hat, A3_hat, tX3_hat, b3_3_hat, B3_3_hat, m, n);
                z_hat3 = 1 - (z_hat3_1 * z_hat3_2 * z_hat3_3);

                r_local(1) = z_hat1;
                r_local(2) = (1 - z_hat1) * z_hat2;
                r_local(3) = (1 - z_hat1) * (1 - z_hat2) * z_hat3;

                rs = sum(r_local);
                diff_rs = abs(rs - Rs);
                Rs = rs;
                if diff_rs < tol
                    break;
                end
            end

            sj(i) = toc(tStart);
            dd(i) = t;
            Rs_hat(i) = Rs;
        end
    end

    
    estimate_mean(sIdx) = mean(Rs_hat);
    errors = Rs_hat - true_value;
    signed_bias(sIdx) = mean(errors);
    abs_bias(sIdx) = abs(signed_bias(sIdx));
    mae(sIdx) = mean(abs(errors));
    rmse(sIdx) = sqrt(mean(errors.^2));
    std_Rs(sIdx) = std(Rs_hat, 0);
    stderr_mean(sIdx) = std_Rs(sIdx) / sqrt(num_experiments);
    dd_mean(sIdx) = mean(dd);
    sj_mean(sIdx) = mean(sj);

    
    if BOOTSTRAP_CI_ENABLED
        B = BOOTSTRAP_B;
        N = num_experiments;
        rng(bootstrap_seed_master + 100000 * sIdx, 'twister');
        idx_mat = randi(N, N, B);
        mu_star = zeros(B, 1);

        if use_parfor
            parfor b = 1:B
                mu_star(b) = mean(Rs_hat(idx_mat(:, b)));
            end
        else
            for b = 1:B
                mu_star(b) = mean(Rs_hat(idx_mat(:, b)));
            end
        end

        mu_star_sorted = sort(mu_star);
        lo_idx = max(1, ceil(0.025 * B));
        hi_idx = min(B, floor(0.975 * B));
        estimate_mean_ci_low(sIdx) = mu_star_sorted(lo_idx);
        estimate_mean_ci_high(sIdx) = mu_star_sorted(hi_idx);
    end

    fprintf('\n=== num_samples = %d ===\n', num_samples);
    fprintf('Experiments: %d\n', num_experiments);
    fprintf('True value: %.6f\n', true_value);
    fprintf('Estimate mean: %.6f\n', estimate_mean(sIdx));
    fprintf('Signed bias (mean error): %.6f\n', signed_bias(sIdx));
    fprintf('Abs bias |mean error|: %.6f\n', abs_bias(sIdx));
    fprintf('MAE (mean abs error): %.6f\n', mae(sIdx));
    fprintf('RMSE: %.6f\n', rmse(sIdx));
    fprintf('Std of estimates: %.6f\n', std_Rs(sIdx));
    fprintf('StdErr of mean estimate: %.6f\n', stderr_mean(sIdx));
    fprintf('Avg iterations to converge: %.6f\n', dd_mean(sIdx));
    fprintf('Avg runtime per experiment (s): %.6f\n', sj_mean(sIdx));
    if BOOTSTRAP_CI_ENABLED
        fprintf('Bootstrap 95%% CI for estimate_mean: [%.6f, %.6f] (B=%d)\n', estimate_mean_ci_low(sIdx), estimate_mean_ci_high(sIdx), BOOTSTRAP_B);
    end
end

Results = table(sample_sizes(:), estimate_mean, estimate_mean_ci_low, estimate_mean_ci_high, signed_bias, abs_bias, mae, rmse, std_Rs, stderr_mean, dd_mean, sj_mean, ...
    'VariableNames', {'num_samples','estimate_mean','estimate_mean_ci_low','estimate_mean_ci_high','signed_bias','abs_bias','mae','rmse','std_Rs','stderr_mean','dd_mean','sj_mean'});
disp(' ');
disp('Summary across sample sizes:');

Results_disp = table( ...
    sample_sizes(:), ...
    string(compose('%.6f', estimate_mean)), ...
    string(compose('%.6f', estimate_mean_ci_low)), ...
    string(compose('%.6f', estimate_mean_ci_high)), ...
    string(compose('%.6f', signed_bias)), ...
    string(compose('%.6f', abs_bias)), ...
    string(compose('%.6f', mae)), ...
    string(compose('%.6f', rmse)), ...
    string(compose('%.6f', std_Rs)), ...
    string(compose('%.6f', stderr_mean)), ...
    string(compose('%.6f', dd_mean)), ...
    string(compose('%.6f', sj_mean)), ...
    'VariableNames', Results.Properties.VariableNames);
disp(Results_disp);


ci95 = 1.96 * stderr_mean; 

figure('Name','RMSE vs num\_samples');
plot(sample_sizes, rmse, '-o', 'LineWidth', 1.5);
grid on;
xlabel('num\_samples');
ylabel('RMSE');
title('RMSE vs num\_samples');

if PLOT_ESTIMATE_MEAN_BOOTSTRAP_CI_FIGURE
    figure('Name','Estimate mean with bootstrap 95% CI vs num\_samples');
    if BOOTSTRAP_CI_ENABLED
        lo = estimate_mean - estimate_mean_ci_low;
        hi = estimate_mean_ci_high - estimate_mean;
        eb2 = errorbar(sample_sizes, estimate_mean, lo, hi, 'o-', 'LineWidth', 1.5);
        if isprop(eb2, 'CapSize')
            eb2.CapSize = 8;
        end
    else
        plot(sample_sizes, estimate_mean, '-o', 'LineWidth', 1.5);
    end
    grid on;
    xlabel('num\_samples');
    ylabel('Estimate mean');
    title('Estimate mean with bootstrap 95% CI');
    if exist('yline', 'file') == 2
        yline(true_value, '--', 'LineWidth', 1.0);
    else
        xl = xlim;
        line(xl, [true_value true_value], 'LineStyle', '--', 'LineWidth', 1.0, 'Color', [0 0 0]);
    end
end

figure('Name','Std vs num\_samples');
plot(sample_sizes, std_Rs, '-o', 'LineWidth', 1.5);
grid on;
xlabel('num\_samples');
ylabel('Std(Rs\_hat)');
title('Std of estimates vs num\_samples');

figure('Name','Signed bias with normal-approx 95% CI vs num\_samples');
eb = errorbar(sample_sizes, signed_bias, ci95, 'o-', 'LineWidth', 1.5);
if isprop(eb, 'CapSize')
    eb.CapSize = 8;
end
grid on;
xlabel('num\_samples');
ylabel('Signed bias (mean error)');
title('Signed bias (mean error) with normal-approx 95% CI');
if exist('yline', 'file') == 2
    yline(0, '--', 'LineWidth', 1.0);
else
    xl = xlim;
    line(xl, [0 0], 'LineStyle', '--', 'LineWidth', 1.0, 'Color', [0 0 0]);
end

figure('Name','MAE vs num\_samples');
plot(sample_sizes, mae, '-o', 'LineWidth', 1.5);
grid on;
xlabel('num\_samples');
ylabel('MAE');
title('MAE vs num\_samples');
