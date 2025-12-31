m = 3;
n = 3;


seed_master = 20251225;

  tol = 1e-6;
true_value = 0.998926;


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


alpha1=[  0.5417  ,  0.4470  ,  0.0113];
A1=[0.1234,    0.5465,    0.1414;
    0.4187   , 0.1556,    0.3221;
    0.1934,    0.3107,    0.3391];
Tx1=[0.1888;
    0.1036;
    0.1567];
beta1=[    0.0684  ,  0.1867   , 0.7449];
B1=[ 0.1271 ,   0.1805,    0.5411;
    0.4298 ,   0.2213   , 0.1526;
    0.3729  ,  0.2379  ,  0.2502];
Ty1=[  0.1512;
    0.1963;
    0.1390];
beta1_2=[  0.1135 ,   0.5373  ,  0.3492];
B1_2=[ 0.5920 ,   0.1065 ,   0.1106;
    0.0063   , 0.3397  ,  0.5263;
    0.3394  ,  0.0695 ,   0.4037];
Ty1_2=[0.1908;
    0.1277;
    0.1874];
beta1_3=[      0.3619  ,  0.2734  ,  0.3647];
B1_3=[  0.2052  ,  0.2393,    0.3872;
    0.1391   , 0.1605    ,0.5708;
    0.4714  ,  0.1565   , 0.1799];
Ty1_3=[ 0.1684;
    0.1297;
    0.1923];

alpha2=[    0.3746 ,   0.4435,    0.1819];
A2=[0.2556  ,  0.1355  ,  0.5077;
    0.1668 ,   0.2523    ,0.3883;
    0.2778 ,   0.1634,    0.3991];
Tx2=[ 0.1012;
    0.1926;
    0.1598];
beta2=[     0.4631  ,  0.1737   , 0.3632];
B2=[   0.0752,    0.3536  ,  0.4063;
    0.4009  ,  0.1720    ,0.3103;
    0.4099,    0.2300    ,0.2053];
Ty2=[0.1649;
    0.1168;
    0.1547];
beta2_2=[    0.2077,    0.7675  ,  0.0248];
B2_2=[  0.3780  ,  0.2160  ,  0.2185;
    0.0334 ,   0.3972 ,   0.4347;
    0.3355  ,  0.3280  ,  0.1605];
Ty2_2=[0.1875;
    0.1346;
    0.1760];
beta2_3=[    0.3469 ,   0.3467 ,   0.3064];
B2_3=[0.4111 ,   0.0585,    0.3767;
    0.1529 ,   0.0710 ,   0.5936;
    0.0808,    0.3290 ,   0.4418];
Ty2_3=[
    0.1537;
    0.1825;
    0.1483];

alpha3=[   0.1930 ,   0.4104  ,  0.3966];
A3=[ 0.3790  ,  0.4763,    0.0256;
    0.4472 ,   0.0718,    0.3136;
    0.3286  ,  0.2399 ,   0.2496];
Tx3=[
    0.1191;
    0.1674;
    0.1819];
beta3=[   0.3677   , 0.3495   , 0.2828];
B3=[ 0.3333   , 0.4755 ,   0.0834;
    0.3621  ,  0.2631,    0.2005;
    0.6310   , 0.1919    ,0.0539];
Ty3=[ 0.1079;
    0.1742;
    0.1233];

beta3_2=[     0.2882 ,   0.6140 ,   0.0978];
B3_2=[ 0.2144,    0.1999,    0.4175;
    0.2821   , 0.2733 ,   0.2952;
    0.2523  ,  0.3775 ,   0.1762];
Ty3_2=[
    0.1683;
    0.1494;
    0.1940];

beta3_3=[ 0.2476 ,   0.5262 ,   0.2262];
B3_3=[ 0.4579,    0.1030 ,   0.2997;
    0.5880 ,   0.2159   , 0.0382;
    0.1271,    0.5012  ,  0.2558];
Ty3_3=[ 0.1395;
    0.1579;
    0.1158];


tv1_1 = Scrm(alpha1, A1, Tx1, beta1,   B1,   m, n);
tv1_2 = Scrm(alpha1, A1, Tx1, beta1_2, B1_2, m, n);
tv1_3 = Scrm(alpha1, A1, Tx1, beta1_3, B1_3, m, n);
z1_true = 1 - (tv1_1 * tv1_2 * tv1_3);

tv2_1 = Scrm(alpha2, A2, Tx2, beta2,   B2,   m, n);
tv2_2 = Scrm(alpha2, A2, Tx2, beta2_2, B2_2, m, n);
tv2_3 = Scrm(alpha2, A2, Tx2, beta2_3, B2_3, m, n);
z2_true = 1 - (tv2_1 * tv2_2 * tv2_3);

tv3_1 = Scrm(alpha3, A3, Tx3, beta3,   B3,   m, n);
tv3_2 = Scrm(alpha3, A3, Tx3, beta3_2, B3_2, m, n);
tv3_3 = Scrm(alpha3, A3, Tx3, beta3_3, B3_3, m, n);
z3_true = 1 - (tv3_1 * tv3_2 * tv3_3);

true_value_from_params = 1 - (1 - z1_true) * (1 - z2_true) * (1 - z3_true);
fprintf('Sanity-check true_value: hard-coded=%.6f, from_params=%.6f, diff=%.6g\n', true_value, true_value_from_params, true_value - true_value_from_params);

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
mae_ci_low = nan(num_sizes, 1);
mae_ci_high = nan(num_sizes, 1);


if use_parfor
    p = gcp('nocreate');
    if isempty(p)
        parpool('IdleTimeout', Inf);
    else
        p.IdleTimeout = Inf;
    end
end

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

    % Metrics for this sample size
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
        mae_star = zeros(B, 1);

        if use_parfor
            parfor b = 1:B
                x = Rs_hat(idx_mat(:, b));
                mu_star(b) = mean(x);
                mae_star(b) = mean(abs(x - true_value));
            end
        else
            for b = 1:B
                x = Rs_hat(idx_mat(:, b));
                mu_star(b) = mean(x);
                mae_star(b) = mean(abs(x - true_value));
            end
        end

        lo_idx = max(1, ceil(0.025 * B));
        hi_idx = min(B, floor(0.975 * B));

        mu_star_sorted = sort(mu_star);
        estimate_mean_ci_low(sIdx) = mu_star_sorted(lo_idx);
        estimate_mean_ci_high(sIdx) = mu_star_sorted(hi_idx);

        mae_star_sorted = sort(mae_star);
        mae_ci_low(sIdx) = mae_star_sorted(lo_idx);
        mae_ci_high(sIdx) = mae_star_sorted(hi_idx);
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
        fprintf('Bootstrap 95%% CI for MAE: [%.6f, %.6f] (B=%d)\n', mae_ci_low(sIdx), mae_ci_high(sIdx), BOOTSTRAP_B);
    end
end


Results = table(sample_sizes(:), estimate_mean, estimate_mean_ci_low, estimate_mean_ci_high, signed_bias, abs_bias, mae, mae_ci_low, mae_ci_high, rmse, std_Rs, stderr_mean, dd_mean, sj_mean, ...
    'VariableNames', {'num_samples','estimate_mean','estimate_mean_ci_low','estimate_mean_ci_high','signed_bias','abs_bias','mae','mae_ci_low','mae_ci_high','rmse','std_Rs','stderr_mean','dd_mean','sj_mean'});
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
    string(compose('%.6f', mae_ci_low)), ...
    string(compose('%.6f', mae_ci_high)), ...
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
