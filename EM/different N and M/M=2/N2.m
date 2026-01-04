m = 3;
n = 3;


seed_master = 20251226;

tol = 1e-6;
true_value = 0.949319;


num_experiments = 200;
num_samples = 200;
max_iters = 1000;


BOOTSTRAP_CI_ENABLED = true;
BOOTSTRAP_B = 2000;
bootstrap_seed_master = 20251227;

use_parfor = license('test', 'Distrib_Computing_Toolbox');

Rs_hat = zeros(num_experiments, 1);
sj = zeros(num_experiments, 1); 
dd = zeros(num_experiments, 1); 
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
beta1_2=[  0.1135 ,   0.5373  ,  0.3492

];
B1_2=[ 0.5920 ,   0.1065 ,   0.1106;
    0.0063   , 0.3397  ,  0.5263;
    0.3394  ,  0.0695 ,   0.4037];
Ty1_2=[0.1908;
    0.1277;
    0.1874];




alpha2=[    0.3746 ,   0.4435,    0.1819
];
A2=[0.2556  ,  0.1355  ,  0.5077;
    0.1668 ,   0.2523    ,0.3883;
    0.2778 ,   0.1634,    0.3991
];
Tx2=[ 0.1012;
    0.1926;
    0.1598
];
beta2=[     0.4631  ,  0.1737   , 0.3632];
B2=[   0.0752,    0.3536  ,  0.4063;
    0.4009  ,  0.1720    ,0.3103;
    0.4099,    0.2300    ,0.2053
];
Ty2=[0.1649;
    0.1168;
    0.1547
];
beta2_2=[    0.2077,    0.7675  ,  0.0248];
B2_2=[  0.3780  ,  0.2160  ,  0.2185;
    0.0334 ,   0.3972 ,   0.4347;
    0.3355  ,  0.3280  ,  0.1605];
Ty2_2=[0.1875;
    0.1346;
    0.1760];



if use_parfor
    parfor i = 1:num_experiments
        rng(seed_master + i, 'twister');
        tStart = tic;

        
        Rs = 0;
        r_local = zeros(2, 1);

        
        sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
        sy1_1 = GenerateSamples(beta1, B1, Ty1, num_samples);
        sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);

        sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
        sy2_1 = GenerateSamples(beta2, B2, Ty2, num_samples);
        sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);

        
        [alpha1_hat, A1_hat, tX1_hat] = initDistValFunction(m);
        [b1_1_hat, B1_1_hat, tY1_1_hat] = initDistValFunction(n);
        [b1_2_hat, B1_2_hat, tY1_2_hat] = initDistValFunction(n);

        [alpha2_hat, A2_hat, tX2_hat] = initDistValFunction(m);
        [b2_1_hat, B2_1_hat, tY2_1_hat] = initDistValFunction(n);
        [b2_2_hat, B2_2_hat, tY2_2_hat] = initDistValFunction(n);

        for iter = 1:max_iters
            [alpha1_hat, A1_hat, tX1_hat] = EM_algorithmSingle(sx1, m, alpha1_hat, A1_hat, tX1_hat);
            [b1_1_hat, B1_1_hat, tY1_1_hat] = EM_algorithmSingle(sy1_1, n, b1_1_hat, B1_1_hat, tY1_1_hat);
            [b1_2_hat, B1_2_hat, tY1_2_hat] = EM_algorithmSingle(sy1_2, n, b1_2_hat, B1_2_hat, tY1_2_hat);

            [alpha2_hat, A2_hat, tX2_hat] = EM_algorithmSingle(sx2, m, alpha2_hat, A2_hat, tX2_hat);
            [b2_1_hat, B2_1_hat, tY2_1_hat] = EM_algorithmSingle(sy2_1, n, b2_1_hat, B2_1_hat, tY2_1_hat);
            [b2_2_hat, B2_2_hat, tY2_2_hat] = EM_algorithmSingle(sy2_2, n, b2_2_hat, B2_2_hat, tY2_2_hat);

            z_hat1_1 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_1_hat, B1_1_hat, m, n);
            z_hat1_2 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_2_hat, B1_2_hat, m, n);
            z_hat1 = 1 - (z_hat1_1 * z_hat1_2);

            z_hat2_1 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_1_hat, B2_1_hat, m, n);
            z_hat2_2 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_2_hat, B2_2_hat, m, n);
            z_hat2 = 1 - (z_hat2_1 * z_hat2_2);
     
     
     
    

     
   
            r_local(1) = z_hat1;
            r_local(2) = (1 - z_hat1) * z_hat2;

            rs = sum(r_local);
            diff_rs = abs(rs - Rs);
            Rs = rs;
            if diff_rs < tol
                break;
            end
        end

        sj(i) = toc(tStart);
        dd(i) = iter;
        Rs_hat(i) = Rs;
    end
else
    for i = 1:num_experiments
        rng(seed_master + i, 'twister');
        tStart = tic;

        Rs = 0;
        r_local = zeros(2, 1);

       
        sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
        sy1_1 = GenerateSamples(beta1, B1, Ty1, num_samples);
        sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);

        sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
        sy2_1 = GenerateSamples(beta2, B2, Ty2, num_samples);
        sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);

        [alpha1_hat, A1_hat, tX1_hat] = initDistValFunction(m);
        [b1_1_hat, B1_1_hat, tY1_1_hat] = initDistValFunction(n);
        [b1_2_hat, B1_2_hat, tY1_2_hat] = initDistValFunction(n);

        [alpha2_hat, A2_hat, tX2_hat] = initDistValFunction(m);
        [b2_1_hat, B2_1_hat, tY2_1_hat] = initDistValFunction(n);
        [b2_2_hat, B2_2_hat, tY2_2_hat] = initDistValFunction(n);

        for iter = 1:max_iters
            [alpha1_hat, A1_hat, tX1_hat] = EM_algorithmSingle(sx1, m, alpha1_hat, A1_hat, tX1_hat);
            [b1_1_hat, B1_1_hat, tY1_1_hat] = EM_algorithmSingle(sy1_1, n, b1_1_hat, B1_1_hat, tY1_1_hat);
            [b1_2_hat, B1_2_hat, tY1_2_hat] = EM_algorithmSingle(sy1_2, n, b1_2_hat, B1_2_hat, tY1_2_hat);

            [alpha2_hat, A2_hat, tX2_hat] = EM_algorithmSingle(sx2, m, alpha2_hat, A2_hat, tX2_hat);
            [b2_1_hat, B2_1_hat, tY2_1_hat] = EM_algorithmSingle(sy2_1, n, b2_1_hat, B2_1_hat, tY2_1_hat);
            [b2_2_hat, B2_2_hat, tY2_2_hat] = EM_algorithmSingle(sy2_2, n, b2_2_hat, B2_2_hat, tY2_2_hat);

            z_hat1_1 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_1_hat, B1_1_hat, m, n);
            z_hat1_2 = Scrm(alpha1_hat, A1_hat, tX1_hat, b1_2_hat, B1_2_hat, m, n);
            z_hat1 = 1 - (z_hat1_1 * z_hat1_2);

            z_hat2_1 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_1_hat, B2_1_hat, m, n);
            z_hat2_2 = Scrm(alpha2_hat, A2_hat, tX2_hat, b2_2_hat, B2_2_hat, m, n);
            z_hat2 = 1 - (z_hat2_1 * z_hat2_2);

            r_local(1) = z_hat1;
            r_local(2) = (1 - z_hat1) * z_hat2;

            rs = sum(r_local);
            diff_rs = abs(rs - Rs);
            Rs = rs;
            if diff_rs < tol
                break;
            end
        end

        sj(i) = toc(tStart);
        dd(i) = iter;
        Rs_hat(i) = Rs;
    end
end


estimate_mean = mean(Rs_hat);
errors = Rs_hat - true_value;
signed_bias = mean(errors);
abs_bias = abs(signed_bias);
mae = mean(abs(errors));
rmse = sqrt(mean(errors.^2));
std_Rs = std(Rs_hat, 0);
stderr_mean = std_Rs / sqrt(num_experiments);
dd_mean = mean(dd);
sj_mean = mean(sj);

estimate_mean_ci_low = nan;
estimate_mean_ci_high = nan;
if BOOTSTRAP_CI_ENABLED
    B = BOOTSTRAP_B;
    N = num_experiments;
    rng(bootstrap_seed_master, 'twister');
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
    estimate_mean_ci_low = mu_star_sorted(lo_idx);
    estimate_mean_ci_high = mu_star_sorted(hi_idx);
end

fprintf('\n=== alpha21 | num_samples = %d ===\n', num_samples);
fprintf('Experiments: %d\n', num_experiments);
fprintf('True value: %.6f\n', true_value);
fprintf('Estimate mean: %.6f\n', estimate_mean);
fprintf('Signed bias (mean error): %.6f\n', signed_bias);
fprintf('Abs bias |mean error|: %.6f\n', abs_bias);
fprintf('MAE (mean abs error): %.6f\n', mae);
fprintf('RMSE: %.6f\n', rmse);
fprintf('Std of estimates: %.6f\n', std_Rs);
fprintf('StdErr of mean estimate: %.6f\n', stderr_mean);
fprintf('Avg iterations to converge: %.6f\n', dd_mean);
fprintf('Avg runtime per experiment (s): %.6f\n', sj_mean);
if BOOTSTRAP_CI_ENABLED
    fprintf('Bootstrap 95%% CI for estimate_mean: [%.6f, %.6f] (B=%d)\n', estimate_mean_ci_low, estimate_mean_ci_high, BOOTSTRAP_B);
end

