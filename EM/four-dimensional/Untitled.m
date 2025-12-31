
m = 4;
n = 4;


seed_master = 20251225;

tol = 1e-6;
true_value = 0.999519;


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


alpha1=[    0.0529 ,   0.2094,    0.3643    ,0.3733

];
A1=[
    0.1201 ,   0.4184 ,   0.1013  ,  0.1690;
    0.3363  ,  0.0949  ,  0.0237 ,   0.3799;
    0.3476   , 0.2020   , 0.3301,    0.0114;
    0.2515,    0.2343    ,0.2555 ,   0.1204];
Tx1=[0.1912;
    0.1653;
    0.1089;
    0.1383
];
beta1=[  0.3133  ,  0.2733 ,   0.2500    ,0.1634];
B1=[ 0.1468   , 0.0740  ,  0.2615,    0.3206;
    0.1790,    0.0291 ,   0.2680    ,0.3305;
    0.3306    ,0.0064    ,0.2406  ,  0.2758;
    0.2855  ,  0.2899   ,0.2019   , 0.0445
];
Ty1=[0.1970;
    0.1933;
    0.1466;
    0.1782];
beta1_2=[  0.3530  ,  0.0464  ,  0.3884  ,  0.2122
];
B1_2=[ 0.3126 ,   0.1179   , 0.1366,    0.3275;
    0.2117  ,  0.3092   , 0.2399 ,   0.1054;
    0.1175  ,  0.1422  ,  0.3274    ,0.2541;
    0.2079 ,   0.2589 ,   0.2013,    0.1903];
Ty1_2=[
    0.1054;
    0.1338;
    0.1588;
    0.1416
];
beta1_3=[ 0.3346 ,   0.3305,    0.2522    ,0.0827

];
B1_3=[0.1171    ,0.3209 ,   0.1145,    0.2929;
    0.3385 ,   0.1783 ,   0.1029    ,0.2529;
    0.2998  ,  0.2657    ,0.0038 ,   0.3229;
    0.3549   , 0.0196   , 0.1741  ,  0.3243];
Ty1_3=[ 0.1545;
    0.1274;
    0.1078;
    0.1270];


alpha2=[  0.3944,    0.2900,    0.1498 ,   0.1658
];
A2=[  0.2929   , 0.1110  ,  0.0832  ,  0.3896;
    0.5993,    0.0692  ,  0.1169  ,  0.0636;
    0.1342    ,0.6221    ,0.0688 ,   0.0307;
    0.3958   , 0.1598   , 0.0917   , 0.1737];
Tx2=[  0.1233;
    0.1510;
    0.1443;
    0.1790];
beta2=[ 0.4994,    0.2715,    0.0582 ,   0.1709];
B2=[0.2551 ,   0.0356   , 0.3272 ,   0.2818;
    0.2923 ,   0.1749,    0.3222    ,0.0495;
    0.2436   , 0.2410    ,0.1874  ,  0.1624;
    0.3392    ,0.0452 ,   0.2647  ,  0.2342];
Ty2=[0.1002;
    0.1610;
    0.1657;
    0.1167];
beta2_2=[   0.1106 ,   0.4180 ,   0.1226  ,  0.3488
];
B2_2=[  0.1974  ,  0.3500  ,  0.1964 ,   0.1181;
    0.1550  ,  0.3251  ,  0.1779  ,  0.2116;
    0.3027,    0.1020  ,  0.2607,    0.2300;
    0.0197 ,   0.2204,    0.4092,    0.1738];
Ty2_2=[0.1381;
    0.1305;
    0.1046;
    0.1770];
beta2_3=[   0.3503 ,   0.1593,    0.3011  ,  0.1893
];
B2_3=[ 0.0381   , 0.2792   , 0.3613  ,  0.1929;
    0.3771   , 0.1240  ,  0.3220  ,  0.0607;
    0.0620  ,  0.2633 ,   0.1639   , 0.3611;
    0.2023 ,   0.3624   , 0.1459 ,   0.1857
];
Ty2_3=[0.1285;
    0.1163;
    0.1496;
    0.1036];


alpha3=[  0.4393   , 0.2125    ,0.2204    ,0.1278];
A3=[ 0.2304   , 0.2652    ,0.1418    ,0.2437;
    0.0092  ,  0.0399 ,   0.4640 ,   0.3100;
    0.3196  ,  0.0967  ,  0.2126  ,  0.2042;
    0.0818   , 0.1870,    0.0654   , 0.4752];
Tx3=[ 0.1189;
    0.1769;
    0.1668;
    0.1906];
beta3=[   0.2818  ,  0.1454 ,   0.2962  ,  0.2766
];
B3=[ 0.2370,    0.2559  ,  0.1755,    0.2210;
    0.0796  ,  0.4412  ,  0.0671   , 0.2840;
    0.2859  ,  0.3477   , 0.2307  ,  0.0280;
    0.2668  ,  0.0953  ,  0.1812  ,  0.3283];
Ty3=[
    0.1106;
    0.1280;
    0.1077;
    0.1284];
beta3_2=[    0.2591,    0.2355 ,   0.3935  ,  0.1119];
B3_2=[0.1031 ,   0.2869,    0.1930,    0.2478;
    0.0690  ,  0.2366,    0.1803  ,  0.3921;
    0.4011  ,  0.0801    ,0.0129  ,  0.3359;
    0.2779   , 0.2901,    0.0848   , 0.2369];
Ty3_2=[0.1692;
    0.1220;
    0.1699;
    0.1104];
beta3_3=[   0.3593 ,   0.2017,    0.3518    ,0.0872
];
B3_3=[ 0.3543  ,  0.2805  ,  0.0126   , 0.2172;
    0.1734  ,  0.1238   , 0.3117 ,   0.2759;
    0.1165   , 0.1855   , 0.2729  ,  0.2919;
    0.1338   , 0.4231  ,  0.0466   , 0.2632
];
Ty3_3=[ 0.1354;
    0.1151;
    0.1332;
    0.1333];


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

% Run all sample sizes, collect metrics, and plot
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


