

m = 3;
n = 3;


seed_master = 20251226;
bootstrap_seed_master = 20251227;

tol = 1e-6;
true_value = 0.999999;


num_samples = 200;
max_iters = 1000;


num_experiments = 200;


BOOTSTRAP_CI_ENABLED = true;
BOOTSTRAP_B = 2000;

use_parfor = license('test', 'Distrib_Computing_Toolbox');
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
beta1_3=[      0.3619  ,  0.2734  ,  0.3647];
B1_3=[  0.2052  ,  0.2393,    0.3872;
    0.1391   , 0.1605    ,0.5708;
    0.4714  ,  0.1565   , 0.1799];
Ty1_3=[ 0.1684;
    0.1297;
    0.1923];

beta1_4=[      0.6701 , 0.0203  ,  0.3095];
B1_4=[   0.4544   , 0.4305  ,  0.0385;
    0.3644   , 0.1884    ,0.2746;
    0.2334  ,  0.5930   , 0.0275];
Ty1_4=[ 0.0766;
    0.1727;
    0.1461];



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
beta2_3=[    0.3469 ,   0.3467 ,   0.3064];
B2_3=[0.4111 ,   0.0585,    0.3767;
    0.1529 ,   0.0710 ,   0.5936;
    0.0808,    0.3290 ,   0.4418];
Ty2_3=[
    0.1537;
    0.1825;
    0.1483];
beta2_4=[     0.6242,    0.2800    ,0.0957];
B2_4=[0.7289 ,   0.0258  ,  0.0954;
    0.3774   , 0.4463    ,0.1110;
    0.2723   , 0.3156   , 0.2908];
Ty2_4=[
    0.1498;
    0.0653;
    0.1213];



alpha3=[   0.1930 ,   0.4104  ,  0.3966];
A3=[ 0.3790  ,  0.4763,    0.0256;
    0.4472 ,   0.0718,    0.3136;
    0.3286  ,  0.2399 ,   0.2496
];
Tx3=[ 0.1191;
    0.1674;
    0.1819];
beta3=[   0.3677   , 0.3495   , 0.2828];
B3=[ 0.3333   , 0.4755 ,   0.0834;
    0.3621  ,  0.2631,    0.2005;
    0.6310   , 0.1919    ,0.0539];
Ty3=[ 0.1079;
    0.1742;
    0.1233];
beta3_2=[     0.2882 ,   0.6140 ,   0.0978

];
B3_2=[ 0.2144,    0.1999,    0.4175;
    0.2821   , 0.2733 ,   0.2952;
    0.2523  ,  0.3775 ,   0.1762];
Ty3_2=[
    0.1683;
    0.1494;
    0.1940];
beta3_3=[ 0.2476 ,   0.5262 ,   0.2262
];
B3_3=[ 0.4579,    0.1030 ,   0.2997;
    0.5880 ,   0.2159   , 0.0382;
    0.1271,    0.5012  ,  0.2558];
Ty3_3=[ 0.1395;
    0.1579;
    0.1158
];
beta3_4=[0.6099  ,  0.2844 ,   0.1058
];
B3_4=[  0.1593,    0.3501  ,  0.4801;
    0.2480   , 0.3929    ,0.1673;
    0.2188   , 0.0238  ,  0.6439];
Ty3_4=[ 0.0105;
    0.1918;
    0.1135
];

alpha4=[  0.2719 ,   0.1908  ,0.5373];
A4=[0.1576  ,  0.3517,    0.3083;
    0.4366 ,   0.3378,    0.0391;
    0.1442  ,  0.0273 ,   0.3017
];
Tx4=[ 0.1824;
    0.1865;
    0.5268];
beta4=[   0.7194   , 0.1490   , 0.1316];
B4=[ 0.1301   , 0.6514 ,   0.1955;
    0.0300  ,  0.0744,    0.0389;
    0.3231   , 0.1333    ,0.0605];
Ty4=[ 0.0230;
    0.8566;
    0.4830];
beta4_2=[     0.2372 ,   0.2139 ,   0.5489

];
B4_2=[ 0.3214,    0.2484,    0.3466;
    0.0740   , 0.0665 ,   0.0657;
    0.1332  ,  0.2437 ,   0.2268];
Ty4_2=[
    0.0836;
    0.7938;
    0.3963];
beta4_3=[ 0.1927 ,   0.5804 ,   0.2269
];
B4_3=[ 0.1493,    0.0608 ,   0.1134;
    0.1340 ,   0.1035   , 0.0285;
    0.2932,    0.2423  ,  0.2006];
Ty4_3=[ 0.6765;
    0.7340;
    0.2640
];
beta4_4=[ 0.6927  ,  0.2789   , 0.0284
];
B4_4=[  0.4040,    0.2293 ,   0.2882;
    0.2965  ,  0.3875   , 0.2874;
    0.4523   , 0.3463  ,  0.0666];
Ty4_4=[  0.0785;
    0.0285;
    0.1347
];


Rs_hat = zeros(num_experiments, 1);
sj = zeros(num_experiments, 1);
dd = zeros(num_experiments, 1);

if use_parfor
    parfor i = 1:num_experiments
        rng(seed_master + i, 'twister');
        tStart = tic;

       
        sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
        sy1_1 = GenerateSamples(beta1,   B1,   Ty1,   num_samples);
        sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);
        sy1_3 = GenerateSamples(beta1_3, B1_3, Ty1_3, num_samples);
        sy1_4 = GenerateSamples(beta1_4, B1_4, Ty1_4, num_samples);

        [EM_alpha_1, EM_A_1, EM_tX_1] = EM_algorithmSingle(sx1, m);
        [EM_beta1_1, EM_B1_1, ~] = EM_algorithmSingle(sy1_1, n);
        [EM_beta2_1, EM_B2_1, ~] = EM_algorithmSingle(sy1_2, n);
        [EM_beta3_1, EM_B3_1, ~] = EM_algorithmSingle(sy1_3, n);
        [EM_beta4_1, EM_B4_1, ~] = EM_algorithmSingle(sy1_4, n);

        sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
        sy2_1 = GenerateSamples(beta2,   B2,   Ty2,   num_samples);
        sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);
        sy2_3 = GenerateSamples(beta2_3, B2_3, Ty2_3, num_samples);
        sy2_4 = GenerateSamples(beta2_4, B2_4, Ty2_4, num_samples);

        [EM_alpha_2, EM_A_2, EM_tX_2] = EM_algorithmSingle(sx2, m);
        [EM_beta1_2, EM_B1_2, ~] = EM_algorithmSingle(sy2_1, n);
        [EM_beta2_2, EM_B2_2, ~] = EM_algorithmSingle(sy2_2, n);
        [EM_beta3_2, EM_B3_2, ~] = EM_algorithmSingle(sy2_3, n);
        [EM_beta4_2, EM_B4_2, ~] = EM_algorithmSingle(sy2_4, n);

        sx3 = GenerateSamples(alpha3, A3, Tx3, num_samples);
        sy3_1 = GenerateSamples(beta3,   B3,   Ty3,   num_samples);
        sy3_2 = GenerateSamples(beta3_2, B3_2, Ty3_2, num_samples);
        sy3_3 = GenerateSamples(beta3_3, B3_3, Ty3_3, num_samples);
        sy3_4 = GenerateSamples(beta3_4, B3_4, Ty3_4, num_samples);

        [EM_alpha_3, EM_A_3, EM_tX_3] = EM_algorithmSingle(sx3, m);
        [EM_beta1_3, EM_B1_3, ~] = EM_algorithmSingle(sy3_1, n);
        [EM_beta2_3, EM_B2_3, ~] = EM_algorithmSingle(sy3_2, n);
        [EM_beta3_3, EM_B3_3, ~] = EM_algorithmSingle(sy3_3, n);
        [EM_beta4_3, EM_B4_3, ~] = EM_algorithmSingle(sy3_4, n);

        sx4 = GenerateSamples(alpha4, A4, Tx4, num_samples);
        sy4_1 = GenerateSamples(beta4,   B4,   Ty4,   num_samples);
        sy4_2 = GenerateSamples(beta4_2, B4_2, Ty4_2, num_samples);
        sy4_3 = GenerateSamples(beta4_3, B4_3, Ty4_3, num_samples);
        sy4_4 = GenerateSamples(beta4_4, B4_4, Ty4_4, num_samples);

        [EM_alpha_4, EM_A_4, EM_tX_4] = EM_algorithmSingle(sx4, m);
        [EM_beta1_4, EM_B1_4, ~] = EM_algorithmSingle(sy4_1, n);
        [EM_beta2_4, EM_B2_4, ~] = EM_algorithmSingle(sy4_2, n);
        [EM_beta3_4, EM_B3_4, ~] = EM_algorithmSingle(sy4_3, n);
        [EM_beta4_4, EM_B4_4, ~] = EM_algorithmSingle(sy4_4, n);

        z_hat1_1 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta1_1, EM_B1_1, m, n);
        z_hat1_2 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta2_1, EM_B2_1, m, n);
        z_hat1_3 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta3_1, EM_B3_1, m, n);
        z_hat1_4 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta4_1, EM_B4_1, m, n);
        z_hat1 = 1 - (z_hat1_1 * z_hat1_2 * z_hat1_3 * z_hat1_4);

        z_hat2_1 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta1_2, EM_B1_2, m, n);
        z_hat2_2 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta2_2, EM_B2_2, m, n);
        z_hat2_3 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta3_2, EM_B3_2, m, n);
        z_hat2_4 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta4_2, EM_B4_2, m, n);
        z_hat2 = 1 - (z_hat2_1 * z_hat2_2 * z_hat2_3 * z_hat2_4);

        z_hat3_1 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta1_3, EM_B1_3, m, n);
        z_hat3_2 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta2_3, EM_B2_3, m, n);
        z_hat3_3 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta3_3, EM_B3_3, m, n);
        z_hat3_4 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta4_3, EM_B4_3, m, n);
        z_hat3 = 1 - (z_hat3_1 * z_hat3_2 * z_hat3_3 * z_hat3_4);

        z_hat4_1 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta1_4, EM_B1_4, m, n);
        z_hat4_2 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta2_4, EM_B2_4, m, n);
        z_hat4_3 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta3_4, EM_B3_4, m, n);
        z_hat4_4 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta4_4, EM_B4_4, m, n);
        z_hat4 = 1 - (z_hat4_1 * z_hat4_2 * z_hat4_3 * z_hat4_4);

        Rs = 0;                 
        r_local = zeros(4, 1);
        for iter = 1:max_iters
            r_local(1) = z_hat1;
            r_local(2) = (1 - z_hat1) * z_hat2;
            r_local(3) = (1 - z_hat1) * (1 - z_hat2) * z_hat3;
            r_local(4) = (1 - z_hat1) * (1 - z_hat2) * (1 - z_hat3) * z_hat4;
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

        % --- IMPORTANT: fixed data per experiment ---
        sx1 = GenerateSamples(alpha1, A1, Tx1, num_samples);
        sy1_1 = GenerateSamples(beta1,   B1,   Ty1,   num_samples);
        sy1_2 = GenerateSamples(beta1_2, B1_2, Ty1_2, num_samples);
        sy1_3 = GenerateSamples(beta1_3, B1_3, Ty1_3, num_samples);
        sy1_4 = GenerateSamples(beta1_4, B1_4, Ty1_4, num_samples);

        [EM_alpha_1, EM_A_1, EM_tX_1] = EM_algorithmSingle(sx1, m);
        [EM_beta1_1, EM_B1_1, ~] = EM_algorithmSingle(sy1_1, n);
        [EM_beta2_1, EM_B2_1, ~] = EM_algorithmSingle(sy1_2, n);
        [EM_beta3_1, EM_B3_1, ~] = EM_algorithmSingle(sy1_3, n);
        [EM_beta4_1, EM_B4_1, ~] = EM_algorithmSingle(sy1_4, n);

        sx2 = GenerateSamples(alpha2, A2, Tx2, num_samples);
        sy2_1 = GenerateSamples(beta2,   B2,   Ty2,   num_samples);
        sy2_2 = GenerateSamples(beta2_2, B2_2, Ty2_2, num_samples);
        sy2_3 = GenerateSamples(beta2_3, B2_3, Ty2_3, num_samples);
        sy2_4 = GenerateSamples(beta2_4, B2_4, Ty2_4, num_samples);

        [EM_alpha_2, EM_A_2, EM_tX_2] = EM_algorithmSingle(sx2, m);
        [EM_beta1_2, EM_B1_2, ~] = EM_algorithmSingle(sy2_1, n);
        [EM_beta2_2, EM_B2_2, ~] = EM_algorithmSingle(sy2_2, n);
        [EM_beta3_2, EM_B3_2, ~] = EM_algorithmSingle(sy2_3, n);
        [EM_beta4_2, EM_B4_2, ~] = EM_algorithmSingle(sy2_4, n);

        sx3 = GenerateSamples(alpha3, A3, Tx3, num_samples);
        sy3_1 = GenerateSamples(beta3,   B3,   Ty3,   num_samples);
        sy3_2 = GenerateSamples(beta3_2, B3_2, Ty3_2, num_samples);
        sy3_3 = GenerateSamples(beta3_3, B3_3, Ty3_3, num_samples);
        sy3_4 = GenerateSamples(beta3_4, B3_4, Ty3_4, num_samples);

        [EM_alpha_3, EM_A_3, EM_tX_3] = EM_algorithmSingle(sx3, m);
        [EM_beta1_3, EM_B1_3, ~] = EM_algorithmSingle(sy3_1, n);
        [EM_beta2_3, EM_B2_3, ~] = EM_algorithmSingle(sy3_2, n);
        [EM_beta3_3, EM_B3_3, ~] = EM_algorithmSingle(sy3_3, n);
        [EM_beta4_3, EM_B4_3, ~] = EM_algorithmSingle(sy3_4, n);

        sx4 = GenerateSamples(alpha4, A4, Tx4, num_samples);
        sy4_1 = GenerateSamples(beta4,   B4,   Ty4,   num_samples);
        sy4_2 = GenerateSamples(beta4_2, B4_2, Ty4_2, num_samples);
        sy4_3 = GenerateSamples(beta4_3, B4_3, Ty4_3, num_samples);
        sy4_4 = GenerateSamples(beta4_4, B4_4, Ty4_4, num_samples);

        [EM_alpha_4, EM_A_4, EM_tX_4] = EM_algorithmSingle(sx4, m);
        [EM_beta1_4, EM_B1_4, ~] = EM_algorithmSingle(sy4_1, n);
        [EM_beta2_4, EM_B2_4, ~] = EM_algorithmSingle(sy4_2, n);
        [EM_beta3_4, EM_B3_4, ~] = EM_algorithmSingle(sy4_3, n);
        [EM_beta4_4, EM_B4_4, ~] = EM_algorithmSingle(sy4_4, n);

        z_hat1_1 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta1_1, EM_B1_1, m, n);
        z_hat1_2 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta2_1, EM_B2_1, m, n);
        z_hat1_3 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta3_1, EM_B3_1, m, n);
        z_hat1_4 = Scrm(EM_alpha_1, EM_A_1, EM_tX_1, EM_beta4_1, EM_B4_1, m, n);
        z_hat1 = 1 - (z_hat1_1 * z_hat1_2 * z_hat1_3 * z_hat1_4);

        z_hat2_1 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta1_2, EM_B1_2, m, n);
        z_hat2_2 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta2_2, EM_B2_2, m, n);
        z_hat2_3 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta3_2, EM_B3_2, m, n);
        z_hat2_4 = Scrm(EM_alpha_2, EM_A_2, EM_tX_2, EM_beta4_2, EM_B4_2, m, n);
        z_hat2 = 1 - (z_hat2_1 * z_hat2_2 * z_hat2_3 * z_hat2_4);

        z_hat3_1 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta1_3, EM_B1_3, m, n);
        z_hat3_2 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta2_3, EM_B2_3, m, n);
        z_hat3_3 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta3_3, EM_B3_3, m, n);
        z_hat3_4 = Scrm(EM_alpha_3, EM_A_3, EM_tX_3, EM_beta4_3, EM_B4_3, m, n);
        z_hat3 = 1 - (z_hat3_1 * z_hat3_2 * z_hat3_3 * z_hat3_4);

        z_hat4_1 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta1_4, EM_B1_4, m, n);
        z_hat4_2 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta2_4, EM_B2_4, m, n);
        z_hat4_3 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta3_4, EM_B3_4, m, n);
        z_hat4_4 = Scrm(EM_alpha_4, EM_A_4, EM_tX_4, EM_beta4_4, EM_B4_4, m, n);
        z_hat4 = 1 - (z_hat4_1 * z_hat4_2 * z_hat4_3 * z_hat4_4);

        Rs = 0;
        r_local = zeros(4, 1);
        for iter = 1:max_iters
            r_local(1) = z_hat1;
            r_local(2) = (1 - z_hat1) * z_hat2;
            r_local(3) = (1 - z_hat1) * (1 - z_hat2) * z_hat3;
            r_local(4) = (1 - z_hat1) * (1 - z_hat2) * (1 - z_hat3) * z_hat4;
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

fprintf('\n=== alpha41 | num_samples = %d ===\n', num_samples);
fprintf('Experiments: %d\n', num_experiments);
fprintf('True value: %.6f\n', true_value);
fprintf('Estimate mean: %.6f\n', estimate_mean);
if BOOTSTRAP_CI_ENABLED
    fprintf('Bootstrap 95%% CI for estimate_mean: [%.6f, %.6f] (B=%d)\n', estimate_mean_ci_low, estimate_mean_ci_high, BOOTSTRAP_B);
end
fprintf('Signed bias (mean error): %.6f\n', signed_bias);
fprintf('Abs bias |mean error|: %.6f\n', abs_bias);
fprintf('MAE (mean abs error): %.6f\n', mae);
fprintf('RMSE: %.6f\n', rmse);
fprintf('Std of estimates: %.6f\n', std_Rs);
fprintf('StdErr of mean estimate: %.6f\n', stderr_mean);
fprintf('Avg iterations to converge: %.6f\n', dd_mean);
fprintf('Avg runtime per experiment (s): %.6f\n', sj_mean);

Results = table(num_samples, estimate_mean, estimate_mean_ci_low, estimate_mean_ci_high, signed_bias, abs_bias, mae, rmse, std_Rs, stderr_mean, dd_mean, sj_mean, ...
    'VariableNames', {'num_samples','estimate_mean','estimate_mean_ci_low','estimate_mean_ci_high','signed_bias','abs_bias','mae','rmse','std_Rs','stderr_mean','dd_mean','sj_mean'});
disp(' ');
disp('Results:');
Results_disp = table( ...
    num_samples, ...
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

