function [alpha, A, t_X] = EM_algorithmSingle(samples, m, alpha_init, A_init, t_X_init)
if nargin < 2
    error('EM_algorithmSingle:NotEnoughInputs', 'Expected at least: (samples, m).');
end

if nargin < 3 || isempty(alpha_init) || isempty(A_init) || isempty(t_X_init)
    
    [alpha, A, t_X] = initDistValFunction(m);
else

    alpha = alpha_init;
    A = A_init;
    t_X = t_X_init;
end

    m = size(A, 1);

   
    e = eye(m);

      
        E_T = zeros(m, 1);
        E_N_ij = zeros(m, m);
        E_N_i = zeros(m, 1);

        for k = 1:length(samples)
            x_k = samples(k);
            for i = 1:m
                e_i = e(:, i);
              
                E_T(i) = E_T(i) + (e_i' * (A^(x_k-1) * t_X) * alpha(i)) / (alpha * (A^(x_k-1) * t_X));

               
                for j = 1:m
                    e_j = e(:, j);
                  
                    for t = 1:(x_k - 2)
                        E_N_ij(i, j) = E_N_ij(i, j) + ...
                            sum((e_j' * (A^(x_k-(t+1)-1) * t_X) * alpha * (A^t * e_i) * A(i, j)) / ...
                            (alpha * (A^(x_k-1) * t_X)));
                    end
                end

               
                E_N_i(i) = E_N_i(i) + (alpha * (A^(x_k-1) * e_i) * t_X(i)) / (alpha * (A^(x_k-1) * t_X));
            end
        end

       
        t_hat = zeros(m, 1);
        a_hat = zeros(m, m);
        alpha_hat = zeros(1,m);

        for i = 1:m
          
            t_hat(i) = E_N_i(i) / (E_N_i(i) + sum(E_N_ij(i, :)));

            for j = 1:m
               
                a_hat(i, j) = E_N_ij(i, j) / (E_N_i(i) + sum(E_N_ij(i, :)));
            end

           
            alpha_hat(i) = E_T(i) / length(samples);
        end

        
        t_X = t_hat;
        A = a_hat;
        alpha = alpha_hat;
  
end