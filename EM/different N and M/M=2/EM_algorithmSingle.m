function [alpha, A, t_X] = EM_algorithmSingle(samples, m, alpha0, A0, tX0)


  if nargin >= 5
      alpha = alpha0;
      A = A0;
      t_X = tX0;
  else
      [alpha, A, t_X] = initDistValFunction(m);
  end

  m_states = size(A, 1);
  e = eye(m_states);

  E_T = zeros(m_states, 1);
  E_N_ij = zeros(m_states, m_states);
  E_N_i = zeros(m_states, 1);

  for k = 1:length(samples)
      x_k = samples(k);
      for i = 1:m_states
          e_i = e(:, i);
          denom = (alpha * (A^(x_k-1) * t_X));
          E_T(i) = E_T(i) + (e_i' * (A^(x_k-1) * t_X) * alpha(i)) / denom;

          for j = 1:m_states
              e_j = e(:, j);
              for t = 1:(x_k - 2)
                  E_N_ij(i, j) = E_N_ij(i, j) + ...
                      sum((e_j' * (A^(x_k-(t+1)-1) * t_X) * alpha * (A^t * e_i) * A(i, j)) / denom);
              end
          end

          E_N_i(i) = E_N_i(i) + (alpha * (A^(x_k-1) * e_i) * t_X(i)) / denom;
      end
  end

  t_hat = zeros(m_states, 1);
  a_hat = zeros(m_states, m_states);
  alpha_hat = zeros(1, m_states);

  for i = 1:m_states
      base = (E_N_i(i) + sum(E_N_ij(i, :)));
      t_hat(i) = E_N_i(i) / base;

      for j = 1:m_states
          a_hat(i, j) = E_N_ij(i, j) / base;
      end

      alpha_hat(i) = E_T(i) / length(samples);
  end

 
  t_X = t_hat;
  A = a_hat;
  alpha = alpha_hat;

end