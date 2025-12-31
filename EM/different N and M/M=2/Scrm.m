
function [R] = Scrm(alpha, A, tX, beta, B, m, n)
      e_prime = ones(m, 1);
      alpha_beta = kron(beta, alpha);
      B_A = kron(B, A);
      e_tX = kron(e_prime, tX);
      R =1-alpha_beta * inv(eye(m*n) - B_A) * e_tX;
     

end