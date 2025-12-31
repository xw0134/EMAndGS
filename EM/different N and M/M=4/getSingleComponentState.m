

function [EM_alpha, EM_A, EM_tX,EM_beta1, EM_B1, EM_tY1,EM_beta2, EM_B2, EM_tY2,EM_beta3, EM_B3, EM_tY3,EM_beta4, EM_B4, EM_tY4,alpha,A,tx,beta1,B1,ty1,beta2,B2,ty2,beta3,B3,ty3,beta4,B4,ty4]=getSingleComponentState(m,n,num_samples,alpha,A,tx,beta1,B1,ty1,beta2,B2,ty2,beta3,B3,ty3,beta4,B4,ty4)

     if ~exist('alpha', 'var') || isempty(alpha)
        [alpha,A,tx]  =initDistValFunction(m);
        
          [beta1,B1,ty1]  =initDistValFunction(m);
          [beta2,B2,ty2]  =initDistValFunction(m);
          [beta3,B3,ty3]  =initDistValFunction(m);
          [beta4,B4,ty4]  =initDistValFunction(m);
    end


    
    

 
    sx =GenerateSamples(alpha,A,tx,num_samples);
   
    sy1 =GenerateSamples(beta1,B1,ty1,num_samples);
    sy2 =GenerateSamples(beta2,B2,ty2,num_samples);
    sy3 =GenerateSamples(beta3,B3,ty3,num_samples);
       sy4 =GenerateSamples(beta4,B4,ty4,num_samples);
    
    [EM_alpha, EM_A, EM_tX] = EM_algorithmSingle(sx,m);
    
    [EM_beta1, EM_B1, EM_tY1] = EM_algorithmSingle(sy1,n);
    
    [EM_beta2, EM_B2, EM_tY2] = EM_algorithmSingle(sy2,n);
  
    [EM_beta3, EM_B3, EM_tY3] = EM_algorithmSingle(sy3,n);
 [EM_beta4, EM_B4, EM_tY4] = EM_algorithmSingle(sy4,n);

end