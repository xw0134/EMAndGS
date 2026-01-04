function [T, Nij, Ni] = simulate_markov_chain_from_samples(A, alpha, t, samples)
    
    
    num_states = size(A, 1); 
    
    
    [~, T, Nij, Ni] = gibbs_sample_hidden_states(A, alpha, t, samples, num_states);
end


function [T, Nij, Ni] = simulate_markov_chain_from_samples_CPU(A, alpha, t, samples, num_states)
   
    [~, T, Nij, Ni] = gibbs_sample_hidden_states(A, alpha, t, samples, num_states);
end
