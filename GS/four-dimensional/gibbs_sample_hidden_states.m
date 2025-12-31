function [hidden_states, T, Nij, Ni] = gibbs_sample_hidden_states(A, alpha, t, samples, num_states)
    
    
    num_samples = length(samples);
    
    
    hidden_states = cell(1, num_samples);
    T = zeros(1, num_states);
    Nij = zeros(num_states, num_states);
    Ni = zeros(1, num_states);
    
    
    for k = 1:num_samples
       
        obs_path = samples{k};
        if isempty(obs_path)
            continue; 
        end
        
        path_length = length(obs_path);
        
        
        hidden_state_seq = obs_path;
        
       
        initial_state = hidden_state_seq(1);
        if initial_state >= 1 && initial_state <= num_states
            T(initial_state) = T(initial_state) + 1;
        end
        
        
        for i = 1:path_length-1
            from = hidden_state_seq(i);
            to = hidden_state_seq(i+1);
            if from >= 1 && from <= num_states && to >= 1 && to <= num_states
                Nij(from, to) = Nij(from, to) + 1;
            end
        end
        
      
        final_state = hidden_state_seq(end);
        if final_state >= 1 && final_state <= num_states
            Ni(final_state) = Ni(final_state) + 1;
        end
    end
end