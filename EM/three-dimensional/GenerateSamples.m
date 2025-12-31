

function [samples] = GenerateSamples(alpha, A, tx,num_samples)
   samples = zeros(1, num_samples);
    
    
    for i = 1:num_samples
        
        state = randsample(1:length(alpha), 1, true, alpha);
        steps = 0;

      
        while true
            steps = steps + 1;
            if rand() < tx(state)
                break;
            else
               state = randsample(1:size(A, 2), 1, true, A(state, :));
            end
        end

        
        samples(i) = steps;
    end
end
