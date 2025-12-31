function samples = GenerateSamplesParallel(alpha, A, tx, num_samples, seed)
  
    
    if nargin > 4 && ~isempty(seed)
        rng(seed, 'twister');
    end

    
    if num_samples < 100
        samples = GenerateSamplesCPU(alpha, A, tx, num_samples, seed);
        return;
    end

    
    
    samples = cell(1, num_samples); 

    
    has_seed = (nargin > 4 && ~isempty(seed));
    
  
    for i = 1:num_samples
        if has_seed
            rng(seed + i, 'twister');
        end
        
        path = [];
        current_state = randsample(1:length(alpha), 1, true, alpha);
        path = [path, current_state];

        while true
            if rand() < tx(current_state)
                break;
            else
                current_state = randsample(1:size(A, 2), 1, true, A(current_state, :));
                path = [path, current_state];
            end
        end

        samples{i} = path;
    end
end


function samples = GenerateSamplesCPU(alpha, A, tx, num_samples, seed)
    samples = cell(1, num_samples);
    has_seed = (nargin > 4 && ~isempty(seed));

    for i = 1:num_samples
        
        if has_seed
            rng(seed + i, 'twister');
        end

        path = [];
        current_state = randsample(1:length(alpha), 1, true, alpha);
        path = [path, current_state];

        while true
            if rand() < tx(current_state)
                break;
            else
                current_state = randsample(1:size(A, 2), 1, true, A(current_state, :));
                path = [path, current_state];
            end
        end

        samples{i} = path;
    end
end