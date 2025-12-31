function samples = GenerateSamples(alpha, A, tx, num_samples, seed)


    if nargin > 4 && ~isempty(seed)
        rng(seed, 'twister');
    end

    has_seed = (nargin > 4 && ~isempty(seed));
    samples = cell(1, num_samples);

    for i = 1:num_samples
       
        if has_seed
            rng(seed + i, 'twister');
        end

        current_state = randsample(1:length(alpha), 1, true, alpha);
        path = current_state;

        while true
            if rand() < tx(current_state)
                break;
            end
            current_state = randsample(1:size(A, 2), 1, true, A(current_state, :));
            path(end+1) = current_state; 
        end

        samples{i} = path;
    end
end


