function generate_convergence_plots(results)


for i = 1:length(results)
    sample_size = results(i).sample_size;
    if isfield(results(i), 'burn_in') && ~isempty(results(i).burn_in)
        burn_in = results(i).burn_in;
    else
        
        burn_in = results(i).convergence_results_1.burn_in;
    end
    

    fig = figure('Position', [100, 100, 1000, 800]);
    sgtitle(sprintf('System Reliability Convergence Diagnostics for Sample Size = %d', sample_size), 'FontSize', 14, 'FontWeight', 'bold');
    
    all_chains_Rs = results(i).all_chains_Rs;
    
    subplot(3, 1, 1);
    trace_plot(all_chains_Rs, burn_in, 'System Reliability Trace Plot')
    
    subplot(3, 1, 2);
    autocorr_plot(all_chains_Rs, burn_in, 'System Reliability Autocorrelation Plot')
    
    subplot(3, 1, 3);
    gr_plot(all_chains_Rs, burn_in, 'System Reliability Gelman-Rubin Convergence')
    
    saveas(fig, sprintf('system_reliability_convergence_M%d.png', sample_size));
    close(fig);

    fprintf('Convergence diagnostic plot saved: system_reliability_convergence_M%d.png\n', sample_size);
end
end

function trace_plot(chains, burn_in, title_str)
    num_chains = size(chains, 1);
    max_iterations = size(chains, 2);
    
    for chain = 1:num_chains
        plot(1:max_iterations, chains(chain, :), 'LineWidth', 0.5);
        hold on;
    end
    
    xline(burn_in, 'r--', 'Burn-in', 'LineWidth', 1);
    
    title(title_str, 'FontSize', 10);
    xlabel('Iteration');
    ylabel('Value');
    legend(arrayfun(@(c) sprintf('Chain %d', c), 1:num_chains, 'UniformOutput', false), 'Location', 'best');
    grid on;
    hold off;
end

function autocorr_plot(chains, burn_in, title_str)
    num_chains = size(chains, 1);
    
    for chain = 1:num_chains
        chain_data = chains(chain, burn_in+1:end);
        [acf, lags] = compute_autocorr(chain_data, 50); % up to lag 50
        plot(lags, acf, 'LineWidth', 0.5);
        hold on;
    end
    
    title(title_str, 'FontSize', 10);
    xlabel('Lag');
    ylabel('Autocorrelation');
    legend(arrayfun(@(c) sprintf('Chain %d', c), 1:num_chains, 'UniformOutput', false), 'Location', 'best');
    grid on;
    hold off;
end

function gr_plot(chains, burn_in, title_str)
    max_iterations = size(chains, 2);
    
    post_len = max_iterations - burn_in;
    gr_values = NaN(1, post_len);
    min_window = 10; 
    
    for window_size = min_window:post_len
        current_data = chains(:, burn_in+1:burn_in+window_size);
        gr_values(window_size) = gelman_rubin(current_data);
    end
    
    plot(1:length(gr_values), gr_values, 'LineWidth', 1);
    yline(1.1, 'r--', 'R-hat = 1.1', 'LineWidth', 1);
    
    title(title_str, 'FontSize', 12);
    xlabel('Iterations after Burn-in');
    ylabel('Gelman-Rubin R-hat');
    grid on;
    ylim([0.95, 1.5]);
end

function [acf_vals, lags] = compute_autocorr(series, max_lag)

series = series(:);
series = series - mean(series);
n = numel(series);
lags = 0:max_lag;
acf_vals = zeros(1, max_lag+1);

denom = sum(series.^2);
if denom == 0
    return;
end

acf_vals(1) = 1;
for lag = 1:max_lag
    acf_vals(lag+1) = (series(1:n-lag)' * series(1+lag:n)) / denom;
end
end
