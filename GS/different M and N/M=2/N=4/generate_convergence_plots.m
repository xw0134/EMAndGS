function generate_convergence_plots(results)


for i = 1:length(results)
    sample_size = results(i).sample_size;
    burn_in = results(i).convergence_results_1.burn_in;
    
  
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
    
    
    subsystem_idx = 1;
    while true
        field_name = sprintf('convergence_results_%d', subsystem_idx);
        if ~isfield(results(i), field_name) || isempty(results(i).(field_name))
            break;
        end
        
        cr = results(i).(field_name);
        fig = figure('Position', [100, 100, 1000, 800]);
        sgtitle(sprintf('Subsystem %d Convergence Diagnostics for Sample Size = %d', subsystem_idx, sample_size), ...
            'FontSize', 14, 'FontWeight', 'bold');
        
        
        all_chains_R_Z_k = cr.chains_R_Z;
        
        subplot(3, 1, 1);
        trace_plot(all_chains_R_Z_k, burn_in, sprintf('Subsystem %d Trace Plot', subsystem_idx))
        
        subplot(3, 1, 2);
        autocorr_plot(all_chains_R_Z_k, burn_in, sprintf('Subsystem %d Autocorrelation Plot', subsystem_idx))
        
        subplot(3, 1, 3);
        gr_plot(all_chains_R_Z_k, burn_in, sprintf('Subsystem %d Gelman-Rubin Convergence', subsystem_idx))
        
        saveas(fig, sprintf('subsystem_R_Z_%d_convergence_M%d.png', subsystem_idx, sample_size));
        close(fig);
        
        subsystem_idx = subsystem_idx + 1;
    end
    
   
    fig = figure('Position', [100, 100, 1200, 600]);
    sgtitle(sprintf('Combined Diagnostics Comparison for Sample Size = %d', sample_size), 'FontSize', 14, 'FontWeight', 'bold');
    
  
    gr_values = [];
    ess_values = [];
    labels = {};
    
    subsystem_idx = 1;
    while true
        field_name = sprintf('convergence_results_%d', subsystem_idx);
        if ~isfield(results(i), field_name) || isempty(results(i).(field_name))
            break;
        end
        cr = results(i).(field_name);
        gr_values(end+1, 1) = cr.GR_R_Z;
        ess_values(end+1, 1) = cr.ESS_R_Z;
        labels{end+1} = sprintf('R_Z_%d', subsystem_idx);
        subsystem_idx = subsystem_idx + 1;
    end
    
    gr_values(end+1, 1) = results(i).GR_Rs;
    ess_values(end+1, 1) = calculate_ess(all_chains_Rs(:, burn_in+1:end));
    labels{end+1} = 'Rs';
    
    
    subplot(1, 2, 1);
    bar(gr_values);
    hold on;
    yline(1.1, 'r--', 'Convergence Threshold (1.1)', 'LineWidth', 2, 'FontSize', 10);
    set(gca, 'XTickLabel', labels);
    ylabel('Gelman-Rubin R-hat', 'FontSize', 12);
    title('Gelman-Rubin R-hat Comparison', 'FontSize', 12);
    grid on;
    ylim([0.95, max(1.2, max(gr_values)*1.1)]);
    
    
    for j = 1:length(gr_values)
        text(j, gr_values(j), sprintf('%.4f', gr_values(j)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 10);
    end
    
  
    subplot(1, 2, 2);
    bar(ess_values);
    hold on;
    yline(100, 'r--', 'Minimum ESS (100)', 'LineWidth', 2, 'FontSize', 10);
    set(gca, 'XTickLabel', labels);
    ylabel('Effective Sample Size (ESS)', 'FontSize', 12);
    title('Effective Sample Size Comparison', 'FontSize', 12);
    grid on;
    
  
    for j = 1:length(ess_values)
        text(j, ess_values(j), sprintf('%.0f', ess_values(j)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 10);
    end
    
    saveas(fig, sprintf('combined_diagnostics_M%d.png', sample_size));
    close(fig);
    
    fprintf('Convergence diagnostic plots generated:\n');
    fprintf('  - system_reliability_convergence_M%d.png\n', sample_size);
    for k = 1:(length(labels)-1)
        fprintf('  - subsystem_R_Z_%d_convergence_M%d.png\n', k, sample_size);
    end
    fprintf('  - combined_diagnostics_M%d.png\n', sample_size);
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
    
    gr_values = zeros(1, max_iterations - burn_in);
    
    for window_size = 1:(max_iterations - burn_in)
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
