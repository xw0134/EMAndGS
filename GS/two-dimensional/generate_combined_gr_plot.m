function generate_combined_gr_plot(subsystem_results, all_chains_Rs, max_iterations, varargin)

    plot_subsystems = false;
    if ~isempty(varargin)
        plot_subsystems = logical(varargin{1});
    end
    
    figure('Name', 'Combined  Gelman-Rubin Convergence Plot', 'Position', [100, 100, 1200, 800]);
    
   
    burn_in = subsystem_results{1}.burn_in;
    post_len = max_iterations - burn_in;
    if post_len < 2
        warning('Post burn-in length is < 2; GR curve is not definable.');
        post_len = max(0, post_len);
    end

    gr_subsystem1 = NaN(1, post_len);
    gr_subsystem2 = NaN(1, post_len);
    gr_subsystem3 = NaN(1, post_len);
    gr_total      = NaN(1, post_len);
    
    
    min_window = 2; 
    for w = min_window:post_len
        idx_end = burn_in + w;
        if plot_subsystems && numel(subsystem_results) >= 3
            gr_subsystem1(w) = gelman_rubin(subsystem_results{1}.chains_R_Z(:, burn_in+1:idx_end));
            gr_subsystem2(w) = gelman_rubin(subsystem_results{2}.chains_R_Z(:, burn_in+1:idx_end));
            gr_subsystem3(w) = gelman_rubin(subsystem_results{3}.chains_R_Z(:, burn_in+1:idx_end));
        end
        gr_total(w)      = gelman_rubin(all_chains_Rs(:, burn_in+1:idx_end));
    end
    

    hold on;
    x = 1:post_len;
    if plot_subsystems && numel(subsystem_results) >= 3
        plot(x, gr_subsystem1, 'LineWidth', 2, 'Color', '#3498db', 'DisplayName', 'Subsystem 1 ');
        plot(x, gr_subsystem2, 'LineWidth', 2, 'Color', '#2ecc71', 'DisplayName', 'Subsystem 2 ');
        plot(x, gr_subsystem3, 'LineWidth', 2, 'Color', '#9b59b6', 'DisplayName', 'Subsystem 3 ');
    end
    plot(x, gr_total,      'LineWidth', 2, 'Color', '#e74c3c', 'DisplayName', 'Total System ');
    
   
    yline(1.1, 'r--', 'Convergence Threshold (1.1)', 'LineWidth', 1.5,'DisplayName', 'Convergence Threshold');
    
    
    xlabel('Iterations after Burn-in', 'FontSize', 12);
    ylabel('Gelman-Rubin (R-hat)', 'FontSize', 12);
    title(sprintf('Combined Gelman-Rubin Convergence (post burn-in, burn-in=%d)', burn_in), 'FontSize', 14);
    

    legend('Location', 'best', 'FontSize', 10);
    grid on;
    
    set(gcf, 'PaperPositionMode', 'auto');
    print(gcf, 'Combined_GR_Convergence.eps', '-depsc2', '-r300');
    
    
    disp('Combined GR convergence plot generated and saved as Combined_GR_Convergence.eps');
end