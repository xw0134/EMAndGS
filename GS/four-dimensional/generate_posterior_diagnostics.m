function generate_posterior_diagnostics(results)

    for i = 1:length(results)
        M = results(i).sample_size;
        
        
        all_chains_Rs = results(i).all_chains_Rs;
        burn_in = results(i).convergence_results_1.burn_in;
        
      
        merged_samples = all_chains_Rs(:, burn_in+1:end);
        merged_samples_vector = merged_samples(:);
        merged_samples_vector = merged_samples_vector(isfinite(merged_samples_vector));
        if isempty(merged_samples_vector)
            warning('No finite posterior samples available after burn-in for M=%d. Skipping posterior diagnostics.', M);
            continue;
        end
        
        
        posterior_mean = mean(merged_samples_vector);
        posterior_median = median(merged_samples_vector);
        posterior_std = std(merged_samples_vector);
        if exist('skewness', 'file') == 2
            skewness_val = skewness(merged_samples_vector);
        else
            skewness_val = NaN;
        end
        if exist('kurtosis', 'file') == 2
            kurtosis_val = kurtosis(merged_samples_vector);
        else
            kurtosis_val = NaN;
        end
        
        
        if isfield(results(i), 'true_Rs') && ~isempty(results(i).true_Rs)
            true_Rs = results(i).true_Rs;
        else
            true_Rs = 0.999004; 
        end
        Rs_hat = results(i).Rs_hat;
        ci_95 = results(i).ci_95_Rs;
        
       
        fig = figure('Position', [100, 100, 1400, 600]);
        set(fig, 'Color', 'white');
        
       
        subplot(1, 2, 1);
        
        h = histogram(merged_samples_vector,50,'Normalization','pdf','DisplayName','Merged Samples Vector');

        h.FaceColor = [0.3, 0.6, 0.9];
        h.EdgeColor = 'white';
        h.FaceAlpha = 0.7;
        
        hold on;
        
        
        if exist('ksdensity', 'file') == 2
            [f, xi] = ksdensity(merged_samples_vector);
            plot(xi, f, 'r-', 'LineWidth', 2.5, 'DisplayName', 'Kernel Density Estimate');
        end
        
        
        yl = ylim;
        plot([true_Rs, true_Rs], yl, 'g--', 'LineWidth', 2.5, 'DisplayName', sprintf('True Value (%.6f)', true_Rs));
  
        plot([posterior_mean, posterior_mean], yl, 'm--', 'LineWidth', 2.5, 'DisplayName', sprintf('Posterior Mean (%.6f)', posterior_mean));
        plot([posterior_median, posterior_median], yl, 'c--', 'LineWidth', 2, 'DisplayName', sprintf('Posterior Median (%.6f)', posterior_median));
        
        
        x_fill = [ci_95(1), ci_95(2), ci_95(2), ci_95(1)];
        y_fill = [0, 0, yl(2), yl(2)];
        fill(x_fill, y_fill, 'yellow', 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', '95% CI');
        
        hold off;
        
        
        xlabel('System Reliability ', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Probability Density', 'FontSize', 12, 'FontWeight', 'bold');
        title(sprintf('Posterior Distribution Histogram (M=%d)', M), 'FontSize', 14, 'FontWeight', 'bold');
        legend('Location', 'best', 'FontSize', 9);
        grid on;
        set(gca, 'FontSize', 10);
        
        
        if isfinite(skewness_val) && isfinite(kurtosis_val)
            stats_text = sprintf(['Statistics:\n' ...
                                  'Mean = %.6f\n' ...
                                  'Median = %.6f\n' ...
                                  'Std Dev = %.6f\n' ...
                                  'Skewness = %.4f\n' ...
                                  'Kurtosis = %.4f'], ...
                                  posterior_mean, posterior_median, posterior_std, ...
                                  skewness_val, kurtosis_val);
        else
            stats_text = sprintf(['Statistics:\n' ...
                                  'Mean = %.6f\n' ...
                                  'Median = %.6f\n' ...
                                  'Std Dev = %.6f\n' ...
                                  '(Skewness/Kurtosis unavailable: toolbox missing)'], ...
                                  posterior_mean, posterior_median, posterior_std);
        end
        
        
        xlims = xlim;
        ylims = ylim;
        text(xlims(1) + 0.02*(xlims(2)-xlims(1)), ylims(2)*0.95, stats_text, ...
             'FontSize', 9, 'BackgroundColor', 'white', 'EdgeColor', 'black', ...
             'VerticalAlignment', 'top', 'FontName', 'Courier');
        
        
        subplot(1, 2, 2);
        
        
        if exist('qqplot', 'file') == 2
            qqplot(merged_samples_vector);
        else
            x = sort(merged_samples_vector(:));
            n = numel(x);
            p = ((1:n)' - 0.5) / n;
           
            z = sqrt(2) * erfinv(2*p - 1);
            plot(z, x, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.3, 0.6, 0.9], 'MarkerEdgeColor', 'none');
            hold on;
            
            qx = quantile(x, [0.25, 0.75]);
            qz = sqrt(2) * erfinv(2*[0.25; 0.75] - 1);
            slope = (qx(2) - qx(1)) / (qz(2) - qz(1));
            intercept = qx(1) - slope*qz(1);
            zline = [min(z), max(z)];
            plot(zline, intercept + slope*zline, 'r-', 'LineWidth', 2);
            hold off;
        end
        
       
        h_qq = gca;
        if numel(h_qq.Children) >= 2
            h_qq.Children(1).MarkerSize = 4;  % Reference line
            h_qq.Children(1).LineWidth = 2;
            h_qq.Children(1).Color = 'r';
            h_qq.Children(2).Marker = 'o';     % Data points
            h_qq.Children(2).MarkerSize = 3;
            h_qq.Children(2).MarkerFaceColor = [0.3, 0.6, 0.9];
            h_qq.Children(2).MarkerEdgeColor = 'none';
        end
        
      
        xlabel('Theoretical Quantiles (Standard Normal)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Sample Quantiles', 'FontSize', 12, 'FontWeight', 'bold');
        title(sprintf('Q-Q Plot (Normality Test, M=%d)', M), 'FontSize', 14, 'FontWeight', 'bold');
        grid on;
        set(gca, 'FontSize', 10);
        
        
        qq_text = sprintf(['Q-Q Plot Explanation:\n' ...
                          'If points are close to the red line,\n' ...
                          'the data is approximately normal.\n' ...
                          'Deviation indicates non-normality.']);
        xlims = xlim;
        ylims = ylim;
        text(xlims(1) + 0.05*(xlims(2)-xlims(1)), ylims(2)*0.95, qq_text, ...
             'FontSize', 9, 'BackgroundColor', 'white', 'EdgeColor', 'black', ...
             'VerticalAlignment', 'top');
        
        
        sgtitle(sprintf('System Reliability Posterior Distribution Diagnostics (Sample Size M=%d)', M), ...
                'FontSize', 16, 'FontWeight', 'bold');
        
        
        filename = sprintf('posterior_distribution_diagnostics_M%d.png', M);
        saveas(fig, filename);
        
        
        fprintf('  Saved posterior distribution diagnostic plot: %s\n', filename);
        
        
        close(fig);
    end
end
