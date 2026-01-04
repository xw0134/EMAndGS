function generate_posterior_diagnostics(results)
    for i = 1:length(results)
        M = results(i).sample_size;
        
       
        all_chains_Rs = results(i).all_chains_Rs;
        burn_in = results(i).convergence_results_1.burn_in;
        
        
        merged_samples = all_chains_Rs(:, burn_in+1:end);
        merged_samples_vector = merged_samples(:);
        
  
        posterior_mean = mean(merged_samples_vector);
        posterior_median = median(merged_samples_vector);
        posterior_std = std(merged_samples_vector);
        skewness_val = safe_skewness(merged_samples_vector);
        kurtosis_val = safe_kurtosis(merged_samples_vector);
        
       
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
        else
            
            [xi, f] = simple_kde(merged_samples_vector, 200);
            plot(xi, f, 'r-', 'LineWidth', 2.5, 'DisplayName', 'Kernel Density Estimate (fallback)');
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
        
        
        stats_text = sprintf(['Statistics:\n' ...
                              'Mean = %.6f\n' ...
                              'Median = %.6f\n' ...
                              'Std Dev = %.6f\n' ...
                              'Skewness = %.4f\n' ...
                              'Kurtosis = %.4f'], ...
                              posterior_mean, posterior_median, posterior_std, ...
                              skewness_val, kurtosis_val);
        
        
        xlims = xlim;
        ylims = ylim;
        text(xlims(1) + 0.02*(xlims(2)-xlims(1)), ylims(2)*0.95, stats_text, ...
             'FontSize', 9, 'BackgroundColor', 'white', 'EdgeColor', 'black', ...
             'VerticalAlignment', 'top', 'FontName', 'Courier');
        
        
        subplot(1, 2, 2);
        

        if exist('qqplot', 'file') == 2
            qqplot(merged_samples_vector);
        else
            qqplot_fallback(merged_samples_vector);
        end
        
       
        h_qq = gca;
      
        for c = 1:numel(h_qq.Children)
            if isprop(h_qq.Children(c), 'LineWidth')
                h_qq.Children(c).LineWidth = 2;
            end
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

function s = safe_skewness(x)

x = x(:);
n = numel(x);
if n < 3
    s = NaN;
    return;
end
x0 = x - mean(x);
m2 = mean(x0.^2);
m3 = mean(x0.^3);
if m2 == 0
    s = 0;
else
    s = m3 / (m2^(3/2));
end
end

function k = safe_kurtosis(x)

x = x(:);
n = numel(x);
if n < 4
    k = NaN;
    return;
end
x0 = x - mean(x);
m2 = mean(x0.^2);
m4 = mean(x0.^4);
if m2 == 0
    k = 3;
else
    k = m4 / (m2^2);
end
end

function [grid_x, f] = simple_kde(x, num_points)

x = x(:);
x = x(isfinite(x));
if nargin < 2 || isempty(num_points)
    num_points = 200;
end
if isempty(x)
    grid_x = linspace(0, 1, num_points);
    f = zeros(size(grid_x));
    return;
end

n = numel(x);
sx = std(x);
iqr_x = quantile_local(x, 0.75) - quantile_local(x, 0.25);
sigma = min(sx, iqr_x/1.349);
if sigma <= 0
    sigma = max(sx, eps);
end
h = 0.9 * sigma * n^(-1/5);
h = max(h, 1e-6);

pad = 3*h;
grid_x = linspace(min(x)-pad, max(x)+pad, num_points);
u = (grid_x(:)' - x) / h; 
f = mean(exp(-0.5*u.^2), 1) / (h*sqrt(2*pi));
f = f(:)';
end

function qqplot_fallback(x)

x = x(:);
x = x(isfinite(x));
x = sort(x);
n = numel(x);
if n < 2
    plot(0, 0, 'o');
    title('Q-Q Plot (fallback)');
    return;
end

p = ((1:n)' - 0.5) / n;
z = norminv_local(p);

plot(z, x, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.3, 0.6, 0.9], 'MarkerEdgeColor', 'none');
hold on;

q1x = x(max(1, round(0.25*n)));
q3x = x(max(1, round(0.75*n)));
q1z = norminv_local(0.25);
q3z = norminv_local(0.75);
slope = (q3x - q1x) / (q3z - q1z);
intercept = q1x - slope*q1z;
zz = [min(z) max(z)];
plot(zz, intercept + slope*zz, 'r-', 'LineWidth', 2);
hold off;
end

function q = norminv_local(p)

p = min(max(p, eps), 1-eps);
q = sqrt(2) * erfinv(2*p - 1);
end

function q = quantile_local(x, p)

x = sort(x(:));
n = numel(x);
if n == 0
    q = NaN;
    return;
end
pos = 1 + (n-1)*p;
lo = floor(pos);
hi = ceil(pos);
if lo == hi
    q = x(lo);
else
    w = pos - lo;
    q = (1-w)*x(lo) + w*x(hi);
end
end
