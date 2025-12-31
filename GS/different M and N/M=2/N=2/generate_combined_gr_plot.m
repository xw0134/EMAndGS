function generate_combined_gr_plot(varargin)


if nargin == 2 && isnumeric(varargin{1}) && ismatrix(varargin{1}) && isnumeric(varargin{2}) && isscalar(varargin{2})
    plot_system_only(varargin{1}, varargin{2});
    return;
end

if nargin < 2
    error('generate_combined_gr_plot:InvalidArgs', 'Need (subsystem_results, all_chains_Rs, ...) or (all_chains_Rs, burn_in).');
end

subsystem_results = varargin{1};
all_chains_Rs = varargin{2};
if nargin >= 3 && ~isempty(varargin{3})
    max_iterations = varargin{3};
else
    max_iterations = size(all_chains_Rs, 2);
end

if isempty(subsystem_results) || ~iscell(subsystem_results)
    error('generate_combined_gr_plot:InvalidSubsystemResults', 'subsystem_results must be a non-empty cell array.');
end

num_subsystems = numel(subsystem_results);
burn_in = 0;
if isfield(subsystem_results{1}, 'burn_in') && ~isempty(subsystem_results{1}.burn_in)
    burn_in = subsystem_results{1}.burn_in;
end

n_iters = size(all_chains_Rs, 2);
for k = 1:num_subsystems
    if ~isfield(subsystem_results{k}, 'chains_R_Z')
        error('generate_combined_gr_plot:MissingField', 'subsystem_results{%d} missing chains_R_Z.', k);
    end
    n_iters = min(n_iters, size(subsystem_results{k}.chains_R_Z, 2));
end
n_iters = min(n_iters, max_iterations);

eff_end = n_iters;
eff_end = min(eff_end, effective_end_no_constant_tail(all_chains_Rs(:, 1:n_iters)));
for k = 1:num_subsystems
    eff_end = min(eff_end, effective_end_no_constant_tail(subsystem_results{k}.chains_R_Z(:, 1:n_iters)));
end

if eff_end <= burn_in + 1
    error('generate_combined_gr_plot:InsufficientPostBurnIn', ...
        'eff_end=%d is not enough for burn_in=%d.', eff_end, burn_in);
end

n_post = eff_end - burn_in;
start_window = max(2, min(10, n_post));

gr_subsystems = NaN(num_subsystems, n_post);
gr_total = NaN(1, n_post);
for w = start_window:n_post
    for k = 1:num_subsystems
        gr_subsystems(k, w) = gelman_rubin(subsystem_results{k}.chains_R_Z(:, burn_in+1:burn_in+w));
    end
    gr_total(w) = gelman_rubin(all_chains_Rs(:, burn_in+1:burn_in+w));
end

figure('Name', 'Combined Gelman-Rubin Convergence', 'Position', [100, 100, 1200, 800]);
hold on;
colors = lines(num_subsystems);
for k = 1:num_subsystems
    plot(1:n_post, gr_subsystems(k, :), 'LineWidth', 2, 'Color', colors(k, :), 'DisplayName', sprintf('Subsystem %d', k));
end
plot(1:n_post, gr_total, 'LineWidth', 2, 'Color', [231, 76, 60]./255, 'DisplayName', 'Total System');
yline(1.1, 'r--', 'R-hat = 1.1', 'LineWidth', 1.5, 'DisplayName', 'Threshold');
hold off;
grid on;
xlabel('Iterations after Burn-in');
ylabel('Gelman-Rubin R-hat');
title('Gelman-Rubin Convergence (Post Burn-in)');
legend('Location', 'best');
saveas(gcf, 'Combined_GR_Convergence.png');
end

function plot_system_only(all_chains_Rs, burn_in)
if nargin < 2 || isempty(burn_in); burn_in = 0; end
max_iterations = size(all_chains_Rs, 2);
burn_in = max(0, min(burn_in, max_iterations));
eff_end = effective_end_no_constant_tail(all_chains_Rs(:, 1:max_iterations));
post_len = max(0, eff_end - burn_in);
if post_len < 2
    warning('Not enough post burn-in samples to compute GR curve.');
    return;
end
start_window = max(2, min(10, post_len));
gr_total = NaN(1, post_len);
for w = start_window:post_len
    gr_total(w) = gelman_rubin(all_chains_Rs(:, burn_in+1:burn_in+w));
end
figure('Name', 'System Rs Gelman-Rubin Convergence', 'Position', [100, 100, 1200, 600]);
plot(1:post_len, gr_total, 'LineWidth', 2, 'Color', [231, 76, 60]./255, 'DisplayName', 'System Rs');
hold on; yline(1.1, 'r--', 'R-hat = 1.1', 'LineWidth', 1.5); hold off;
grid on; ylim([0.95, 1.5]);
xlabel('Iterations after Burn-in'); ylabel('Gelman-Rubin R-hat');
title('System Rs: Gelman-Rubin Convergence (Post Burn-in)');
legend('Location', 'best');
saveas(gcf, 'Combined_GR_Convergence.png');
end

function eff_end = effective_end_no_constant_tail(chains)
n = size(chains, 2);
if n == 0; eff_end = 0; return; end
last_col = chains(:, n);
diff_mask = any(bsxfun(@ne, chains, last_col), 1); %#ok<BSXFUN>
last_diff = find(diff_mask, 1, 'last');
if isempty(last_diff)
    eff_end = 1;
else
    eff_end = min(n, last_diff + 1);
end
end

 