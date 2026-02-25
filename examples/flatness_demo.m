% Flatness RMS demo for module 1
% Generates synthetic measurement points and a reference point cloud,
% computes flatness RMS, and visualizes results.

rng(42);

% Ensure module is on path
repo_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_root, 'src', 'flatness'));

% Reference surface point cloud (ideal plane definition)
[xr, yr] = meshgrid(linspace(-60, 60, 25), linspace(-40, 40, 20));
zr = 0.5 * xr + 0.2 * yr + 1.0;
ref_ids = (1:numel(xr)).';
reference = [ref_ids, xr(:), yr(:), zr(:)];

% Measurement points with noise and small deformation (simulated)
[xm, ym] = meshgrid(linspace(-50, 50, 15), linspace(-30, 30, 12));
true_z = 0.5 * xm + 0.2 * ym + 1.0;
noise = 0.05 * randn(size(true_z));
zg = true_z + noise + 0.02 * (xm.^2 + ym.^2) / max(xm(:).^2 + ym(:).^2);

% Flatten into [ID, X, Y, Z]
num_points = numel(xm);
ids = (1:num_points).';
data = [ids, xm(:), ym(:), zg(:)];

% Inject NaN to demonstrate invalid ID handling
nan_idx = [10, 75];
data(nan_idx, 4) = NaN;

% Compute flatness RMS using local plane fits against reference cloud
options = struct('k_neighbors', 30, 'fit_type', 'plane', 'compute_curvature', true);
result = flatness_rms(data, reference, options);

fprintf('Flatness RMS: %.6f mm\n', result.rms);
if ~isempty(result.invalid_ids)
    fprintf('Invalid IDs (NaN in XYZ): %s\n', mat2str(result.invalid_ids.'));
end

% Visualization: point cloud + reference, and error color map
valid_points = data(~isnan(data(:, 4)), 2:4);
valid_distances = result.distances(~isnan(result.distances));

figure('Name', 'Flatness RMS Demo');

% Subplot 1: reference point cloud + measurement points
subplot(1, 2, 1);
scatter3(reference(:, 2), reference(:, 3), reference(:, 4), 10, [0.7 0.7 0.7], 'filled');
hold on;
scatter3(valid_points(:, 1), valid_points(:, 2), valid_points(:, 3), 30, 'filled');
axis equal;
grid on;
xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');
title('Reference Surface + Measurements');
legend({'Reference', 'Measurement'}, 'Location', 'best');

% Subplot 2: error distribution (colored by distance)
subplot(1, 2, 2);
scatter3(valid_points(:, 1), valid_points(:, 2), valid_points(:, 3), 30, valid_distances, 'filled');
colorbar;
axis equal;
grid on;
xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');
title('Point-to-Surface Distance (mm)');
