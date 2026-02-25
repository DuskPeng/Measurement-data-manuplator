function result = flatness_rms(data, reference, options)
%FLATNESS_RMS Compute flatness RMS using a reference point cloud surface.
%   RESULT = FLATNESS_RMS(DATA, REFERENCE, OPTIONS) computes the RMS of
%   point-to-surface distances for measurement data against a reference
%   point cloud. DATA and REFERENCE are Nx4 numeric matrices or tables
%   containing [ID, X, Y, Z]. NaN in X/Y/Z marks invalid points; their IDs
%   are returned in RESULT.invalid_ids / RESULT.reference_invalid_ids.
%
%   The reference surface is represented by discrete points, so each DATA
%   point uses its nearest K reference points to fit a local surface. The
%   local surface can be a plane or quadratic patch.
%
%   OPTIONS (optional struct):
%     - k_neighbors (default: 20) number of nearest reference points.
%     - fit_type (default: 'plane') 'plane' or 'quadratic'.
%     - compute_curvature (default: true) estimate local curvature metric.
%
%   RESULT contains:
%     - rms: RMS of distances for valid points
%     - distances: Nx1 vector of distances (NaN for invalid points)
%     - curvature: Nx1 vector of curvature indicators (NaN if disabled)
%     - invalid_ids: IDs with NaN in DATA X/Y/Z
%     - reference_invalid_ids: IDs with NaN in REFERENCE X/Y/Z
%     - valid_ids: IDs used in RMS calculation
%     - num_points: total number of DATA points
%     - num_valid: number of valid DATA points
%     - options: resolved options

    % Handle optional parameters.
    if nargin < 3
        options = struct();
    end

    % Fill in defaults for any missing options.
    options = apply_default_options(options);

    % Parse measurement and reference point clouds.
    [data_ids, data_points, data_valid, invalid_data_ids] = parse_measurement_data(data);
    [ref_ids, ref_points, ref_valid, invalid_ref_ids] = parse_measurement_data(reference);

    % Remove invalid reference points (NaNs) before neighbor search.
    ref_points = ref_points(ref_valid, :);
    ref_ids = ref_ids(ref_valid, :);

    % Guard against insufficient reference points for local fitting.
    if size(ref_points, 1) < options.k_neighbors
        error('flatness_rms:InsufficientReference', ...
            'Reference point cloud must have at least k_neighbors valid points.');
    end

    % Preallocate outputs for distances and curvature indicators.
    distances = nan(size(data_points, 1), 1);
    curvature = nan(size(data_points, 1), 1);

    % Compute per-point distances by local surface fitting.
    valid_indices = find(data_valid);
    for i = 1:numel(valid_indices)
        idx = valid_indices(i);
        point = data_points(idx, :);
        neighbor_idx = find_k_nearest(point, ref_points, options.k_neighbors);
        neighbors = ref_points(neighbor_idx, :);

        fit_result = fit_local_surface(neighbors, point, options);
        distances(idx) = fit_result.distance;
        curvature(idx) = fit_result.curvature;
    end

    % Aggregate RMS over valid measurement points.
    if any(data_valid)
        rms_value = sqrt(mean(distances(data_valid).^2));
    else
        rms_value = NaN;
    end

    % Package results in a struct for downstream modules.
    result = struct();
    result.rms = rms_value;
    result.distances = distances;
    result.curvature = curvature;
    result.invalid_ids = invalid_data_ids;
    result.reference_invalid_ids = invalid_ref_ids;
    result.valid_ids = data_ids(data_valid);
    result.num_points = numel(data_ids);
    result.num_valid = sum(data_valid);
    result.options = options;
    result.reference_ids_used = ref_ids;
end

function options = apply_default_options(options)
    % Default number of nearest neighbors for local fitting.
    if ~isfield(options, 'k_neighbors') || isempty(options.k_neighbors)
        options.k_neighbors = 20;
    end
    % Default fitting type: plane.
    if ~isfield(options, 'fit_type') || isempty(options.fit_type)
        options.fit_type = 'plane';
    end
    % Default curvature computation enabled.
    if ~isfield(options, 'compute_curvature') || isempty(options.compute_curvature)
        options.compute_curvature = true;
    end
end

function [ids, points, valid_mask, invalid_ids] = parse_measurement_data(data)
    % Accept table input with ID/X/Y/Z columns.
    if istable(data)
        var_names = lower(string(data.Properties.VariableNames));
        id_idx = find(var_names == "id", 1);
        x_idx = find(var_names == "x", 1);
        y_idx = find(var_names == "y", 1);
        z_idx = find(var_names == "z", 1);
        if isempty(id_idx) || isempty(x_idx) || isempty(y_idx) || isempty(z_idx)
            error('flatness_rms:InvalidData', ...
                'Table must contain variables named ID, X, Y, Z.');
        end
        ids = data{:, id_idx};
        points = [data{:, x_idx}, data{:, y_idx}, data{:, z_idx}];
    % Accept numeric input in [ID, X, Y, Z] format.
    elseif isnumeric(data)
        if size(data, 2) < 4
            error('flatness_rms:InvalidData', ...
                'Numeric data must be Nx4 [ID, X, Y, Z].');
        end
        ids = data(:, 1);
        points = data(:, 2:4);
    else
        error('flatness_rms:InvalidData', ...
            'DATA must be a table or numeric matrix.');
    end

    % Ensure coordinates are numeric.
    if ~isnumeric(points)
        error('flatness_rms:InvalidData', 'X/Y/Z columns must be numeric.');
    end

    % Identify valid points (no NaNs) and collect invalid IDs.
    valid_mask = ~any(isnan(points), 2);
    invalid_ids = ids(~valid_mask);
end

function neighbor_idx = find_k_nearest(point, ref_points, k)
    % Brute-force nearest neighbor search by squared distance.
    diffs = ref_points - point;
    d2 = sum(diffs.^2, 2);
    [~, sorted_idx] = sort(d2, 'ascend');
    neighbor_idx = sorted_idx(1:k);
end

function fit_result = fit_local_surface(neighbors, point, options)
    % Center local neighborhood for numerical stability.
    centroid = mean(neighbors, 1);
    centered = neighbors - centroid;

    % Use SVD to estimate local normal and variance along axes.
    [~, S, V] = svd(centered, 'econ');
    normal = V(:, 3);
    latent = (diag(S).^2) ./ max(size(centered, 1) - 1, 1);

    % Orient normal to face the measurement point.
    if dot(normal, point(:) - centroid(:)) < 0
        normal = -normal;
    end

    % Optional curvature indicator derived from PCA eigenvalues.
    if options.compute_curvature
        curvature = latent(3) / sum(latent);
    else
        curvature = NaN;
    end

    % Choose local fit type (plane or quadratic patch).
    if strcmpi(options.fit_type, 'quadratic')
        fit_result = fit_quadratic_surface(centered, point - centroid, normal, curvature, V);
    else
        distance = dot(point - centroid, normal');
        fit_result = struct('distance', distance, 'curvature', curvature);
    end
end

function fit_result = fit_quadratic_surface(centered, local_point, normal, curvature, basis)
    % Transform points into local (u, v, w) coordinates.
    uvw = centered * basis;
    u = uvw(:, 1);
    v = uvw(:, 2);
    w = uvw(:, 3);

    % Fit quadratic surface: w = a*u^2 + b*v^2 + c*u*v + d*u + e*v + f.
    A = [u.^2, v.^2, u .* v, u, v, ones(size(u))];
    coeffs = A \ w;

    % Evaluate fitted surface at the measurement point.
    uvw_point = local_point * basis;
    u0 = uvw_point(1);
    v0 = uvw_point(2);
    w0 = uvw_point(3);

    w_fit = [u0^2, v0^2, u0 * v0, u0, v0, 1] * coeffs;
    distance = w0 - w_fit;

    % Return distance along local normal and curvature indicator.
    fit_result = struct('distance', distance, 'curvature', curvature);
end
