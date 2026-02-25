function [normal, d] = normalize_plane(plane)
%NORMALIZE_PLANE Normalize plane representation for distance calculations.
%   [NORMAL, D] = NORMALIZE_PLANE(PLANE) accepts a plane definition and
%   returns a unit normal vector and offset D such that:
%       NORMAL * [x; y; z] + D = 0
%
%   Supported PLANE inputs:
%     1) Numeric 1x4 or 4x1 vector [a b c d] representing ax+by+cz+d=0.
%     2) Struct with fields:
%        - normal: 1x3 numeric vector
%        - d: scalar (optional, if point provided)
%        - point: 1x3 numeric point on plane (optional, if d provided)
%
%   The normal vector is normalized. If D is provided with an unnormalized
%   normal, D is scaled accordingly.

    % Handle numeric plane input [a b c d].
    if isnumeric(plane)
        if numel(plane) ~= 4
            error('normalize_plane:InvalidPlane', ...
                'Numeric plane must be a 1x4 or 4x1 vector [a b c d].');
        end
        plane = plane(:).';
        normal = plane(1:3);
        d = plane(4);
    % Handle struct plane input with normal and d/point.
    elseif isstruct(plane)
        if ~isfield(plane, 'normal')
            error('normalize_plane:InvalidPlane', ...
                'Plane struct must contain a ''normal'' field.');
        end
        normal = plane.normal(:).';
        if numel(normal) ~= 3
            error('normalize_plane:InvalidPlane', ...
                'Plane.normal must be a 1x3 vector.');
        end
        % Determine plane offset from provided fields.
        if isfield(plane, 'd')
            d = plane.d;
        elseif isfield(plane, 'point')
            point = plane.point(:).';
            if numel(point) ~= 3
                error('normalize_plane:InvalidPlane', ...
                    'Plane.point must be a 1x3 vector.');
            end
            d = -dot(normal, point);
        else
            error('normalize_plane:InvalidPlane', ...
                'Plane struct must contain either ''d'' or ''point'' field.');
        end
    else
        error('normalize_plane:InvalidPlane', ...
            'Plane must be numeric [a b c d] or a struct with normal/d/point.');
    end

    % Normalize the normal vector and scale offset accordingly.
    norm_value = norm(normal);
    if norm_value == 0
        error('normalize_plane:InvalidPlane', 'Plane normal cannot be zero.');
    end

    normal = normal ./ norm_value;
    d = d ./ norm_value;
end
