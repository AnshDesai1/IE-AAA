function poles_out = adaptive_search(region, geom, u, v, opts, depth)
%ADAPTIVE_SEARCH  Safer recursive search for interval / rectangle
%
% For intervals, force subdivision until the interval is sufficiently small.
% This avoids false "0-pole stability" on very large intervals.

    if nargin < 6
        depth = 0;
    end

    if ~isfield(opts, 'max_depth')
        opts.max_depth = 12;
    end
    if ~isfield(opts, 'merge_tol')
        opts.merge_tol = 1e-6;
    end
    if ~isfield(opts, 'min_depth')
        opts.min_depth = 0;
    end
    if ~isfield(opts, 'max_interval_width')
        opts.max_interval_width = inf;
    end

    poles_parent = search_region(region, geom, u, v, opts);

    % If maximum depth reached, stop.
    if depth >= opts.max_depth
        poles_out = poles_parent(:);
        return;
    end

    % For interval searches, force subdivision if interval is still too wide
    force_split = false;
    if strcmpi(region.type, 'interval')
        width = region.b - region.a;
        if depth < opts.min_depth || width > opts.max_interval_width
            force_split = true;
        end
    end

    children = subdivide_region(region);
    poles_children = [];

    for j = 1:numel(children)
        pj = search_region(children{j}, geom, u, v, opts);
        poles_children = [poles_children; pj(:)]; %#ok<AGROW>
    end

    poles_children = unique_tol(poles_children, opts.merge_tol);

    if ~force_split && numel(poles_children) == numel(poles_parent)
        poles_out = poles_children(:);
    else
        poles_out = [];
        for j = 1:numel(children)
            pj = adaptive_search(children{j}, geom, u, v, opts, depth+1);
            poles_out = [poles_out; pj(:)]; %#ok<AGROW>
        end
        poles_out = unique_tol(poles_out, opts.merge_tol);
    end
end