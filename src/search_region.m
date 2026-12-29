function [poles_out, ks, ss, r] = search_region(region, geom, u, v, opts)
%SEARCH_REGION  Basic Algorithm 1 on one interval or rectangle

    switch lower(region.type)
        case 'interval'
            if ~isfield(opts, 'N_interval')
                opts.N_interval = 300;
            end
            ks = sample_interval(region.a, region.b, opts.N_interval);

        case 'rect'
            if ~isfield(opts, 'N_side')
                opts.N_side = 80;
            end
            ks = sample_rectangle_boundary(region.a, region.b, region.c, region.d, opts.N_side);

        otherwise
            error('search_region: unknown region type.');
    end

    ss = sample_scalarized_resolvent(geom, ks, u, v, opts);
    [poles_out, r] = aaa_poles_on_boundary(ks, ss, region, opts);
end