function [poles_out, r] = aaa_poles_on_boundary(ks, ss, region, opts)
%AAA_POLES_ON_BOUNDARY  Run Chebfun AAA and retain poles in region
%
% region.type = 'interval' or 'rect'

    if ~isfield(opts, 'aaa_tol')
        opts.aaa_tol = 1e-10;
    end
    if ~isfield(opts, 'imag_tol')
        opts.imag_tol = 1e-6;
    end
    if ~isfield(opts, 'merge_tol')
        opts.merge_tol = 1e-6;
    end

    % Get poles directly from aaa outputs
    [r, pp] = aaa(ss, ks, 'tol', opts.aaa_tol);

    switch lower(region.type)
        case 'interval'
            poles_out = filter_interval_poles(pp, region.a, region.b, opts.imag_tol);
        case 'rect'
            poles_out = filter_rectangle_poles(pp, region.a, region.b, region.c, region.d);
        otherwise
            error('aaa_poles_on_boundary: unknown region type.');
    end

    poles_out = unique_tol(poles_out, opts.merge_tol);
end