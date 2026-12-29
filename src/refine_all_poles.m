function poles_ref = refine_all_poles(poles0, geom, u, v, opts)
%REFINE_ALL_POLES  Refine each candidate pole by secant

    if ~isfield(opts, 'secant_init_radius')
        opts.secant_init_radius = 1e-6;
    end
    if ~isfield(opts, 'merge_tol_final')
        opts.merge_tol_final = 1e-10;
    end

    poles_ref = zeros(size(poles0));

    for j = 1:numel(poles0)
        p0 = poles0(j);
        delta = opts.secant_init_radius;

        if abs(imag(p0)) < 1e-14
            kA = p0 + delta;
            kB = p0 - delta;
        else
            kA = p0 + delta*(1+1i);
            kB = p0 - delta*(1+1i);
        end

        poles_ref(j) = refine_pole_secant(kA, kB, geom, u, v, opts);
    end

    poles_ref = unique_tol(poles_ref, opts.merge_tol_final);
end