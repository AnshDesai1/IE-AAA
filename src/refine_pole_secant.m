function [k, hist] = refine_pole_secant(k0, k1, geom, u, v, opts)
%REFINE_POLE_SECANT  Refine AAA pole using secant on 1/S(k)

    if ~isfield(opts, 'secant_tol')
        opts.secant_tol = 1e-13;
    end
    if ~isfield(opts, 'secant_maxit')
        opts.secant_maxit = 20;
    end

    f = @(z) 1 ./ scalarized_resolvent(geom, z, u, v, opts);

    hist = zeros(opts.secant_maxit,1);
    f0 = f(k0);
    f1 = f(k1);

    for it = 1:opts.secant_maxit
        denom = (f1 - f0);
        if abs(denom) == 0
            k = k1;
            hist = hist(1:max(it-1,1));
            return;
        end

        k2 = k1 - f1*(k1-k0)/denom;
        hist(it) = abs(k2-k1);

        if abs(k2-k1) < opts.secant_tol
            k = k2;
            hist = hist(1:it);
            return;
        end

        k0 = k1; f0 = f1;
        k1 = k2; f1 = f(k1);
    end

    k = k1;
end