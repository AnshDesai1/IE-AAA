function [u, v] = make_random_uv(geom, opts)
%MAKE_RANDOM_UV  Random scalarization vectors of correct size

    if nargin < 2
        opts = [];
    end

    if isfield(opts,'k_init')
        k0 = opts.k_init;
    else
        k0 = 1.0;
    end

    Fk = build_Fk_chunkie(geom, k0, opts);

    N = size(Fk,1);

    if isfield(opts,'rng_seed')
        rng(opts.rng_seed);
    end

    u = randn(N,1) + 1i*randn(N,1);
    v = randn(N,1) + 1i*randn(N,1);

    u = u / norm(u);
    v = v / norm(v);
end