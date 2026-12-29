function [psi, sigma_min] = compute_nullvec(geom, k, opts)
%COMPUTE_NULLVEC  Smallest singular vector of F(k)

    if nargin < 3
        opts = [];
    end

    Fk = build_Fk_chunkie(geom, k, opts);

    [~,S,V] = svd(Fk,'econ');

    [sigma_min, idx] = min(diag(S));
    psi = V(:,idx);
end