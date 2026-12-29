function sigma_min = residual_at_pole(geom, k, opts)
%RESIDUAL_AT_POLE  Smallest singular value of F(k)

    if nargin < 3
        opts = [];
    end

    Fk = build_Fk_chunkie(geom, k, opts);
    s = svd(Fk);
    sigma_min = s(end);
end