function ss = sample_scalarized_resolvent(geom, ks, u, v, opts)
%SAMPLE_SCALARIZED_RESOLVENT  Evaluate S(k_j) for an array of k_j

    if nargin < 5
        opts = [];
    end

    ss = zeros(size(ks));

    for j = 1:numel(ks)
        ss(j) = scalarized_resolvent(geom, ks(j), u, v, opts);
    end
end