function p = unique_tol(p, tol)
%UNIQUE_TOL  Remove duplicates up to tolerance
    p = p(:);
    if isempty(p)
        return;
    end

    keep = true(size(p));
    for i = 1:numel(p)
        if ~keep(i)
            continue;
        end
        for j = i+1:numel(p)
            if keep(j) && abs(p(i)-p(j)) < tol
                keep(j) = false;
            end
        end
    end
    p = p(keep);
end