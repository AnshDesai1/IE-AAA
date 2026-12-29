function s = scalarized_resolvent(geom, k, u, v, opts)
%SCALARIZED_RESOLVENT  Evaluate S(k) = u^* F(k)^{-1} v

    if nargin < 5
        opts = [];
    end

    use_flam = isfield(opts,'use_flam') && opts.use_flam;

    switch lower(geom.type)

        case 'closed'

            if use_flam
                fkern = kernel('helm','single',k);

                % fast direct solver for this k
                %tic;
                F = chunkerflam(geom.chnkr, fkern, 0);
                %t_build = toc;

                %tic;
                x = rskelf_sv(F, v);
                %t_solve = toc;

                %fprintf('build time = %.4f sec\n', t_build);
                %fprintf('solve time = %.4f sec\n', t_solve);

            else
                %tic;
                Fk = build_Fk_chunkie(geom, k, opts);
                %t_build = toc;

                %tic;
                x = Fk \ v;
                %t_solve = toc;

                %fprintf('build time = %.4f sec\n', t_build);
                %fprintf('solve time = %.4f sec\n', t_solve);
            end

        case 'open_circle'
            Fk = build_Fk_chunkie(geom, k, opts);
            x = Fk \ v;

        otherwise
            error('Unknown geometry type');
    end

    s = u' * x;
end