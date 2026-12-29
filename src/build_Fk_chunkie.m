function Fk = build_Fk_chunkie(geom, k, opts)
%BUILD_FK_CHUNKIE  Build discretized single-layer operator F(k)

    if nargin < 3
        opts = [];
    end

    switch lower(geom.type)

        % ----------------------------
        % Closed curve
        % ----------------------------
        case 'closed'

            if isempty(opts)
                Fk = chunkermat(geom.chnkr, kernel('helm','single',k));
            else
                Fk = chunkermat(geom.chnkr, kernel('helm','single',k), opts);
            end


        % ----------------------------
        % Open circle (parameter trick)
        % ----------------------------
        case 'open_circle'

            Skern = kernel('helm','single',k);

            Fkern_self = @(s,t) ...
                Skern.eval(geom.Param2real(s), geom.Param2real(t)) ...
                * geom.Jacdet;

            if isempty(opts)
                Fk = chunkermat(geom.chnkr_param, Fkern_self);
            else
                Fk = chunkermat(geom.chnkr_param, Fkern_self, opts);
            end

        otherwise
            error('Unknown geometry type');
    end
end