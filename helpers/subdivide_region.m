function children = subdivide_region(region)
%SUBDIVIDE_REGION  Dyadic subdivision of interval or rectangle

    switch lower(region.type)
        case 'interval'
            mid = 0.5 * (region.a + region.b);
            children = {
                struct('type','interval','a',region.a,'b',mid), ...
                struct('type','interval','a',mid,'b',region.b)
            };

        case 'rect'
            am = 0.5 * (region.a + region.b);
            cm = 0.5 * (region.c + region.d);
            children = {
                struct('type','rect','a',region.a,'b',am,'c',region.c,'d',cm), ...
                struct('type','rect','a',am,'b',region.b,'c',region.c,'d',cm), ...
                struct('type','rect','a',region.a,'b',am,'c',cm,'d',region.d), ...
                struct('type','rect','a',am,'b',region.b,'c',cm,'d',region.d)
            };

        otherwise
            error('subdivide_region: unknown region type.');
    end
end