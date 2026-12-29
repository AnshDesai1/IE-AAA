function ks = sample_rectangle_boundary(a, b, c, d, Nside)
%SAMPLE_RECTANGLE_BOUNDARY
% Returns samples on boundary of rectangle
%   { z : Re z in [a,b], Im z in [c,d] }

    k1 = linspace(a + 1i*c, b + 1i*c, Nside+1).'; % bottom
    k2 = linspace(b + 1i*c, b + 1i*d, Nside+1).'; % right
    k3 = linspace(b + 1i*d, a + 1i*d, Nside+1).'; % top
    k4 = linspace(a + 1i*d, a + 1i*c, Nside+1).'; % left

    ks = [k1(1:end-1); k2(1:end-1); k3(1:end-1); k4(1:end-1)];
end