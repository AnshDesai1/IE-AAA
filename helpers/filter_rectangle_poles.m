function pkeep = filter_rectangle_poles(pp, a, b, c, d)
%FILTER_RECTANGLE_POLES  Keep poles inside rectangle

    mask = (real(pp) >= a) & (real(pp) <= b) & ...
           (imag(pp) >= c) & (imag(pp) <= d);
    pkeep = pp(mask);
end