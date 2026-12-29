function pkeep = filter_interval_poles(pp, a, b, imag_tol)
%FILTER_INTERVAL_POLES  Keep poles with real part in [a,b] and small imag part

    mask = (real(pp) >= a) & (real(pp) <= b) & (abs(imag(pp)) < imag_tol);
    pkeep = pp(mask);
end