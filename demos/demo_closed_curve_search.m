%% demo_closed_curve_search 
clear; close all; clc; 

kite = @(t) [cos(t(:).') + 0.65*cos(2*t(:).') - 0.65; 1.5*sin(t(:).')]; 
chnkr = chunkerfunc(kite); 

geom = struct();
geom.type = 'closed';
geom.chnkr = chnkr;

figure;
clf;
plot(chnkr, 'b-x');
hold on;
quiver(chnkr, 'r');
axis equal tight;
title('Geometry');

opts = struct();
% AAA sampling per interval
opts.N_interval      = 300;
opts.N_side          = 80;
% AAA / filtering tolerances
opts.aaa_tol         = 1e-10;
opts.imag_tol        = 1e-6;
opts.merge_tol       = 1e-6;
opts.merge_tol_final = 1e-10;
% Adaptive subdivision controls
opts.max_depth       = 8;
% Secant refinement
opts.secant_tol      = 1e-13;
opts.secant_maxit    = 20;
opts.secant_init_radius = 1e-6;
% Random probing
opts.rng_seed        = 1;
opts.k_init          = 1.0;
% true = fast direct solve (FLAM), false = dense solve
opts.use_flam           = false;

[u, v] = make_random_uv(geom, opts); 

region = struct('type','interval','a',1.5,'b',6.5);

poles0 = adaptive_search(region, geom, u, v, opts); 
disp('Initial AAA poles:'); 
disp(poles0); 

poles_ref = refine_all_poles(poles0, geom, u, v, opts); 

mask = abs(imag(poles_ref)) < 1e-8; 
kvals = sort(real(poles_ref(mask))); 

disp('Recovered interior eigenfrequencies:') 
for j = 1:numel(kvals)
    fprintf('%.15f\n', kvals(j));
end

fprintf('\nPole check via smallest singular value of F(k):\n'); 
for j = 1:numel(poles_ref) 
    sigmin = residual_at_pole(geom, poles_ref(j), opts); 
    fprintf('k = %.15g%+.15gi, sigma_min(F(k)) = %.3e\n', ... 
        real(poles_ref(j)), imag(poles_ref(j)), sigmin); 
end 

nmodes = min(10, numel(kvals));
figure('Color','w','Position',[100 100 1400 500])
tiledlayout(2,5,'TileSpacing','none','Padding','none')

for j = 1:nmodes 
    k = kvals(j); 
    [psi, ~] = compute_nullvec(geom, k, opts); 
    nexttile 

    nplot = 220; 
    xmin = min(chnkr.r(1,:)); 
    xmax = max(chnkr.r(1,:)); 
    ymin = min(chnkr.r(2,:)); 
    ymax = max(chnkr.r(2,:)); 
    pad = 0.05; 

    xg = linspace(xmin-pad, xmax+pad, nplot); 
    yg = linspace(ymin-pad, ymax+pad, nplot); 
    [X,Y] = meshgrid(xg,yg); 

    targs = []; 
    targs.r = [X(:).'; Y(:).']; 

    in = chunkerinterior(chnkr, targs); 

    targin = []; 
    targin.r = targs.r(:, in); 

    kernS = kernel('helm', 'single', k); 
    uin = chunkerkerneval(chnkr, kernS, psi, targin); 

    U = nan(numel(X),1); 
    U(in) = abs(uin); 

    mx = max(abs(U(in))); 
    if mx > 0 
        U(in) = U(in)/mx; 
    end 

    U = reshape(U, size(X)); 

    h = pcolor(X,Y,U); 
    set(h,'EdgeColor','none') 
    shading interp 
    colormap(jet) 
    hold on 
    plot(chnkr,'k','LineWidth',1.2) 
    axis equal tight 
    axis off 
end