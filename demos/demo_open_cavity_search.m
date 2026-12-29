%% demo_open_cavity_search
clear; close all; clc; 

nref = 2;
chnkr_param = make_param_chunker(nref);

alpha = 15/16;
circle_param = @(t) [cos(alpha*t(:).'+pi/2); sin(alpha*t(:).'+pi/2)];

cparams = [];
cparams.ta = -pi;
cparams.tb =  pi;
cparams.ifclosed = 0;
chnkr_circ = chunkerfunc(circle_param, cparams);

Param2real = @(s) struct('r', circle_param(s.r(1,:)));

geom = struct();
geom.type = 'open_circle';
geom.chnkr_param = chnkr_param;
geom.chnkr_phys = chnkr_circ;
geom.Param2real = Param2real;
geom.Jacdet = sum(chnkr_circ.wts(:)) / (2*pi);

figure; clf
subplot(1,3,1)
plot(chnkr_param,'b-x'); hold on
quiver(chnkr_param,'r')
axis equal tight
title('Parameter-space chunker')

subplot(1,3,2)
plot(chnkr_circ); hold on
axis equal tight
title('Physical open circle')

subplot(1,3,3)
plot(chnkr_circ,'b-x'); hold on
quiver(chnkr_circ,'r')
axis equal tight
title('Physical open circle with normals')

opts = struct();
opts.eps                = 1e-8;
opts.N_interval         = 300;
opts.N_side             = 120;
opts.aaa_tol            = 1e-10;
opts.imag_tol           = 1e-6;
opts.merge_tol          = 1e-6;
opts.merge_tol_final    = 1e-10;
opts.max_depth          = 8;
opts.secant_tol         = 1e-13;
opts.secant_maxit       = 20;
opts.secant_init_radius = 1e-6;
opts.rng_seed           = 1;
opts.k_init             = 1.0;

[u, v] = make_random_uv(geom, opts);

region = struct('type','rect', ...
                'a', 1, ...
                'b', 8, ...
                'c', -0.2, ...
                'd', 0);

poles0 = adaptive_search(region, geom, u, v, opts);
disp('Initial AAA poles:')
format long
disp(poles0)

poles_ref = refine_all_poles(poles0, geom, u, v, opts);

mask = imag(poles_ref) > -0.2;
poles_keep = poles_ref(mask);

[~, idx] = sort(real(poles_keep));
poles_keep = poles_keep(idx);

npoles = min(10, numel(poles_keep));
poles10 = poles_keep(1:npoles);

disp('First ten scattering poles with imag(k) > -0.2:')
for j = 1:numel(poles10)
    fprintf('%.15g%+.15gi\n', real(poles10(j)), imag(poles10(j)));
end

fprintf('\nPole check via smallest singular value of F(k):\n');
for j = 1:numel(poles10)
    sigmin = residual_at_pole(geom, poles10(j), opts);
    fprintf('k = %.15g%+.15gi, sigma_min(F(k)) = %.3e\n', ...
        real(poles10(j)), imag(poles10(j)), sigmin);
end

figure('Color','w','Position',[100 100 1400 500])
tiledlayout(2,5,'TileSpacing','none','Padding','none')

nplot = 300;
xg = linspace(-3,3,nplot);
yg = linspace(-2.5,2.5,nplot);
[X,Y] = meshgrid(xg,yg);

targs = [];
targs.r = [X(:).'; Y(:).'];

xb = chnkr_circ.r(1,:).';
yb = chnkr_circ.r(2,:).';
xt = X(:);
yt = Y(:);
dmin = inf(size(xt));
for m = 1:numel(xb)
    dmin = min(dmin, hypot(xt - xb(m), yt - yb(m)));
end
away = dmin > 0.03;

targout = [];
targout.r = targs.r(:,away);

for j = 1:npoles 
    k = poles10(j);
    [psi, ~] = compute_nullvec(geom, k, opts); 

    Skern = kernel('helm','single',k);
    Fkern_plot = @(s,t) Skern.eval(geom.Param2real(s), t) * geom.Jacdet;
    ures = chunkerkerneval(geom.chnkr_param, Fkern_plot, psi, targout);

    U = nan(numel(X),1);
    U(away) = abs(ures);

    mx = max(abs(U(away)));
    if mx > 0
        U(away) = U(away)/mx;
    end
    
    U = reshape(U, size(X)); 
    nexttile

    h = pcolor(X,Y,U); 
    set(h,'EdgeColor','none') 
    shading interp 
    colormap(jet) 
    hold on 
    plot(chnkr_circ,'k','LineWidth',1.2) 
    axis equal tight 
    axis off
end


function chnkr = make_param_chunker(nref)
    fcurve = @(t) [pi*t(:).'; zeros(size(t(:).'))];

    cparams = [];
    cparams.ta = -1;
    cparams.tb =  1;
    cparams.ifclosed = 0;

    chnkr = chunkerfunc(fcurve, cparams);
    chnkr = refine(chnkr, struct('nover', nref));
    chnkr = sort(chnkr);
end