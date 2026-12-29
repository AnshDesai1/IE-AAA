%% demo_closed_curve_large_eigenvalue
clear; close all; clc; 

k_target = 100.1846738596;
kite = @(t) [cos(t(:).') + 0.65*cos(2*t(:).') - 0.65; 1.5*sin(t(:).')]; 
%cparams = [];
%cparams.maxchunklen = 2.0/100.22;
chnkr = chunkerfunc(kite); 

nref = 3;
chnkr = refine(chnkr, struct('nover', nref));
chnkr = sort(chnkr);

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
opts.N_interval         = 150;
opts.N_side             = 80;
% AAA / filtering tolerances
opts.aaa_tol            = 1e-10;
opts.imag_tol           = 1e-6;
opts.merge_tol          = 1e-8;
opts.merge_tol_final    = 1e-12;
% Adaptive subdivision controls
opts.max_depth          = 4;
opts.min_depth          = 0;
% Secant refinement
opts.secant_tol         = 1e-14;
opts.secant_maxit       = 30;
opts.secant_init_radius = 1e-4;
% Random probing
opts.rng_seed           = 1;
opts.k_init             = 100.1;
% true = fast direct solve (FLAM), false = dense solve
opts.use_flam           = false;

[u, v] = make_random_uv(geom, opts); 
region = struct('type','interval','a',100.15,'b',100.22);

tic;
poles0 = adaptive_search(region, geom, u, v, opts);
t_search = toc;

disp('Initial AAA poles:')
format long
disp(poles0)

tic;
poles_ref = refine_all_poles(poles0, geom, u, v, opts);
t_refine = toc;

% Only real poles exist here
mask = abs(imag(poles_ref)) < 1e-9 & ...
       real(poles_ref) >= region.a & real(poles_ref) <= region.b;
kvals = sort(real(poles_ref(mask)));

disp('Refined real eigenvalues:')
for j = 1:numel(kvals)
    fprintf('%.15f\n', kvals(j));
end

[~,idx] = min(abs(kvals - k_target));
k_found = kvals(idx);

fprintf('\nTarget value      = %.13f\n', k_target);
fprintf('Recovered value   = %.13f\n', k_found);
fprintf('Absolute error    = %.3e\n', abs(k_found - k_target));
fprintf('Search time       = %.3f s\n', t_search);
fprintf('Refinement time   = %.3f s\n', t_refine);

sigmin = residual_at_pole(geom, k_found, opts);
fprintf('sigma_min(F(k_found)) = %.3e\n', sigmin);

[psi, sigma_min] = compute_nullvec(geom, k_found, opts);
fprintf('sigma_min from nullvec computation = %.3e\n', sigma_min);

nplot = 300;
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
targin.r = targs.r(:,in);

kernS = kernel('helm','single',k_found);
uin = chunkerkerneval(chnkr, kernS, psi, targin);

U = nan(numel(X),1);
U(in) = abs(uin);

mx = max(U(in));
if mx > 0
    U(in) = U(in)/mx;
end

U = reshape(U, size(X));

figure('Color','w'); clf
h = pcolor(X,Y,U);
set(h,'EdgeColor','none')
shading interp
colormap(jet)
hold on

plot(chnkr,'k','LineWidth',1.2)
axis equal tight
axis off
title(sprintf('Kite mode near k = %.10f', k_found))