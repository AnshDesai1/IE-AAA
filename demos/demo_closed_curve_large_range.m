%% demo_closed_curve_large_range
clear; close all; clc; 

circle = @(t) [cos(t(:).'); sin(t(:).')];
chnkr = chunkerfunc(circle); 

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
opts.N_interval         = 300;
opts.N_side             = 80;
% AAA / filtering tolerances
opts.aaa_tol            = 1e-10;
opts.imag_tol           = 1e-6;
opts.merge_tol          = 1e-5;
opts.merge_tol_final    = 1e-10;
% Adaptive subdivision controls
opts.max_depth          = 12;
opts.min_depth          = 2;
opts.max_interval_width = 0.25;
% Secant refinement
opts.secant_tol         = 1e-14;
opts.secant_maxit       = 30;
opts.secant_init_radius = 1e-4;
% Random probing
opts.rng_seed           = 1;
opts.k_init             = 1.0;
% true = dense solve, false = fast direct solve
opts.use_flam           = false;

warning('off','MATLAB:nearlySingularMatrix')
warning('off','MATLAB:singularMatrix')

[u, v] = make_random_uv(geom, opts); 
region = struct('type','interval','a',1.0,'b',100.0);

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

% Keep distinct poles
kvals = unique_tol(kvals(:), 1e-9);
kvals = sort(kvals);

disp('Recovered eigenvalues:')
for j = 1:numel(kvals)
    fprintf('%.15f\n', kvals(j));
end

[~,idx] = min(abs(kvals - k_target));
k_found = kvals(idx);

fprintf('\n Number of Eigenvalues     = %.13f\n', numel(kvals));
fprintf('Search time       = %.3f s\n', t_search);
fprintf('Refinement time   = %.3f s\n', t_refine);
