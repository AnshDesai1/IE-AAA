%% demo_open_flat_arc
% Testing Chunkie on [-1, 1] / {0} (open arc).
%clear; close all; clc;

zk = 5.0; % wavenumber
src = []; 
src.r = [0.0; 1.0]; % point source above the screen

% Build parameter-space chunker for s in [0, pi]
nref = 4;
chnkr = make_param_chunker(nref);

figure; clf
subplot(1,2,1)
plot(chnkr,'b-x'); hold on
quiver(chnkr,'r')
axis equal tight
title('Parameter-space chunker (s,0)')

subplot(1,2,2)
plot_physical_arc(chnkr); hold on
axis equal tight
title('Physical arc x = cos(s), y = 0')

Param2real = @(s) struct('r', [cos(s.r(1,:)); s.r(2,:)]);
real2param = @(t) struct('r', [acos(t.r(1,:)); t.r(2,:)]); %#ok<NASGU>

opts = struct();
opts.eps = 1e-8;
Skern = kernel('helm','single',zk);
Fkern_self = @(s,t) Skern.eval(Param2real(s), Param2real(t));
sysmat = chunkermat(chnkr, Fkern_self, opts);

uinc_bdry = Skern.eval(src, Param2real(chnkr));
rhs = -uinc_bdry(:);

psi = sysmat \ rhs;

res = norm(sysmat*psi - rhs) / norm(rhs);
fprintf('relative boundary residual = %.3e\n', res);

nplot = 300;
xg = linspace(-3,3,nplot);
yg = linspace(-2.5,2.5,nplot);
[X,Y] = meshgrid(xg,yg);
targs = [];
targs.r = [X(:).'; Y(:).'];

% Exclude points very close to the physical screen segment [-1,1] x {0}
dist_to_screen = abs(Y(:));
on_segment_x = abs(X(:)) <= 1.05;
away = ~(dist_to_screen < 0.03 & on_segment_x);

targout = [];
targout.r = targs.r(:,away);
Fkern_plot = @(s,t) Skern.eval(Param2real(s), t);
uscat = chunkerkerneval(chnkr, Fkern_plot, psi, targout);
uinc  = Skern.eval(src, targout);
utot = uscat + uinc;

Uscat = nan(numel(X),1);
Utot  = nan(numel(X),1);
Uinc  = nan(numel(X),1);

Uscat(away) = uscat;
Utot(away)  = utot;
Uinc(away)  = uinc;
Uscat = reshape(Uscat, size(X));
Utot  = reshape(Utot , size(X));
Uinc  = reshape(Uinc , size(X));
figure; clf

subplot(1,3,1)
h = pcolor(X,Y,abs(Uinc)); set(h,'EdgeColor','none');
shading interp
axis equal tight; colorbar
hold on; plot([-1,1],[0,0],'k','LineWidth',2)
title('abs(u_{inc})')

subplot(1,3,2)
h = pcolor(X,Y,abs(Uscat)); set(h,'EdgeColor','none');
shading interp
axis equal tight; colorbar
hold on; plot([-1,1],[0,0],'k','LineWidth',2)
title('abs(u_{scat})')

subplot(1,3,3)
h = pcolor(X,Y,abs(Utot)); set(h,'EdgeColor','none');
shading interp
axis equal tight; colorbar
hold on; plot([-1,1],[0,0],'k','LineWidth',2)
title('abs(u_{tot})')

u_scat_on_bdry = sysmat * psi;
u_tot_on_bdry = uinc_bdry(:) + u_scat_on_bdry(:);

fprintf('max |u_tot| on screen nodes = %.3e\n', max(abs(u_tot_on_bdry)));
fprintf('rel  |u_tot| on screen nodes = %.3e\n', norm(u_tot_on_bdry)/norm(uinc_bdry(:)));

function chnkr = make_param_chunker(nref)
    % Parameter line: s in [0, pi], represented as (s,0)
    %verts = [0;0];
    %edge2verts = [1;1];
    fcurve = @(t) [pi*t(:).'; zeros(size(t(:).'))];
    cparams = [];
    cparams.tb = 1;
    cparams.ifclosed = 0;

    chnkr = chunkerfunc(fcurve, cparams);
    chnkr = refine(chnkr,struct('nover',nref));
end

function plot_physical_arc(chnkr)
    rr = [cos(chnkr.r(1,:)); chnkr.r(2,:)];
    plot(rr(1,:), rr(2,:), 'b-x'); hold on
    plot([-1,1],[0,0],'k-','LineWidth',1.5)
end