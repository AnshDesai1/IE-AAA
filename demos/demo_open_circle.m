%% demo_open_circle
% extending demo_open_flat_arc.m to a circle with a cavity
clear; close all; clc;

zk = 1;
src = []; 
src.r = [0; -2];

nref = 1;
chnkr_param = make_param_chunker(nref);

alpha = 15/16;
circle_param = @(t) [cos(alpha*t(:).'+pi/2); sin(alpha*t(:).'+pi/2)];
cparams = [];
cparams.tb = pi;
cparams.ta = -pi;
cparams.ifclosed = 0;
chnkr_circ = chunkerfunc(circle_param, cparams); 

figure; clf
subplot(1,3,1)
plot(chnkr_param,'b-x'); hold on
quiver(chnkr_param,'r')
axis equal tight
title('Parameter-space chunker (s,0)')

subplot(1,3,2)
plot(chnkr_circ); hold on
axis equal tight
title('Physical arc x = cos(s), y = 0')

subplot(1,3,3);
plot(chnkr_circ,'b-x'); hold on
quiver(chnkr_circ,'r')
axis equal tight

Param2real = @(s) struct('r', circle_param(s.r(1,:)));

opts = struct();
opts.eps = 1e-8;
Skern = kernel('helm','single',zk);
Jacdet = sum(chnkr_circ.wts(:)) / (2 * pi); % This value should = alpha I think
Fkern_self = @(s,t) Skern.eval(Param2real(s), Param2real(t)) * Jacdet;
sysmat = chunkermat(chnkr_param, Fkern_self, opts);

uinc_bdry = Skern.eval(src, Param2real(chnkr_param));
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

xb = chnkr_circ.r(1,:).';
yb = chnkr_circ.r(2,:).';
xt = X(:);
yt = Y(:);
dmin = inf(size(xt));
for j = 1:numel(xb)
    dmin = min(dmin, hypot(xt - xb(j), yt - yb(j)));
end
away = dmin > 0.03;

targout = [];
targout.r = targs.r(:,away);
Fkern_plot = @(s,t) Skern.eval(Param2real(s), t) * Jacdet;
uscat = chunkerkerneval(chnkr_param, Fkern_plot, psi, targout);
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
hold on; plot(chnkr_circ,'k','LineWidth',2)
title('Re(u_{inc})')

subplot(1,3,2)
h = pcolor(X,Y,abs(Uscat)); set(h,'EdgeColor','none');
shading interp
axis equal tight; colorbar
hold on; plot(chnkr_circ,'k','LineWidth',2)
title('Re(u_{scat})')

subplot(1,3,3)
h = pcolor(X,Y,abs(Utot)); set(h,'EdgeColor','none');
shading interp
axis equal tight; colorbar
hold on; plot(chnkr_circ,'k','LineWidth',2)
title('Re(u_{tot})')

u_scat_on_bdry = sysmat * psi;
u_tot_on_bdry = uinc_bdry(:) + u_scat_on_bdry(:);

fprintf('max |u_tot| on screen nodes = %.3e\n', max(abs(u_tot_on_bdry)));
fprintf('rel  |u_tot| on screen nodes = %.3e\n', norm(u_tot_on_bdry)/norm(uinc_bdry(:)));

function chnkr = make_param_chunker(nref)
    % Parameter line: s in [0, pi], represented as (s,0)
    fcurve = @(t) [pi*t(:).'; zeros(size(t(:).'))];
    cparams = [];
    cparams.tb = 1;
    cparams.ta = -1;
    cparams.ifclosed = 0;

    chnkr = chunkerfunc(fcurve, cparams);
    chnkr = refine(chnkr,struct('nover',nref));
    chnkr = sort(chnkr);
end