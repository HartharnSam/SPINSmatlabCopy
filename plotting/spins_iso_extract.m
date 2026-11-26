function spins_isoline = spins_iso_extract(time, savedata)%, savefig, savedata)
% Function should plot isoline and then optionally save the figure or the
% data

%---------------------------------------------------
%% BEGIN CODE %%
%---------------------------------------------------
%% Load initial global SPINS parameters
params = spins_params;

rho_0 = params.rho_0;
delta_rho = params.delta_rho;

[x, z] = spinsgrid2d;
xlimits = [0 20];
%Open the figure
figure(1);
clf
xlimits_ind = find(x(:, 1)>xlimits(1) & x(:, 1)<xlimits(2));
xspac = round(1:params.Nx/128:length(xlimits_ind));
zspac = linspace(-1, 1, 8);

for yi = 1:length(zspac)
    yspaceinds(yi) = nearest_index(clencurt(params.Nz-1), zspac(yi));
end
zspac = yspaceinds;
Xuv = x(xlimits_ind(xspac), yspaceinds);
Zuv = z(xlimits_ind(xspac), yspaceinds);

x = x(xlimits_ind, :);
z = z(xlimits_ind, :);

% Plot the figure


subplot(2,1,1);
rho = rho_converter(spins_reader_new('rho', time, xlimits_ind, []));
rholimits = [rho_0 rho_0*(1+delta_rho)];
pcolor(x,z,rho),shading flat
hold on
plot(x(:,1),z(:,end),'k-');
c = colorbar();
ylabel(c, '$\rho (kg m^{-3})$');
cmocean('dense');
clim(gca, rholimits);
title('Density')

subplot(2,1,2);
rho_mid = max(rholimits) -(max(rholimits) - min(rholimits))/2;
contour(x,z,rho,[rho_mid rho_mid])


spins_isoline = contour(x,z,rho,[rho_mid rho_mid]);
if savedata == true
    writematrix(spins_isoline, 'spins_rho_contours_v20.csv')
end

