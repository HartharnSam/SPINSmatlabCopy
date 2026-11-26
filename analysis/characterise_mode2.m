function characterise_mode2(ii)
%% This script sets up density contours to get amplitudes of crashing waves
% read in grid and initial state
% ii is timestep

% 
%% ii = 25 is a good pre-collision amount?
[x, z] = spinsgrid2d;
params = spins_params;
Nx_2 = floor(params.Nx/2);
rho0=spins_reader_new('rho',0);
%NX = params.Nx;
r1d=rho0(Nx_2,:);
% set the values for the upper and lower edges of the pycnocline
isopyc_loc = params.pyc_loc +[-1 1]*params.delta_x;
contval = interp1(z(Nx_2, :), rho0(Nx_2, :), isopyc_loc);
rup = min(contval); rdn = max(contval);
%rup=0.004;
%rdn=-0.004;
% get and store the contours
% also extract the x and z coordinates
[cup,~]=contour(x,z,rho0,[rup rup]);
cupx0=cup(1,2:end);
cupz0=cup(2,2:end);
[cdn,~]=contour(x,z,rho0,[rdn rdn]);
cdnx0=cdn(1,2:end);
cdnz0=cdn(2,2:end);
% store the values of z near the middle which are presumably unperturbed
uprefz=cupz0(Nx_2);
dnrefz=cdnz0(Nx_2);
% do it all again at some later time
rho=spins_reader_new('rho',ii);
[cup,~]=contour(x,z,rho,[rup rup]);
cupx=cup(1,2:end);
cupz=cup(2,2:end);
[cdn,~]=contour(x,z,rho,[rdn rdn]);
cdnx=cdn(1,2:end);
cdnz=cdn(2,2:end);
cupz(cupz > params.Lz) = NaN;
cdnz(cdnz > params.Lz) = NaN;
close all
% a generic plot of the contours
figure(1)
betterplots;
subplot(2,1,1)
plot(cupx0,cupz0,'b.-',cdnx0,cdnz0,'r.-')
subplot(2,1,2)
plot(cupx,cupz,'b.',cdnx,cdnz,'r.')
figure(2)
% betterplots
plot(cupx,cupz-uprefz,'b.',cdnx,cdnz-dnrefz,'r.')
grid on