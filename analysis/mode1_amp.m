function [amplitude, wavelength] = mode1_amp(ii)

[x,z] = spinsgrid2d;
params = spins_params;

Nx = params.Nx;
Nz = params.Nz;

Nx_2 = floor(Nx/2);

% Initial density
rho0 = spins_reader_new('rho',0);

%% ------------------------------------------------------------------------
% Determine initial pycnocline/isopycnal density values
% -------------------------------------------------------------------------

% Upper and lower edges of the pycnocline
isopyc_loc = params.pyc_loc + [-1 1]*params.delta_x;

% Density corresponding to each location
contval = interp1(z(Nx_2,:), rho0(Nx_2,:), isopyc_loc);

% Identify upper and lower isopycnals
rup = min(contval);
rdn = max(contval);

contval = [rup rdn];

%% ------------------------------------------------------------------------
% Find initial reference positions of the two isopycnals
% -------------------------------------------------------------------------

% Upper pycnolcine at 0 timestep
[cup0,~] = contour(x,z,rho0,[rup rup]);

cupx0 = cup0(1,2:end);
cupz0 = cup0(2,2:end);

% Lower pycnocline
[cdn0,~] = contour(x,z,rho0,[rdn rdn]);

cdnx0 = cdn0(1,2:end);
cdnz0 = cdn0(2,2:end);

% Reference positions at the centre of the tank
uprefz = cupz0(Nx_2);
dnrefz = cdnz0(Nx_2);


%% ------------------------------------------------------------------------
% Do it again at later time
% -------------------------------------------------------------------------

rho = spins_reader_new('rho', ii);

% Find isopyncals
if rup < max(rho(:)) &&  rup > min(rho(:))
	[cup,~] = contour(x,z,rho, [rup rup]);
	cupx = cup(1,2:end);
	cupz = cup(2,2:end);

else
	cupx = [];
	cupz = [];

end

if rdn < max(rho(:)) && rdn > min(rho(:))
	[cdn,~] = contour(x,z,rho,[rdn rdn]);
	cdnx = cdn(1,2:end);
	cdnz = cdn(2,2:end);
	
else
	cdnx = [];
	cdnz = [];

end

% Remove points outside the vertical domain
cupz(cupz > params.Lz) = NaN;
cdnz(cdnz > params.Lz) = NaN;

% Convert z positions to displacement
upper_disp = cupz - uprefz;
lower_disp = cdnz - dnrefz;

%find maximum displacements and their x-positions
[upper_amplitude,upper_ind] = max(abs(upper_disp),[],'omitnan');
[lower_amplitude,lower_ind] = max(abs(upper_disp),[],'omitnan');

amplitude = 0.5*(upper_amplitude + lower_amplitude)

%% Add wavelength output


% Find wave centre
upper_wave_centre_x = cupx(upper_ind);
lower_wave_centre_x = cdnx(lower_ind);



upper_half_amp = upper_amplitude/2;
lower_half_amp = lower_amplitude/2;

left_ind = 1:upper_ind;
[upper_back_loc,~]= find_half_max(cupx(left_ind),abs(upper_disp(left_ind)));

right_ind = upper_ind:length(upper_disp);
[upper_front_loc,~] = find_position(cupx(right_ind),abs(upper_disp(right_ind)),upper_half_amp);

upper_wl_left = upper_wave_centre_x - upper_back_loc;
upper_wl_right = upper_front_loc - upper_wave_centre_x;

left_ind = 1:lower_ind;
[lower_back_loc,~] = find_half_max(cdnx(left_ind),abs(lower_disp(left_ind)));

right_ind = upper_ind:length(lower_disp);
[lower_front_loc,~] = find_position(cdnx(right_ind),abs(lower_disp(right_ind)),lower_half_amp);

lower_wl_left = lower_wave_centre_x-lower_back_loc;
lower_wl_right = lower_front_loc - lower_wave_centre_x;

upper_wl = upper_wl_left + upper_wl_right;
lower_wl = lower_wl_left + lower_wl_right;

wavelength = 0.5*(upper_wl+lower_wl);
















