function ax_handles = plot_timeslices(ColumnProperties, c_range, labelled_columns, ylims)
%PLOT_TIMESLICES - Plots panelled figure showing lab and/or numerics at chosen
%times for comparisons/time evolutions.
%
% Syntax:  plot_timeslices(ColumnProperties,c_range,labelled_columns,
% ylims)
%
% Inputs:
%    ColumnProperties - MATLAB Structure containing all the variables
%    needed, for each column. See README and example scripts for setup
%    c_range - Limits of the c axis
%    labelled_columns - Numbers of columns to have a colourbar associated
%                       with them
%    ylims - Y axis limits
%
% Outputs:
%   ax - handles for axes created in ax{jj}(ii) format where jj is number
%   of columns, ii number of times.
% Other m-files required: cmocean, colormap_richardson, figure_print_format,
% spinsgrid2d, spins_params, subplot_labels,
% find_contour, spins_reader_new,  dfiread
%
% Subfunctions:
% MAT-files required: none
%
% See also:
% Author: Sam Hartharn-Evans
% School of Mathematics, Statistics and Physics, Newcastle University
% email address: sam.hartharn-evans@newcastle.ac.uk
% GitHub: https://github.com/HartharnSam
% 26-Feb-2021; Last revision: 5-Nov-2026
% MATLAB Version: 26.1.0.3203278 (R2026a)

%---------------------------------------------------
%% BEGIN CODE %%
%---------------------------------------------------
% Set up variables
n_columns = length(ColumnProperties);
n_times = length(ColumnProperties{1}.Times);
if nargin < 4
    ylims = [];
end

if nargin < 2
    c_range = 6*[-1 1];
    labelled_columns = n_columns;
end

tlo = tiledlayout(1, n_columns,'TileSpacing','compact', ...
    'Padding','compact');
figure_print_format(gcf);

orig_dir = pwd;

% Settings for each field option
Fields = ["rho", "rho_prime", "u", "v", "w", "vorty",  "image", "ri", "diss", "KE"];
clabel_defs = ["$\rho$ (kg m$^{-3}$)", "$\rho'$ (kg m$^{-3}$)", "$u$ (m s$^{-1}$)", "$v$ (m s$^{-1}$)", "$w$ (m s$^{-1}$)", "$\omega$ (s$^{-1}$)", "", "Ri", "log$_{10}(\epsilon$ (m$^2$s$^{-3}$))", "KE density (kgm$^{-1}$s$^{-2}$)"];
clab_dict = dictionary(Fields, clabel_defs);
cmaps = {@() cmocean('dense'), @() cmocean('dense'), @() cmocean('delta', 'pivot', 0), @() cmocean('delta', 'pivot', 0), @() cmocean('tarn', 'pivot', 0), @() cmocean('balance', 'pivot', 0), @() singlecycle, @() colormap_richardson, @() cmocean('amp'), @() cmocean('amp')};
cmap_dict = dictionary(Fields, cmaps);

% Set up holding object for graphics objects
tlo_1 = gobjects(1, length(ColumnProperties));
for jj = 1:n_columns
    ax_handles{jj} = gobjects(1, length(ColumnProperties{jj}.Times));
    tlo_1(jj) = tiledlayout(tlo, n_times, 1,'TileSpacing','tight', ...
        'Padding','tight');
    tlo_1(jj).Layout.Tile = jj;

    for ii = 1:length(ColumnProperties{jj}.Times)
        ax_handles{jj}(ii) = nexttile(tlo_1(jj));
    end
end

for jj = 1:n_columns
    cd(ColumnProperties{jj}.DirectoryName);
    %% Load in grids
    switch extractBefore(lower(ColumnProperties{jj}.Type), 4) %% Get grids for either model or lab
        case 'mod'
            % Load grids and params here
            % Identify which field to plot

            var = ColumnProperties{jj}.Field;
            [x, z] = spinsgrid2d;
            params = spins_params;

        case 'lab'
            % First read in filenames for each camera, and get the grids
            % set up

            % Set the filename structure if not set in ColumnProperties{jj}
            if isfield(ColumnProperties{jj}, "wildcrd")
                wildcrd = ColumnProperties{jj}.wildcrd;
            else
                wildcrd = "###";
            end
            sprintf_fmt = strrep('%0#d', '#', string(strlength(wildcrd)));

            if isfield(ColumnProperties{jj}, "FNameBase")
                fname_base = ColumnProperties{jj}.FNameBase;
            else
                if isfield(ColumnProperties{jj}, 'Field') && strcmpi(ColumnProperties{jj}.Field, 'image')
                    fname_base = "output_"+wildcrd+".dfi";
                else
                    fname_base = "piv_"+wildcrd+".dfi";
                end
            end
            % Check how many directories and
            if iscell(ColumnProperties{jj}.DirectoryName)
                n_dirs = numel(ColumnProperties{jj}.DirectoryName);
                error("Not currently configured for multiple cameras")
                %              [x, z] = get_combined_grid(dirs, fname_base, wildcrd);
            else
                n_dirs = 1;
                fname = fullfile(ColumnProperties{jj}.DirectoryName, fname_base);
                fnm_ii = strrep(fname, wildcrd, sprintf(sprintf_fmt, first_frame(fname_base, wildcrd))); % Fix this 04d thing to match wildcard length
                im = dfiread(fnm_ii); % read .dfi file
                [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, x, z]  = dfi_grid_read(im);
            end

            if isfield(ColumnProperties{jj}, "Index"); field_ii = ColumnProperties{jj}.Index;
            else
                if strcmpi(ColumnProperties{jj}.Field, 'image'); field_ii = 1;
                elseif strcmpi(ColumnProperties{jj}.Field, 'vorty'); field_ii = 3;
                elseif strcmpi(ColumnProperties{jj}.Field, 'u'); field_ii = 1;
                elseif strcmpi(ColumnProperties{jj}.Field, 'w'); field_ii = 2;
                else error("Unrecognised data type/Field for lab data");
                end
            end
    end

    %% Load and plot data for each timestep
    for ii=1:n_times
        switch lower(ColumnProperties{jj}.Type)
            case 'model'
                data = get_spins_data(var, ColumnProperties{jj}.Times(ii));
                % TODO: Consider efficiency of including xinds and z inds here
                if isfield(ColumnProperties{jj}, "FGType")
                    if strcmpi(ColumnProperties{jj}.FGType, "quiver")
                        error("This needs efficiency fixes before being usable, be careful of memory")
                        data_FG = get_spins_data("u", ColumnProperties{jj}.Times(ii))+ (1i*get_spins_data("w", ColumnProperties{jj}.Times(ii)));
                    else
                        data_FG = get_spins_data(ColumnProperties{jj}.FGType, ColumnProperties{jj}.Times(ii));
                    end
                end

            case 'model_diff'
                data = get_spins_data(var, ColumnProperties{jj}.Times(ii));
                % TODO: Consider efficiency of including xinds and z inds here
                prevDir = pwd;
                cd(orig_dir)
                cd(ColumnProperties{jj}.ReferenceDirectory)
                ref_data = get_spins_data(var, ColumnProperties{jj}.RefTimes(ii));
                cd(prevDir);
                data = data-ref_data;

                if isfield(ColumnProperties{jj}, "FGType")
                    if strcmpi(ColumnProperties{jj}.FGType, "quiver")
                        error("This needs efficiency fixes before being usable, be careful of memory")
                        data_FG = get_spins_data("u", ColumnProperties{jj}.Times(ii))+ (1i*get_spins_data("w", ColumnProperties{jj}.Times(ii)));
                    else
                        data_FG = get_spins_data(ColumnProperties{jj}.FGType, ColumnProperties{jj}.Times(ii));
                    end
                end

            case 'lab'
                if n_dirs == 1
                    fnm_ii = strrep(fname, wildcrd, sprintf(sprintf_fmt,ColumnProperties{jj}.Times(ii)));
                    im = dfiread(fnm_ii); % read .dfi file
                    data = im.cdata(:, :, field_ii);
                 %   data = imgaussfilt(data, 15, 'FilterSize', [25 25]); % filter to smooth image (and thus the detected edges)
                else
                    data = get_combined_im(ColumnProperties{jj}.DirectoryName, fname_base, wildcrd, X, Z, ColumnProperties{jj}.Times(ii));
                end

                %TODO: Consider adding KE etc functionality

                if isfield(ColumnProperties{jj}, "FGType")
                    if strcmpi(ColumnProperties{jj}.FGType, "quiver")
                        fnm_ii = strrep(fname{kk}, wildcrd, sprintf(sprintf_fmt,ColumnProperties{jj}.Times(ii))); % TODO: Set fname independently, sort kk part
                        im = dfiread(fnm_ii); % read .dfi file
                        data_FG = im.cdata(:, :, 1)+(1i.*im.cdata(:, :, 2));
                    else
                        data_FG = im.cdata(:, :, 3); % NOTE limited functionality here
                    end
                end

            otherwise
                error('DATA TYPE NOT KNOWN');
        end

        %PLOTTING BITS HERE
        pcolor(ax_handles{jj}(ii), x, z, data); shading(ax_handles{jj}(ii),'flat')
        axes(ax_handles{jj}(ii));

        clim(ax_handles{jj}(ii), c_range);
        try
            clrmap = cmap_dict(ColumnProperties{jj}.Field);
            clrmap = clrmap{1};
        catch
            clrmap = @() cmocean('amp');
            clab_dict(ColumnProperties{jj}.Field) = ColumnProperties{jj}.FieldLabel;
        end

        colormap(ax_handles{jj}(ii), clrmap());

        if isfield(ColumnProperties{jj}, "FGType")
            hold(ax_handles{jj}(ii), 'on');
            if strcmpi(ColumnProperties{jj}.FGType, "quiver")
                quiver(ax_handles{jj}(ii), x, z, real(data_FG), imag(data_FG));
                % TODO: make the quiver actually functional, add quiver
                % reference size
                q_scale = 1; dn = 8;
                u = data_FG(1:dn:size(x, 1), 1:dn:size(z, 1));

                vekLeg('southwest', q_scale, .1, 'k');

                vekplot2(x(1:dn:size(x, 1)), z(1:dn:size(z,1)), real(u), imag(u), q_scale, 'k')

            else
                % Plot the rho_diff contours
                for nn = 1:length(ColumnProperties{jj}.contourlevels)
                    [cont_x, cont_y] = find_contour(x, z, data_FG, ColumnProperties{jj}.contourlevels(nn));
                    if ~isempty(cont_x)
                        plot(ax_handles{jj}(ii), cont_x, cont_y, '-', 'Color', [.4 .4 .4], 'LineWidth', .5);
                    end
                end

            end
        end

        %% Do formatting for each axis
        daspect(ax_handles{jj}(ii), [1 1 1]); % TODO: Optional set daspect
        %here
        if ii == n_times
            xlabel(ax_handles{jj}(ii), '$x$ (m)');
        else
            xticklabels(ax_handles{jj}(ii), []);
        end
        xlim(ax_handles{jj}(ii), ColumnProperties{jj}.xlimits);
        if isempty(ylims)
            ylim(ax_handles{jj}(ii), 'tight');
        else
            ylim(ax_handles{jj}(ii), ylims);
        end

        if jj ~= 1
            yticklabels(ax_handles{jj}(ii), []);
        end
        box(ax_handles{jj}(ii), 'off');

        % Add Time stamp (needs proper implementation)
        %text(xlimits(1)*.1 + xlimits(2)*.9, -0.25, ['t = ', num2str(actual_times(actual_otpt_nums == ii)),' s'], 'FontSize', 14); % Writes the time of each plot
        ntitle(subplot_labels(n_times.*(jj-1) +ii  , 2), 'location', 'southeast');

    end

    if any(jj == labelled_columns) % Development note, it would improve ntitle placement for this to be done before ntitle
        c = colorbar(ax_handles{jj}(ii));
        cbar_label = clab_dict(ColumnProperties{jj}.Field);
        if strcmpi(ColumnProperties{jj}.Type, 'model_diff')
            cbar_label = "$\Delta$"+cbar_label;
            cbar_label = replace(cbar_label, "$$", "");
        end
        ylabel(c, cbar_label);
        c.Layout.Tile = 'north';
    end

    if jj == 1
        ylabel(tlo, '$z$ (m)')
    end
    cd(orig_dir);

end

figure_print_format(gcf);
end

% TODO: Set up  some kind of vertical (but not horizontal) padding to match
% columns when z labels removed

%{

%% Pre-allocate the axes array
% Sort out timings
[actual_times, actual_otpt_nums] = get_output_times(false);
actual_times = round(actual_times,1);
times = round(ColumnProperties.Times, 1);
%iis = ColumnProperties.Times;%actual_otpt_nums(any(actual_times == round(ColumnProperties.Times, 2), 2));
% for i = 1:length(times)
%     iis(i) = actual_otpt_nums(actual_times == times(i));
% end
iis = times;

%% Start plotting
for i=1:n_times
    %% Draw on slope, and outside
    hold(s(i), 'on')
    plot(s(i), x(:, 1), z(:, 1), 'k-','LineWidth', 1 );
    plot(s(i), x(:, end), z(:, end), 'k-', 'LineWidth', 1);
    drawnow


a la
%% TODO: Efficiency Crop x and z grids
xlimits = ColumnProperties.x1;
xinds = find(x(:, 1)>xlimits(1) & x(:, 1)<xlimits(2));
x = x(xinds, :);
z_midline = z(params.Nx/2,:); % Take a profile at the mid-tank before cropping
z = z(xinds, :);
%}

