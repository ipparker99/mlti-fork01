%% flat_top_validation.m
% Validate the semi-analytical ForwardModel against a COMSOL simulation for
% a gold film on a YSZ substrate (iso/iso = isotropic film / isotropic
% substrate), heated by a Gaussian beam (sx, sy = 2 um).
%
% Compares phase lag and amplitude of the surface temperature response vs.
% radial distance from the heating spot, at five modulation frequencies.
%
% Requires: true_params.mat, isoisoex_COMSOL_output.mat, ForwardModel class,
%           get_val helper.

clear; clc; close all

%% ---- Material parameters -------------------------------------------------
T = 500;    % temperature at which to evaluate the polynomial property fits [K]

% Polynomial fits of thermophysical properties vs. temperature
true_params = load("true_params.mat");

% Gold film: log conductivity, log volumetric heat capacity (c*rho),
% log thermal expansion-free params. Reshaped to 1x1xN so they can
% broadcast against frequency (dim 5) later.
lnkf = reshape(log(polyval(true_params.gold_film.k, T)), 1, 1, []);
lnCf = reshape(log(polyval(true_params.gold_film.c, T)) ...
             + log(polyval(true_params.gold_film.rho, T)), 1, 1, []);
lnaf = log(true_params.gold_film.alpha);   % film absorption coefficient (assumed)
lnhf = log(true_params.gold_film.h);       % film thickness (assumed)

% YSZ substrate (same quantities; no thickness, treated as semi-infinite)
lnks = log(polyval(true_params.YSZ.k, T));
lnCs = log(polyval(true_params.YSZ.c, T)) ...
     + log(polyval(true_params.YSZ.rho, T));
lnas = log(true_params.YSZ.alpha);

% Interface parameters. Inputs are in logit/log space, so -inf means 0.
logitR = -inf;  % R = 0 (phase is independent of R)
lnRth  = -inf;  % thermal boundary resistance Rth = 0

%% ---- Beam, power, and frequency ------------------------------------------
sx = 2;                         % beam size in x [um]
sy = 2;                         % beam size in y [um]
P  = 1000;                      % heating power (arbitrary units; amplitude scales linearly)
f  = reshape(10.^(-5:-1), 1,1,1,1,[]);  % modulation frequencies, 10 Hz ... 100 kHz
                                        % (units are MHz; stored along dim 5)

%% ---- Computational domain size -------------------------------------------
% Thermal diffusivity D = k/C [mm^2/s] and thermal diffusion length
% L = sqrt(D/(pi*f)) [um, since f is in MHz].
Df = exp(get_val(lnkf) - get_val(lnCf));   % film diffusivity
Ds = exp(get_val(lnks) - get_val(lnCs));   % substrate diffusivity
Lthf = sqrt(reshape(Df,1,1,[]) ./ pi ./ reshape(f,1,1,1,1,[]));  % film diffusion length [um]
Lths = sqrt(reshape(Ds,1,1,[]) ./ pi ./ reshape(f,1,1,1,1,[]));  % substrate diffusion length [um]

% Domain half-width: at least 100 um, and at least 2 diffusion lengths so the
% solution has decayed at the boundary at every frequency.
x_max = max(100, 2*Lths);

Nx = 160;   % number of grid/quadrature points per dimension

%% ---- Probe locations -----------------------------------------------------
% Probe points along the diagonal x = y, from the beam center out to 30 um
% in each coordinate. Radial distance is therefore sqrt(2)*xprobe.
xprobe = linspace(0, 30, 101);
Xprobe = [xprobe(:), xprobe(:)];    % [N x 2] list of [x, y] points

%% ---- Run forward model ---------------------------------------------------
% ForwardModel("iso","iso",true): film/substrate conductivity types and a
% third flag (TODO: document what 'true' enables).
fm = ForwardModel("iso", "iso", true, true);

% Film args:      {k_in-plane}, {k_cross-plane (empty = isotropic)}, C, a, R, h
% Substrate args: {k}, {}, C, a, R, [] (no thickness)
% Remaining:      Rth, sx^2, sy^2, (0 = beam offset, assumed), P, f, x_max, Nx, probe points
% Output T0tilde: complex temperature amplitude at each probe point and frequency.
T0tilde = fm.solve( ...
    {lnkf}, {}, lnCf, lnaf, logitR, lnhf, ...
    {lnks}, {}, lnCs, lnas, logitR, [], ...
    lnRth, sx^2, sy^2, 0, P, f, x_max, Nx, Xprobe);

%% ---- Load COMSOL reference -----------------------------------------------
colors = colororder;
COMSOL = load("isoisoex_COMSOL_output.mat");
% COMSOL.T0tilde dims (assumed): [r, ?, ?, frequency]. Column 3 of dim 2 is
% selected and every 4th frequency sample (1:4:end) is taken to match the
% five frequencies used above. TODO: document what dim 2 represents.

%% ---- Plot ----------------------------------------------------------------
tiledlayout(2,1,"TileSpacing","tight","Padding","tight");

% Top panel: phase lag vs. radial distance
nexttile; hold on;
plot(COMSOL.r, unwrap(angle(squeeze(COMSOL.T0tilde(:,3,1,1:4:end)))), ...
    Color=colors(1,:), LineWidth=1.5)
plot(sqrt(Xprobe(:,1).^2 + Xprobe(:,2).^2), unwrap(squeeze(angle(T0tilde))), ...
    "--", Color=colors(2,:), LineWidth=1.5)
xlim([0,30])
xline([5,10,20])   % reference radii
ylabel("Phase Lag [rad]", Interpreter="latex")
% Frequency labels placed by hand next to each curve
text(21,  0.04, "$f=10$ Hz",    Interpreter="latex", Rotation=-1,  FontSize=8)
text(21, -0.55, "$f=100$ Hz",   Interpreter="latex", Rotation=-4,  FontSize=8)
text(21, -1.06, "$f=1$ kHz",    Interpreter="latex", Rotation=-12, FontSize=8)
text(21, -2.04, "$f=10$ kHz",   Interpreter="latex", Rotation=-22, FontSize=8)
text(21, -3.6,  "$f=100$ kHz",  Interpreter="latex", Rotation=-35, FontSize=8)
ylim([-5,0.3])

% Bottom panel: amplitude vs. radial distance (log scale)
nexttile; hold on;
plt1 = plot(COMSOL.r, unwrap(abs(squeeze(COMSOL.T0tilde(:,3,1,1:4:end)))), ...
    Color=colors(1,:));
% Factor of 2 on the model amplitude: TODO document the convention
% (e.g. complex amplitude vs. peak amplitude)
plt2 = plot(sqrt(Xprobe(:,1).^2 + Xprobe(:,2).^2), unwrap(squeeze(2*abs(T0tilde))), ...
    "--", Color=colors(2,:));
xlim([0,30])
yscale log
xline([5,10,20])

% Single shared legend above both panels (one handle per data source)
lgd = legend([plt1(1), plt2(1)], ["COMSOL", "Forward Model"], ...
    Interpreter="latex", Orientation="horizontal");
lgd.Layout.Tile = 'north';
ylabel("Amplitude [K]", Interpreter="latex")
xlabel("$\left\|  [x,y] \right\|$ [micron]", Interpreter="latex")
text(21, 2.4,    "$f=10$ Hz",   Interpreter="latex", Rotation=-5,    FontSize=8)
text(21, 0.75,   "$f=100$ Hz",  Interpreter="latex", Rotation=-7,    FontSize=8)
text(21, .3,     "$f=1$ kHz",   Interpreter="latex", Rotation=-8.5,  FontSize=8)
text(21, 4.5e-2, "$f=10$ kHz",  Interpreter="latex", Rotation=-19,   FontSize=8)
text(21, 1.25e-3,"$f=100$ kHz", Interpreter="latex", Rotation=-32.5, FontSize=8)
ylim([10^-4,1e1])

% Figure size for the paper/report (4 x 6 inches)
fig = gcf;
fig.Units = 'inches';
fig.Position = [1 1 4 6];
