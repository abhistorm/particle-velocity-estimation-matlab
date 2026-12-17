% Particle Velocity Estimation - MATLAB Laboratory Research
% Dry Powder Inhaler (DPI) spray particle velocity estimation.
% Synthetic demonstration data only; replace load_synthetic_spray() with
% laboratory velocity-meter / high-speed camera exports for real analysis.
clear; clc; close all;
rng(42);
diameter_um = logspace(log10(1), log10(100), 200);   % particle diameter, microns
diameter_m  = diameter_um * 1e-6;
rho_p = 1300; rho_air = 1.2; mu = 1.85e-5; g = 9.81;
vt = (rho_p - rho_air) .* g .* diameter_m.^2 ./ (18*mu);  % Stokes terminal velocity
tau = rho_p .* diameter_m.^2 ./ (18*mu);                  % drag relaxation time
figure; loglog(diameter_um, vt, 'LineWidth', 1.5); grid on;
xlabel('Particle diameter (\mum)'); ylabel('Terminal velocity (m/s)');
title('Stokes terminal velocity vs particle diameter (synthetic model)');
% Time-of-flight velocity-meter estimate
distance_m = 0.05; transit_s = 0.0025;
v_tof = distance_m / transit_s;
fprintf('Time-of-flight velocity: %.2f m/s\n', v_tof);
% Kalman filter smoothing of noisy velocity-meter readings (synthetic)
true_v = 20 + 2*sin(linspace(0,4*pi,200));
measured = true_v + 0.8*randn(size(true_v));
x = measured(1); P = 1; Q = 0.01; R = 0.64; est = zeros(size(measured));
for k = 1:numel(measured)
    P = P + Q; K = P/(P+R); x = x + K*(measured(k)-x); P = (1-K)*P; est(k) = x;
end
figure; plot(true_v,'LineWidth',1.5); hold on; plot(measured,'.'); plot(est,'LineWidth',1.5);
legend('True (synthetic)','Velocity-meter readings','Kalman estimate'); grid on;
xlabel('Sample'); ylabel('Velocity (m/s)');
title('Kalman-filtered particle velocity (synthetic data)');
fprintf('Kalman RMSE vs synthetic truth: %.3f m/s\n', sqrt(mean((est-true_v).^2)));
