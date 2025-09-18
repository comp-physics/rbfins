%% Example: One-way Stokes Drag Particle Simulation
% This script demonstrates the new Stokes particle functionality
% which implements one-way coupling with drag and optional gravity.

clear; clc;

% Add required paths
addpath('src'); 
addpath('src/geometry');

%% Configure Stokes Particles
cfg = config('cylinder');

% Enable Stokes particle dynamics (default is 'massless')
cfg.tracers.dynamics = 'stokes';

% Particle properties (dimensionless)
cfg.tracers.rho_f = 1.0;        % Fluid density
cfg.tracers.rho_p = 1000.0;     % Particle density (heavy particles)
cfg.tracers.diameter = 1e-3;    % Particle diameter

% Initial particle velocity
cfg.tracers.vel_init = 'fluid'; % 'fluid' or 'zero'

% Optional gravity/buoyancy (disabled by default)
cfg.tracers.gravity_enable = false;
cfg.tracers.g = [0, -0.1];      % Gravitational acceleration (if enabled)

% Simulation parameters
cfg.tracers.num_particles = 100;
cfg.simulation.num_time_steps = 50;
cfg.simulation.time_step = 0.01;

% Visualization
cfg.visualization.live_enable = true;
cfg.visualization.live_frequency = 10;

%% Display Stokes Parameters
nu = cfg.simulation.viscosity;
rho_f = cfg.tracers.rho_f;
rho_p = cfg.tracers.rho_p;
dp = cfg.tracers.diameter;
mu = nu * rho_f;
tau_p = (rho_p * dp^2) / (18 * mu);

fprintf('=== Stokes Particle Parameters ===\n');
fprintf('Particle dynamics: %s\n', cfg.tracers.dynamics);
fprintf('Reynolds number: %.0f\n', 1/nu);
fprintf('Particle density ratio ρ_p/ρ_f: %.1f\n', rho_p/rho_f);
fprintf('Particle diameter: %.3e\n', dp);
fprintf('Response time τ_p: %.3e\n', tau_p);
fprintf('Time step dt: %.3e\n', cfg.simulation.time_step);
fprintf('Stokes number St = τ_p/dt: %.2f\n', tau_p/cfg.simulation.time_step);

if cfg.tracers.gravity_enable
    fprintf('Gravity: [%.3f, %.3f]\n', cfg.tracers.g(1), cfg.tracers.g(2));
    fprintf('Buoyancy factor (1-ρ_f/ρ_p): %.3f\n', 1 - rho_f/rho_p);
else
    fprintf('Gravity: disabled\n');
end
fprintf('===================================\n\n');

%% Run Simulation
fprintf('Running Stokes particle simulation...\n');
fprintf('- Particles will have their own velocity that relaxes toward fluid velocity\n');
fprintf('- Drag force: F = 3πμd(u-V) where u=fluid velocity, V=particle velocity\n');
fprintf('- Particle equation: dV/dt = (u-V)/τ_p + (1-ρ_f/ρ_p)g\n\n');

% Save configuration and run
save('stokes_config.mat', 'cfg');
setenv('LOAD_CFG_FILE', 'stokes_config.mat');

% Run the simulation
simulate;

% Clean up
delete('stokes_config.mat');

fprintf('\n=== Simulation Complete ===\n');
fprintf('The visualization shows Stokes particles colored by their velocity magnitude.\n');
fprintf('Compare this to massless tracers by setting cfg.tracers.dynamics = ''massless''.\n');
