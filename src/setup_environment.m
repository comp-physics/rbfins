function [doPlot, isCI, isTest, Nt] = setup_environment(cfg, scriptDir)
  %SETUP_ENVIRONMENT Set up environment and dependencies for simulation
  %
  % This function handles:
  % - CI/test environment detection
  % - Plotting configuration
  % - Time step configuration (reduced for CI/testing)
  % - Random seed setup for reproducibility
  % - DistMesh library availability
  %
  % INPUTS:
  %   cfg       - Configuration structure from config()
  %   scriptDir - Directory where main script is located
  %
  % OUTPUTS:
  %   doPlot - Boolean indicating if plotting should be enabled
  %   isCI   - Boolean indicating if running in CI environment
  %   isTest - Boolean indicating if running in test environment
  %   Nt     - Number of time steps (reduced for CI/testing)

  % Check if running in CI environment or headless mode
  isCI = strcmpi(getenv('CI'), 'true');
  isTest = strcmpi(getenv('MATLAB_TEST'), 'true');

  % Completely disable plotting for CI/test environments
  doPlot = ~isCI && ~isTest;

  if ~doPlot
    % Aggressively disable all graphics for tests/CI
    set(0, 'DefaultFigureVisible', 'off');
    fprintf('Plotting completely disabled for testing/CI\n');
  else
    % Only check display if we might want to plot
    try
      % Try to create a figure to test if display is available
      f = figure('Visible', 'off');
      close(f);
    catch
      doPlot = false;
    end
  end

  % Set random seed for DistMesh reproducibility (DistMesh uses rand() for rejection method)
  if isfield(cfg.simulation, 'random_seed') && ~isempty(cfg.simulation.random_seed)
    rng(cfg.simulation.random_seed);
    fprintf('Random seed set to %d for DistMesh reproducibility\n', cfg.simulation.random_seed);
  end

  % Ensure DistMesh library is available
  if ~exist('distmesh2d', 'file')
    % Try to add distmesh from lib directory
    distmeshPath = fullfile(scriptDir, 'lib', 'distmesh');
    if exist(distmeshPath, 'dir')
      addpath(distmeshPath);
    else
      error('distmesh library not found. Please run setup_paths() or add lib/distmesh to your path manually.');
    end
  end

  % Configure number of time steps based on environment and simulation mode
  if cfg.simulation.use_end_time
    % Time-based simulation: calculate Nt from end_time and time_step
    end_time = cfg.simulation.end_time;
    if isCI || isTest
      end_time = cfg.simulation.end_time_ci; % Reduced time for fast CI testing
    end
    Nt = ceil(end_time / cfg.simulation.time_step);
    fprintf('Time-based simulation: end_time=%.3f, dt=%.3e -> Nt=%d steps\n', ...
            end_time, cfg.simulation.time_step, Nt);
  else
    % Step-based simulation: use traditional num_time_steps
    Nt = cfg.simulation.num_time_steps;
    if isCI || isTest
      Nt = cfg.simulation.num_time_steps_ci; % Reduced steps for fast CI testing
    end
    fprintf('Step-based simulation: Nt=%d steps, dt=%.3e -> end_time=%.3f\n', ...
            Nt, cfg.simulation.time_step, Nt * cfg.simulation.time_step);
  end

end
