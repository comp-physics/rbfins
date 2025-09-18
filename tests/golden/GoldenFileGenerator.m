classdef GoldenFileGenerator
  % GOLDENFILEGENERATOR Utility class for generating golden reference files
  %
  % This class provides static methods to generate golden files for any geometry
  % without code duplication.

  methods (Static)

    function generateGoldenFile(geometryType, particleMode)
      % Generate a golden file for the specified geometry and particle mode
      %
      % Parameters:
      %   geometryType   - String: 'cylinder', 'ellipse', 'rectangle', or 'airfoil'
      %   particleMode   - String: 'tracer' (default) or 'stokes'
      
      if nargin < 2
        particleMode = 'tracer';
      end

      fprintf('=== Creating %s %s Golden File ===\n', upper(geometryType), upper(particleMode));

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      % Store parameters before simulation (simulate may clear variables)
      geomType = geometryType;
      partMode = particleMode;

      % Load config for metadata first
      % Store geometry type before simulate clears variables
      geometryType = geomType;
      particleMode = partMode;

      cfg = config(geometryType);
      
      % Configure particle mode
      cfg.tracers.dynamics = particleMode;
      if strcmpi(particleMode, 'stokes')
        cfg.tracers.num_particles_ci = 20;  % Fewer Stokes particles for faster testing
        cfg.simulation.num_time_steps_ci = 10;  % Shorter simulation for Stokes
        cfg.simulation.time_step = 0.01;    % Appropriate time step
        fprintf('Configured for Stokes particles: %d particles, %d steps\n', ...
                cfg.tracers.num_particles_ci, cfg.simulation.num_time_steps_ci);
      else
        cfg.tracers.num_particles_ci = 30;  % Standard tracer count
        cfg.simulation.num_time_steps_ci = 20;  % Standard steps
        fprintf('Configured for tracer particles: %d particles, %d steps\n', ...
                cfg.tracers.num_particles_ci, cfg.simulation.num_time_steps_ci);
      end
      
      % Save config for simulate to use
      save('temp_golden_config.mat', 'cfg');
      setenv('LOAD_CFG_FILE', 'temp_golden_config.mat');

      % Run the simulation
      fprintf('Running %s %s simulation...\n', geometryType, particleMode);
      simulate;

      % Restore variables that may have been cleared by simulate
      geometryType = geomType;
      particleMode = partMode;
      cfg = load('temp_golden_config.mat', 'cfg');
      cfg = cfg.cfg;

      % Extract the final state
      % Ensure variables exist from simulate script
      if ~exist('xy1', 'var') || ~exist('W', 'var')
        error('Required variables xy1 and W not found after simulation');
      end
      n = size(xy1, 1);
      U = W(1:n, end);
      V = W(n + 1:end, end);

      fprintf('Extracting simulation results...\n');
      fprintf('  Number of nodes: %d\n', n);
      fprintf('  Max |U|: %.6f\n', max(abs(U)));
      fprintf('  Max |V|: %.6f\n', max(abs(V)));
      
      % Extract tracer data if available
      tracers_final = [];
      tracer_vel_final = [];
      if exist('tracers', 'var') && ~isempty(tracers)
        tracers_final = tracers;
        fprintf('  Number of tracers: %d\n', size(tracers_final, 1));
        if strcmpi(particleMode, 'stokes') && exist('tracer_vel', 'var') && ~isempty(tracer_vel)
          tracer_vel_final = tracer_vel;
          fprintf('  Max tracer velocity: %.6f\n', max(sqrt(sum(tracer_vel_final.^2, 2))));
        end
      end

      % Sort nodes for reproducible ordering
      [~, idx] = sortrows(xy1, [1, 2]);
      xy1_sorted = xy1(idx, :);
      U_sorted = U(idx);
      V_sorted = V(idx);

      % Create metadata
      meta.algorithm = sprintf('RBF-FD Navier-Stokes %s flow with %s particles', geometryType, particleMode);
      meta.geometry_type = cfg.geometry.type;
      meta.particle_mode = particleMode;
      meta.reynolds_number = cfg.simulation.reynolds_number;
      meta.time_step = cfg.simulation.time_step;
      meta.num_time_steps = cfg.simulation.num_time_steps_ci;
      meta.random_seed = cfg.simulation.random_seed;
      
      % Add particle-specific metadata
      meta.tracers_enable = cfg.tracers.enable;
      meta.tracers_dynamics = cfg.tracers.dynamics;
      if strcmpi(particleMode, 'stokes')
        meta.rho_f = cfg.tracers.rho_f;
        meta.rho_p = cfg.tracers.rho_p;
        meta.diameter = cfg.tracers.diameter;
        meta.gravity_enable = cfg.tracers.gravity_enable;
        if cfg.tracers.gravity_enable
          meta.gravity = cfg.tracers.g;
        end
        meta.vel_init = cfg.tracers.vel_init;
      end

      % Add geometry-specific metadata
      switch geometryType
        case 'cylinder'
          meta.obstacle_radius = cfg.geometry.obstacle_radius;
        case 'ellipse'
          meta.ellipse_a = cfg.geometry.ellipse_a;
          meta.ellipse_b = cfg.geometry.ellipse_b;
        case 'rectangle'
          meta.rect_width = cfg.geometry.rect_width;
          meta.rect_height = cfg.geometry.rect_height;
          meta.rect_x_center = cfg.geometry.rect_x_center;
          meta.rect_y_center = cfg.geometry.rect_y_center;
        case 'airfoil'
          meta.naca_digits = cfg.geometry.naca_digits;
          meta.chord_length = cfg.geometry.chord_length;
          meta.angle_of_attack = cfg.geometry.angle_of_attack;
          meta.airfoil_x_center = cfg.geometry.airfoil_x_center;
          meta.airfoil_y_center = cfg.geometry.airfoil_y_center;
        case 'multi'
          meta.num_obstacles = length(cfg.geometry.obstacles);
          for i = 1:meta.num_obstacles
            obs = cfg.geometry.obstacles(i);
            meta.(sprintf('obstacle_%d_type', i)) = obs.type;
            meta.(sprintf('obstacle_%d_center', i)) = obs.center;
            if strcmp(obs.type, 'cylinder')
              meta.(sprintf('obstacle_%d_radius', i)) = obs.params.radius;
            elseif strcmp(obs.type, 'ellipse')
              meta.(sprintf('obstacle_%d_a', i)) = obs.params.a;
              meta.(sprintf('obstacle_%d_b', i)) = obs.params.b;
            end
          end
      end

      meta.domain_size = [cfg.domain.x_min, cfg.domain.x_max, cfg.domain.y_min, cfg.domain.y_max];
      meta.timestamp = char(datetime('now'));
      meta.matlab_version = version;

      % Create golden data structure
      gold.xy1 = xy1_sorted;
      gold.U = U_sorted;
      gold.V = V_sorted;
      gold.meta = meta;
      
      % Add tracer data if available
      if ~isempty(tracers_final)
        gold.tracers_final = tracers_final;
        if ~isempty(tracer_vel_final)
          gold.tracer_vel_final = tracer_vel_final;
        end
      end

      % Save golden file
      outDir = fullfile('tests', 'golden');
      if ~exist(outDir, 'dir')
        mkdir(outDir);
      end

      outFile = fullfile(outDir, sprintf('%s_%s_Re%d_Nt%d_dt%g_seed%d.mat', ...
                                         geometryType, particleMode, meta.reynolds_number, meta.num_time_steps, ...
                                         meta.time_step, meta.random_seed));

      save(outFile, 'gold', '-v7');
      
      % Clean up temporary file
      if exist('temp_golden_config.mat', 'file')
        delete('temp_golden_config.mat');
      end

      fprintf('=== %s %s Golden File Created Successfully ===\n', upper(geometryType), upper(particleMode));
      fprintf('  File: %s\n', outFile);
      fprintf('  Nodes: %d\n', length(gold.U));
      fprintf('  Max |U|: %.6f\n', max(abs(gold.U)));
      fprintf('  Max |V|: %.6f\n', max(abs(gold.V)));
      fprintf('  Mean U: %.6f\n', mean(gold.U));
      fprintf('  Mean V: %.6f\n', mean(gold.V));
      if ~isempty(tracers_final)
        fprintf('  Tracers: %d\n', size(tracers_final, 1));
        if ~isempty(tracer_vel_final)
          fprintf('  Max tracer vel: %.6f\n', max(sqrt(sum(tracer_vel_final.^2, 2))));
        end
      end
    end

    function generateAllGoldenFiles()
      % generateAllGoldenFiles Generates golden files for all supported geometries and particle modes
      fprintf('=== GENERATING ALL GOLDEN FILES ===\n');
      setup_paths(); % Ensure paths are set for all calls

      geometries = {'cylinder', 'ellipse', 'rectangle', 'airfoil', 'multi'};
      particleModes = {'tracer', 'stokes'};

      for i = 1:length(geometries)
        for j = 1:length(particleModes)
          try
            GoldenFileGenerator.generateGoldenFile(geometries{i}, particleModes{j});
          catch ME
            fprintf('[ERROR] Failed to generate %s %s golden file: %s\n', geometries{i}, particleModes{j}, ME.message);
          end
          % Clear variables for next iteration
          clear xy1 W U V xy1_sorted U_sorted V_sorted meta gold tracers tracer_vel tracers_final tracer_vel_final;
        end
      end
      fprintf('=== ALL GOLDEN FILES GENERATION COMPLETE ===\n');
    end

  end
end
