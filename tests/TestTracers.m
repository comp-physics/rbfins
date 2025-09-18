classdef TestTracers < matlab.unittest.TestCase
  % TESTTRACERS Test tracer particle functionality
  %
  % This class tests the tracer particle system including:
  % - Seeding outside obstacles
  % - Different interpolation methods (tri_bary, scattered, idw)
  % - Periodic vs non-periodic boundary conditions
  % - Golden file validation for consistency

  properties (Constant)
    % Test tolerances
    XY_TOL = 1e-2       % Tolerance for tracer position matching
    REL_TOL = 1e-2      % Relative tolerance for tracer comparison
    ABS_TOL = 1e-2      % Absolute tolerance for tracer comparison
  end

  methods (Static)

    function goldenFile = getGoldenFilePath()
      % Get the path to the golden reference file for tracers
      goldenFile = fullfile(fileparts(mfilename('fullpath')), 'golden', ...
                            'cylinder_tracer_Re100_Nt20_dt0.01_seed42.mat');
    end

  end

  methods (Test)

    function testTracerSeeding(testCase)
      % Test that tracers are seeded correctly outside obstacles

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      % Load config and build geometry
      cfg = config('cylinder');
      cfg.tracers.enable = true;
      cfg.tracers.num_particles_ci = 50;

      G = build_geometry(cfg);

      % Seed tracers
      tracers = seed_tracers(cfg, G, true, true);

      % Verify tracers are outside obstacle
      distances = G.fd_obs(tracers);
      testCase.verifyTrue(all(distances >= 0), ...
                          'All tracers should be seeded outside obstacles');

      % Verify correct number of tracers
      testCase.verifyEqual(size(tracers, 1), cfg.tracers.num_particles_ci, ...
                           'Should seed the correct number of tracers');
    end

    function testInterpolationMethods(testCase)
      % Test different interpolation methods produce reasonable results

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      methods = {'tri_bary', 'scattered', 'idw'};
      results = cell(length(methods), 1);

      % Store testCase reference to avoid clearing issues
      tc = testCase;

      for method_idx = 1:length(methods)
        % Load config fresh for each test
        cfg = config('cylinder');
        cfg.tracers.enable = true;
        cfg.tracers.num_particles_ci = 20;
        cfg.simulation.num_time_steps_ci = 3;
        cfg.tracers.interp_method = methods{method_idx};

        % Run short simulation in try-catch to protect variables
        try
          % Run simulation and capture results immediately
          simulate;

          % Store results (tracers should exist in workspace after simulate)
          if exist('tracers', 'var')
            results{method_idx} = tracers;
          else
            results{method_idx} = MException('TestTracers:NoTracers', 'Tracers not found after simulation');
          end

        catch ME
          % Store error for later verification
          results{method_idx} = ME;
        end
      end

      % Verify all methods produced results (after all simulations complete)
      for method_idx = 1:length(methods)
        if isa(results{method_idx}, 'MException')
          tc.verifyFail(sprintf('Simulation failed with %s method: %s', methods{method_idx}, results{method_idx}.message));
        else
          tc.verifyTrue(~isempty(results{method_idx}), ...
                        sprintf('%s method should produce tracer results', methods{method_idx}));
        end
      end
    end

    function testPeriodicBoundaries(testCase)
      % Test periodic vs non-periodic boundary conditions

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      % Store testCase reference to avoid clearing issues
      tc = testCase;

      % Test periodic boundaries
      cfg = config('cylinder');
      cfg.tracers.enable = true;
      cfg.tracers.num_particles_ci = 30;
      cfg.tracers.periodic = true;
      cfg.simulation.num_time_steps_ci = 5;

      periodic_tracers = [];
      nonperiodic_tracers = [];

      try
        simulate;
        if exist('tracers', 'var')
          periodic_tracers = tracers;
        end
      catch ME
        tc.verifyFail(sprintf('Periodic simulation failed: %s', ME.message));
        return
      end

      % Test non-periodic boundaries
      cfg = config('cylinder');  % Reload config
      cfg.tracers.enable = true;
      cfg.tracers.num_particles_ci = 30;
      cfg.tracers.periodic = false;
      cfg.simulation.num_time_steps_ci = 5;

      try
        simulate;
        if exist('tracers', 'var')
          nonperiodic_tracers = tracers;
        end
      catch ME
        tc.verifyFail(sprintf('Non-periodic simulation failed: %s', ME.message));
        return
      end

      % Verify both modes produced results
      tc.verifyTrue(~isempty(periodic_tracers), ...
                    'Periodic mode should produce tracer results');
      tc.verifyTrue(~isempty(nonperiodic_tracers), ...
                    'Non-periodic mode should produce tracer results');

      % Periodic mode should preserve more particles (no removal)
      tc.verifyGreaterThanOrEqual(size(periodic_tracers, 1), size(nonperiodic_tracers, 1), ...
                                  'Periodic mode should preserve at least as many particles as non-periodic mode');
    end

    function testMatchesGolden(testCase)
      % Test that tracer system matches golden reference

      goldenFile = TestTracers.getGoldenFilePath();

      if ~exist(goldenFile, 'file')
        testCase.assumeFail(sprintf('Golden file not found: %s', goldenFile));
      end

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      % Store testCase reference to avoid clearing issues
      tc = testCase;

      % Load golden reference
      golden = load(goldenFile);
      
      % Verify golden file structure
      tc.verifyTrue(isfield(golden, 'gold'), 'Golden file should contain gold structure');
      gold = golden.gold;

      % Run simulation with same parameters as golden file
      cfg = config('cylinder');
      cfg.tracers.enable = true;
      cfg.tracers.dynamics = 'tracer';     % Explicitly set tracer mode
      cfg.tracers.num_particles_ci = 30;   % Match golden file (30 tracers)
      cfg.tracers.interp_method = 'tri_bary';
      cfg.tracers.periodic = true;
      cfg.simulation.num_time_steps_ci = 20; % Match golden file (20 steps)

      simulate;

      % Verify tracers exist after simulation
      if ~exist('tracers', 'var')
        tc.verifyFail('Tracers not found after simulation');
        return
      end

      % Compare final tracer positions
      tc.verifySize(tracers, size(gold.tracers_final), ...
                    'Tracer array should have same size as golden reference');

      % Compare positions with tolerance
      diff = abs(tracers - gold.tracers_final);
      max_diff = max(diff(:));

      tc.verifyLessThanOrEqual(max_diff, tc.XY_TOL, ...
                               sprintf('Maximum tracer position difference (%.6f) should be within tolerance (%.6f)', ...
                                       max_diff, tc.XY_TOL));

      fprintf('✅ Tracer golden test passed: max difference = %.6f\n', max_diff);
    end

  end
end
