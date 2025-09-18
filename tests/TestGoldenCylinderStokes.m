classdef TestGoldenCylinderStokes < BaseGeometryTest
  % TESTGOLDENCYLINDERSTOKES Test Stokes particle simulation against golden reference
  %
  % This class tests the cylinder geometry with Stokes particle dynamics
  % against a pre-computed golden reference file to ensure numerical
  % consistency and detect regressions.

  properties (Constant)
    GEOMETRY_TYPE = 'cylinder'
    PARTICLE_MODE = 'stokes'
    EXPECTED_FIELDS = {'obstacle_radius'}  % Geometry fields for BaseGeometryTest
    GOLDEN_FIELDS = {'xy1', 'U', 'V', 'meta', 'tracers_final', 'tracer_vel_final'}  % Golden file fields
  end

  methods (Static)
    function goldenFile = getGoldenFilePath()
      % Get the path to the golden reference file for cylinder Stokes particles
      goldenFile = fullfile(fileparts(mfilename('fullpath')), 'golden', ...
                            'cylinder_stokes_Re100_Nt10_dt0.01_seed42.mat');
    end
  end

  methods (Test)

    function testMatchesGolden(testCase)
      % Test that cylinder Stokes simulation matches golden reference
      
      goldenFile = TestGoldenCylinderStokes.getGoldenFilePath();
      
      if ~exist(goldenFile, 'file')
        testCase.assumeFail(sprintf('Golden file not found: %s', goldenFile));
      end

      % Set up environment
      setenv('CI', 'true');
      setenv('MATLAB_TEST', 'true');
      setup_paths();

      % Load golden reference
      golden = load(goldenFile);
      
      % Verify golden file structure
      testCase.verifyTrue(isfield(golden, 'gold'), 'Golden file should contain gold structure');
      gold = golden.gold;
      
      for i = 1:length(testCase.GOLDEN_FIELDS)
        field = testCase.GOLDEN_FIELDS{i};
        testCase.verifyTrue(isfield(gold, field), sprintf('Golden file should contain field: %s', field));
      end

      % Run simulation with same parameters as golden file
      cfg = config(testCase.GEOMETRY_TYPE);
      cfg.tracers.dynamics = testCase.PARTICLE_MODE;
      cfg.tracers.num_particles_ci = 20;  % Match golden file generation
      cfg.simulation.num_time_steps_ci = 10;
      cfg.simulation.time_step = 0.01;
      
      % Save config and run simulation
      save('test_config.mat', 'cfg');
      setenv('LOAD_CFG_FILE', 'test_config.mat');
      
      simulate;
      
      % Clean up config file
      if exist('test_config.mat', 'file')
        delete('test_config.mat');
      end

      % Compare velocity field
      n = size(xy1, 1);
      U_final = W(1:n, end);
      V_final = W(n + 1:end, end);
      
      % Sort for comparison
      [~, idx] = sortrows(xy1, [1, 2]);
      xy1_sorted = xy1(idx, :);
      U_sorted = U_final(idx);
      V_sorted = V_final(idx);
      
      % Compare coordinates
      testCase.verifySize(xy1_sorted, size(gold.xy1), 'Coordinate arrays should have same size');
      testCase.verifyEqual(xy1_sorted, gold.xy1, 'AbsTol', testCase.XY_TOL, ...
                           'Coordinates should match within tolerance');
      
      % Compare velocity components
      testCase.verifySize(U_sorted, size(gold.U), 'U velocity should have same size');
      testCase.verifySize(V_sorted, size(gold.V), 'V velocity should have same size');
      
      testCase.verifyEqual(U_sorted, gold.U, 'RelTol', testCase.REL_TOL, 'AbsTol', testCase.ABS_TOL, ...
                           'U velocity should match within tolerance');
      testCase.verifyEqual(V_sorted, gold.V, 'RelTol', testCase.REL_TOL, 'AbsTol', testCase.ABS_TOL, ...
                           'V velocity should match within tolerance');
      
      % Compare tracer positions
      if isfield(gold, 'tracers_final') && exist('tracers', 'var')
        testCase.verifySize(tracers, size(gold.tracers_final), 'Tracer positions should have same size');
        testCase.verifyEqual(tracers, gold.tracers_final, 'AbsTol', testCase.XY_TOL, ...
                             'Tracer positions should match within tolerance');
      end
      
      % Compare tracer velocities (Stokes mode only)
      if isfield(gold, 'tracer_vel_final') && exist('tracer_vel', 'var')
        testCase.verifySize(tracer_vel, size(gold.tracer_vel_final), 'Tracer velocities should have same size');
        testCase.verifyEqual(tracer_vel, gold.tracer_vel_final, 'AbsTol', testCase.ABS_TOL, ...
                             'Tracer velocities should match within tolerance');
      end

      fprintf('✅ Cylinder Stokes golden test passed\n');
    end

  end
end
