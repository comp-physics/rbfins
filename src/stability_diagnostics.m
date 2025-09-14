function varargout = stability_diagnostics(func_name, varargin)
  %STABILITY_DIAGNOSTICS Comprehensive stability analysis and debugging functions
  %
  % This file contains all debugging and stability analysis functions for the
  % RBF-FD Navier-Stokes simulation. Functions are designed to provide detailed
  % root cause analysis when simulations become unstable.
  %
  % Usage:
  %   stability_diagnostics('log_step_stats', j, Wprev, Wcur, dt, Dx, Dy, D0_12_x, D0_12_y, xy1, h_min, h_med, cfg)
  %   stability_diagnostics('analyze_instability_cause', j, W, p0, bad_idx, loc_str, pt, dt, Dx, Dy, D0_12_x, D0_12_y, xy1, h_min, h_med, cfg)
  %   [loc_str, pt] = stability_diagnostics('classify_node_idx', idx, L_W, boundary_y, boundary_out, boundary_in, boundary_obs, xy1)
  %   stability_diagnostics('save_debug_snapshot', cfg, j, xy1, W, p, dt_val, Dx, Dy, D0_12_x, D0_12_y, G)
  %   stability_diagnostics('check_cfl', j, Wcur, dt, h_local, xy1, cfg)
  %   cfl_max = stability_diagnostics('compute_max_cfl', Wcur, dt, h_local)
  %   cfl_viscous_max = stability_diagnostics('compute_max_cfl_viscous', dt, nu, h_local)
  %   stability_diagnostics('check_cfl_combined', j, Wcur, dt, nu, h_local, xy1, cfg)

  switch func_name
    case 'log_step_stats'
      log_step_stats(varargin{:});
    case 'analyze_instability_cause'
      analyze_instability_cause(varargin{:});
    case 'classify_node_idx'
      [varargout{1}, varargout{2}] = classify_node_idx(varargin{:});
    case 'save_debug_snapshot'
      save_debug_snapshot(varargin{:});
    case 'check_cfl'
      check_cfl(varargin{:});
    case 'compute_max_cfl'
      varargout{1} = compute_max_cfl(varargin{:});
    case 'compute_max_cfl_viscous'
      varargout{1} = compute_max_cfl_viscous(varargin{:});
    case 'check_cfl_combined'
      check_cfl_combined(varargin{:});
    otherwise
      error('Unknown function: %s', func_name);
  end
end

function log_step_stats(j, Wprev, Wcur, dt, ~, ~, D0_12_x, D0_12_y, xy1, h_min, h_med, cfg)
  %LOG_STEP_STATS Print diagnostic statistics for current time step

  Uprev = Wprev(1:end / 2);
  Vprev = Wprev(end / 2 + 1:end);
  U = Wcur(1:end / 2);
  V = Wcur(end / 2 + 1:end);

  % Basic statistics
  ke = 0.5 * (sum(U.^2) + sum(V.^2));
  dWdt = norm(Wcur - Wprev, 2) / max(dt, eps);
  div = D0_12_x * U + D0_12_y * V;
  div_l2 = norm(div, 2);
  div_max = max(abs(div));
  umax = max(abs(U));
  vmax = max(abs(V));
  umax_i = find(abs(U) == umax, 1);
  vmax_i = find(abs(V) == vmax, 1);
  pt_u = xy1(umax_i, :);
  pt_v = xy1(vmax_i, :);

  % CFL analysis
  Vmag_max = max(sqrt(max(U.^2 + V.^2, 0)));
  CFL_min = NaN;
  CFL_med = NaN;
  if isfinite(h_min) && h_min > 0
    CFL_min = Vmag_max * dt / h_min;
  end
  if isfinite(h_med) && h_med > 0
    CFL_med = Vmag_max * dt / h_med;
  end

  % Basic output
  fprintf('[step %5d] KE=%.3e |dW/dt|=%.3e div(L2)=%.3e div(max)=%.3e |u|max=%.3e@[(%.3g,%.3g)] |v|max=%.3e@[(%.3g,%.3g)] CFL[min/med]=[%.3g/%.3g]\n', ...
          j, ke, dWdt, div_l2, div_max, umax, pt_u(1), pt_u(2), vmax, pt_v(1), pt_v(2), CFL_min, CFL_med);

  % Enhanced stability analysis
  if cfg.logging.stability_analysis
    analyze_stability(j, U, V, Uprev, Vprev, div, div_l2, div_max, CFL_min, CFL_med, dt, xy1, cfg);
  end
end

function analyze_stability(j, U, V, Uprev, Vprev, div, div_l2, div_max, CFL_min, CFL_med, dt, xy1, cfg)
  %ANALYZE_STABILITY Comprehensive stability analysis and warnings

  warnings = {};
  critical_issues = {};

  % 1. CFL Condition Analysis
  if cfg.logging.cfl_monitoring
    if isfinite(CFL_min) && CFL_min > cfg.logging.cfl_critical_threshold
      critical_issues{end + 1} = sprintf('CRITICAL CFL violation: %.3f > %.3f (time step too large)', CFL_min, cfg.logging.cfl_critical_threshold);
    elseif isfinite(CFL_min) && CFL_min > cfg.logging.cfl_warning_threshold
      warnings{end + 1} = sprintf('CFL warning: %.3f > %.3f (approaching instability)', CFL_min, cfg.logging.cfl_warning_threshold);
    end
  end

  % 2. Mass Conservation Analysis
  if cfg.logging.mass_conservation
    if div_max > cfg.logging.divergence_critical_threshold
      critical_issues{end + 1} = sprintf('CRITICAL mass conservation failure: max|div|=%.3e > %.3e', div_max, cfg.logging.divergence_critical_threshold);
    elseif div_l2 > cfg.logging.divergence_warning_threshold
      warnings{end + 1} = sprintf('Mass conservation degrading: L2(div)=%.3e > %.3e', div_l2, cfg.logging.divergence_warning_threshold);
    end
  end

  % 3. Velocity Explosion Detection
  Vmag_max = max(sqrt(U.^2 + V.^2));
  if Vmag_max > cfg.logging.velocity_explosion_threshold
    critical_issues{end + 1} = sprintf('CRITICAL velocity explosion: max|V|=%.3e > %.3e', Vmag_max, cfg.logging.velocity_explosion_threshold);
  end

  % 4. Velocity Gradient Analysis
  if cfg.logging.velocity_gradients
    try
      % Compute velocity gradients (simplified check)
      dU = U - Uprev;
      dV = V - Vprev;
      vel_change_rate = max(sqrt(dU.^2 + dV.^2)) / dt;
      if vel_change_rate > cfg.logging.velocity_explosion_threshold / dt
        warnings{end + 1} = sprintf('High velocity change rate: %.3e (rapid acceleration detected)', vel_change_rate);
      end
    catch
      % Skip if gradient computation fails
    end
  end

  % 5. Energy Conservation Analysis
  if cfg.logging.energy_conservation
    ke_current = 0.5 * sum(U.^2 + V.^2);
    ke_prev = 0.5 * sum(Uprev.^2 + Vprev.^2);
    energy_change_rate = abs(ke_current - ke_prev) / (dt * max(ke_prev, eps));
    if energy_change_rate > 10  % Arbitrary threshold for rapid energy change
      warnings{end + 1} = sprintf('Rapid energy change: dKE/dt=%.3e (potential numerical instability)', energy_change_rate);
    end
  end

  % 6. Boundary Analysis
  if cfg.logging.boundary_analysis
    % Check for extreme values near boundaries (simplified)
    n_interior = length(U);
    if n_interior < length(xy1)  % Has boundary nodes
      U_boundary = U((n_interior + 1):end);
      V_boundary = V((n_interior + 1):end);
      if any(abs(U_boundary) > cfg.logging.velocity_explosion_threshold / 10) || any(abs(V_boundary) > cfg.logging.velocity_explosion_threshold / 10)
        warnings{end + 1} = sprintf('High boundary velocities detected (BC enforcement issues?)');
      end
    end
  end

  % 7. Mesh Quality Indicators
  if cfg.logging.mesh_quality_check && j <= 5  % Only check early in simulation
    % Simple mesh quality check based on velocity field smoothness
    if length(U) > 100  % Only for reasonable mesh sizes
      U_std = std(U);
      V_std = std(V);
      U_mean = mean(abs(U));
      V_mean = mean(abs(V));
      if U_std > 5 * U_mean || V_std > 5 * V_mean
        warnings{end + 1} = sprintf('High velocity field variation (mesh quality issues?)');
      end
    end
  end

  % Output warnings and critical issues
  if ~isempty(critical_issues)
    fprintf('  *** CRITICAL STABILITY ISSUES ***\n');
    for i = 1:length(critical_issues)
      fprintf('  [CRITICAL] %s\n', critical_issues{i});
    end
  end

  if ~isempty(warnings)
    fprintf('  *** STABILITY WARNINGS ***\n');
    for i = 1:length(warnings)
      fprintf('  [WARNING] %s\n', warnings{i});
    end
  end

  % Provide recommendations
  if ~isempty(critical_issues) || ~isempty(warnings)
    provide_stability_recommendations(critical_issues, warnings, CFL_min, div_max, Vmag_max, cfg);
  end
end

function provide_stability_recommendations(critical_issues, warnings, CFL_min, div_max, Vmag_max, cfg)
  %PROVIDE_STABILITY_RECOMMENDATIONS Give actionable advice for stability issues

  fprintf('  *** STABILITY RECOMMENDATIONS ***\n');

  % CFL-based recommendations
  if isfinite(CFL_min) && CFL_min > cfg.logging.cfl_warning_threshold
    new_dt = cfg.simulation.time_step * cfg.logging.cfl_warning_threshold / CFL_min;
    fprintf('  [RECOMMEND] Reduce time step: dt = %.3e (current: %.3e)\n', new_dt, cfg.simulation.time_step);
  end

  % Mass conservation recommendations
  if div_max > cfg.logging.divergence_warning_threshold
    fprintf('  [RECOMMEND] Check pressure solver: increase iterations or reduce tolerance\n');
    fprintf('  [RECOMMEND] Verify boundary conditions: ensure proper no-slip/outlet BCs\n');
    fprintf('  [RECOMMEND] Check mesh quality: refine near obstacles (reduce refine_a1, refine_b1)\n');
  end

  % Velocity explosion recommendations
  if Vmag_max > cfg.logging.velocity_explosion_threshold
    fprintf('  [RECOMMEND] Reduce time step significantly: dt < %.3e\n', cfg.simulation.time_step * 0.1);
    fprintf('  [RECOMMEND] Check initial conditions: ensure smooth velocity initialization\n');
    fprintf('  [RECOMMEND] Verify geometry: check for sharp corners or mesh degeneracies\n');
  end

  % General recommendations
  fprintf('  [RECOMMEND] Monitor: Enable cfg.logging.trace_substeps to identify which substep fails\n');
  fprintf('  [RECOMMEND] Mesh: Try finer mesh (reduce cfg.mesh.dist) or better refinement\n');
  fprintf('  [RECOMMEND] Algorithm: Consider lower Reynolds number for testing\n');
end

function analyze_instability_cause(j, W, p0, bad_idx, loc_str, pt, dt, Dx, Dy, D0_12_x, D0_12_y, xy1, h_min, h_med, cfg)
  %ANALYZE_INSTABILITY_CAUSE Detailed analysis of what caused the instability

  fprintf('\n=== INSTABILITY ROOT CAUSE ANALYSIS ===\n');

  % Extract current and previous solutions
  U_cur = W(1:end / 2, j + 1);
  V_cur = W(end / 2 + 1:end, j + 1);

  % 1. Location-specific analysis
  fprintf('1. LOCATION ANALYSIS:\n');
  fprintf('   Failed at: %s node at (%.3g, %.3g)\n', loc_str, pt(1), pt(2));

  if strcmp(loc_str, 'obstacle')
    fprintf('   -> OBSTACLE BOUNDARY: Likely boundary condition enforcement issue\n');
    fprintf('   -> Check: No-slip BC implementation, mesh quality near obstacle\n');
  elseif strcmp(loc_str, 'inlet')
    fprintf('   -> INLET BOUNDARY: Inflow condition issue\n');
    fprintf('   -> Check: Inlet velocity profile, boundary condition implementation\n');
  elseif strcmp(loc_str, 'outlet')
    fprintf('   -> OUTLET BOUNDARY: Outflow condition issue\n');
    fprintf('   -> Check: Pressure BC, convective outlet conditions\n');
  elseif strcmp(loc_str, 'wall')
    fprintf('   -> WALL BOUNDARY: Wall boundary condition issue\n');
    fprintf('   -> Check: No-slip enforcement, mesh quality at walls\n');
  else
    fprintf('   -> INTERIOR: Flow field instability\n');
    fprintf('   -> Check: CFL condition, mesh quality, pressure-velocity coupling\n');
  end

  % 2. Temporal analysis
  fprintf('\n2. TEMPORAL ANALYSIS:\n');
  if j <= 3
    fprintf('   Failed in startup phase (step %d)\n', j);
    fprintf('   -> Likely: Initial condition issues, startup scheme problems\n');
    fprintf('   -> Check: Initial velocity field, startup time step\n');
  elseif j <= 20
    fprintf('   Failed in early simulation (step %d)\n', j);
    fprintf('   -> Likely: Transient adjustment issues, mesh/BC problems\n');
    fprintf('   -> Check: Mesh quality, boundary condition implementation\n');
  else
    fprintf('   Failed in developed flow (step %d)\n', j);
    fprintf('   -> Likely: Accumulated numerical errors, CFL violation\n');
    fprintf('   -> Check: Time step size, numerical scheme stability\n');
  end

  % 3. Field magnitude analysis
  fprintf('\n3. FIELD MAGNITUDE ANALYSIS:\n');
  % Filter both U and V together to maintain correspondence
  finite_mask = isfinite(U_cur) & isfinite(V_cur);
  U_finite = U_cur(finite_mask);
  V_finite = V_cur(finite_mask);

  % Debug info
  fprintf('   Total nodes: %d, Finite U: %d, Finite V: %d, Both finite: %d\n', ...
          length(U_cur), sum(isfinite(U_cur)), sum(isfinite(V_cur)), sum(finite_mask));

  if ~isempty(U_finite) && ~isempty(V_finite)
    U_max_finite = max(abs(U_finite));
    V_max_finite = max(abs(V_finite));
    fprintf('   Max finite |U|: %.3e, Max finite |V|: %.3e\n', U_max_finite, V_max_finite);

    if U_max_finite > 100 || V_max_finite > 100
      fprintf('   -> VELOCITY EXPLOSION detected before NaN\n');
      fprintf('   -> Cause: Time step too large, mesh too coarse, or BC issues\n');
    end
  end

  % 4. CFL analysis at failure
  fprintf('\n4. CFL CONDITION AT FAILURE:\n');
  if ~isempty(U_finite) && ~isempty(V_finite) && length(U_finite) == length(V_finite) && isfinite(h_min) && h_min > 0
    try
      Vmag_max = max(sqrt(U_finite.^2 + V_finite.^2));
      CFL_at_failure = Vmag_max * dt / h_min;
      fprintf('   CFL number at failure: %.3f\n', CFL_at_failure);

      if CFL_at_failure > 1.0
        fprintf('   -> CRITICAL CFL VIOLATION: CFL > 1.0\n');
        fprintf('   -> Solution: Reduce time step by factor %.1f\n', CFL_at_failure);
      elseif CFL_at_failure > 0.5
        fprintf('   -> HIGH CFL: Approaching stability limit\n');
        fprintf('   -> Solution: Reduce time step by factor %.1f\n', CFL_at_failure * 2);
      else
        fprintf('   -> CFL appears reasonable, other causes likely\n');
      end
    catch ME
      fprintf('   -> Cannot compute CFL: %s\n', ME.message);
    end
  else
    if isempty(U_finite) || isempty(V_finite)
      fprintf('   -> Cannot compute CFL: no finite velocity values\n');
    elseif length(U_finite) ~= length(V_finite)
      fprintf('   -> Cannot compute CFL: mismatched array sizes (U:%d, V:%d)\n', length(U_finite), length(V_finite));
    else
      fprintf('   -> Cannot compute CFL: invalid mesh spacing\n');
    end
  end

  % 5. Mass conservation at failure
  fprintf('\n5. MASS CONSERVATION AT FAILURE:\n');
  try
    % Use original U_cur and V_cur for divergence calculation (operators expect full vectors)
    div = D0_12_x * U_cur + D0_12_y * V_cur;
    div_finite = div(isfinite(div));

    if ~isempty(div_finite)
      div_max = max(abs(div_finite));
      div_rms = sqrt(mean(div_finite.^2));
      fprintf('   Max |divergence|: %.3e, RMS divergence: %.3e\n', div_max, div_rms);

      if div_max > 100  % Use updated threshold
        fprintf('   -> CRITICAL MASS CONSERVATION FAILURE\n');
        fprintf('   -> Cause: Pressure solver issues, poor mesh quality\n');
      elseif div_max > 10  % Use updated threshold
        fprintf('   -> MASS CONSERVATION DEGRADED\n');
        fprintf('   -> Cause: Numerical errors accumulating\n');
      end
    else
      fprintf('   -> Cannot compute divergence (all values are NaN/Inf)\n');
    end
  catch ME
    fprintf('   -> Cannot compute divergence: %s\n', ME.message);
  end

  % 6. Pressure field analysis
  fprintf('\n6. PRESSURE FIELD ANALYSIS:\n');
  if ~isempty(p0) && any(isfinite(p0))
    p_finite = p0(isfinite(p0));
    p_max = max(abs(p_finite));
    fprintf('   Max |pressure|: %.3e\n', p_max);

    if p_max > 1000
      fprintf('   -> PRESSURE EXPLOSION detected\n');
      fprintf('   -> Cause: Pressure solver instability, BC issues\n');
    end
  end

  % 7. Specific recommendations
  fprintf('\n7. SPECIFIC RECOMMENDATIONS FOR THIS FAILURE:\n');

  % Time step recommendation
  if isfinite(h_min) && h_min > 0
    safe_dt = 0.1 * h_min;  % Very conservative
    fprintf('   [CRITICAL] Reduce time step to: dt = %.3e (current: %.3e)\n', safe_dt, dt);
  end

  % Mesh recommendation
  if strcmp(loc_str, 'obstacle') || strcmp(loc_str, 'wall')
    fprintf('   [CRITICAL] Refine mesh near boundaries: reduce refine_a1 to %.3f\n', cfg.mesh.refine_a1 * 0.5);
  end

  % Geometry-specific recommendations
  if strcmp(cfg.geometry.type, 'airfoil')
    fprintf('   [AIRFOIL] Try: smaller angle of attack, finer mesh, smaller time step\n');
  elseif strcmp(cfg.geometry.type, 'multi')
    fprintf('   [MULTI-OBSTACLE] Try: increase obstacle separation, reduce Reynolds number\n');
  end

  % Algorithm recommendations
  fprintf('   [ALGORITHM] Enable all debug flags: set debug_master = true in config.m\n');
  fprintf('   [ALGORITHM] Try lower Reynolds number: Re = 50 or Re = 20\n');
  fprintf('   [ALGORITHM] Check mesh generation: look for degenerate triangles\n');

  fprintf('\n=== END INSTABILITY ANALYSIS ===\n\n');
end

function [loc_str, pt] = classify_node_idx(idx, L_W, boundary_y, boundary_out, boundary_in, boundary_obs, xy1)
  %CLASSIFY_NODE_IDX Determine location type of a node index
  N_y = size(boundary_y, 1);
  N_out = size(boundary_out, 1);
  N_inlet = size(boundary_in, 1);

  % Check if index is valid for velocity grid
  n_velocity_nodes = size(xy1, 1);

  if idx > n_velocity_nodes
    % Index is outside velocity grid (likely pressure node)
    loc_str = sprintf('pressure_node_%d', idx - n_velocity_nodes);
    pt = [NaN, NaN];  % No coordinates available for pressure nodes
    return
  end

  if idx <= 0
    % Invalid negative index
    loc_str = 'invalid_index';
    pt = [NaN, NaN];
    return
  end

  % Classify velocity node location
  if idx <= L_W
    loc_str = 'interior';
  else
    k = idx - L_W;
    if k <= N_y
      loc_str = 'wall';
    elseif k <= N_y + N_out
      loc_str = 'outlet';
    elseif k <= N_y + N_out + N_inlet
      loc_str = 'inlet';
    else
      loc_str = 'obstacle';
    end
  end

  pt = xy1(idx, :);
end

function save_debug_snapshot(cfg, j, xy1, W, p, dt_val, Dx, Dy, D0_12_x, D0_12_y, G)
  %SAVE_DEBUG_SNAPSHOT Save simulation state for debugging
  try
    ddir = cfg.logging.snapshot_dir;
    if exist(ddir, 'dir') ~= 7
      mkdir(ddir);
    end
    fname = fullfile(ddir, sprintf('snapshot_step_%05d.mat', j));
    meta.cfg = cfg;
    meta.step = j;
    meta.time_step = dt_val;
    meta.timestamp = char(datetime("now"));
    U_prev = W(1:end / 2, max(j, 1));
    V_prev = W(end / 2 + 1:end, max(j, 1));
    U_cur  = W(1:end / 2, j + 1);
    V_cur  = W(end / 2 + 1:end, j + 1);
    div_cur = D0_12_x * U_cur + D0_12_y * V_cur;
    save(fname, 'xy1', 'W', 'p', 'Dx', 'Dy', 'D0_12_x', 'D0_12_y', 'G', ...
         'U_prev', 'V_prev', 'U_cur', 'V_cur', 'div_cur', 'meta', '-v7.3');
    fprintf('[snapshot] saved %s\n', fname);
  catch ME
    warning('%s', ['snapshot failed: ' ME.message]);
  end
end

function check_cfl(j, Wcur, dt, h_local, xy1, cfg)
  %CHECK_CFL Per-node CFL diagnostics using local spacings
  %
  % INPUTS:
  %   j        - Current time step index
  %   Wcur     - Current velocity vector [U; V] on V-grid [2*N x 1]
  %   dt       - Time step size
  %   h_local  - Per-node spacing on V-grid [N x 1] (use interior d2, boundary = h_min)
  %   xy1      - V-grid coordinates [N x 2]
  %   cfg      - Configuration struct
  %
  % OUTPUTS: (none) Prints a concise report and warnings based on thresholds

  N = length(h_local);
  U = Wcur(1:N);
  V = Wcur(N + 1:end);

  speed = sqrt(max(U.^2 + V.^2, 0));
  cfl = speed .* (dt ./ max(h_local, eps));

  % Robust stats
  [cfl_max_val, cfl_max_idx] = max(cfl);
  pt = xy1(cfl_max_idx, :);

  prc = cfg.logging.cfl_percentiles;
  prc = prc(:)';  % row
  prc = prc(isfinite(prc) & prc >= 0 & prc <= 100);
  prc = unique(prc);
  cfl_prc_vals = [];
  if ~isempty(prc)
    % percentile computation without toolbox
    cfl_sorted = sort(cfl);
    k = max(1, min(length(cfl_sorted), round((prc / 100) * length(cfl_sorted))));
    cfl_prc_vals = cfl_sorted(k);
  end

  % Print concise line
  if isempty(cfl_prc_vals)
    fprintf('[cfl  %5d] max=%.3g @[(%.3g,%.3g)]\n', j, cfl_max_val, pt(1), pt(2));
  else
    % Build P50/P90/P99 style tag
    tag = sprintf('P%d=%.3g ', [reshape(prc, 1, []); reshape(cfl_prc_vals, 1, [])]);
    tag = strtrim(tag);
    fprintf('[cfl  %5d] max=%.3g @[(%.3g,%.3g)] %s\n', j, cfl_max_val, pt(1), pt(2), tag);
  end

  % Threshold-based warnings (reuse existing global thresholds)
  if cfg.logging.cfl_monitoring
    if isfinite(cfl_max_val) && cfl_max_val > cfg.logging.cfl_critical_threshold
      fprintf('  [CRITICAL] Local CFL=%.3g > %.3g (reduce dt)\n', cfl_max_val, cfg.logging.cfl_critical_threshold);
    elseif isfinite(cfl_max_val) && cfl_max_val > cfg.logging.cfl_warning_threshold
      fprintf('  [WARNING] Local CFL=%.3g > %.3g (approaching limit)\n', cfl_max_val, cfg.logging.cfl_warning_threshold);
    end
  end
end

function cfl_max = compute_max_cfl(Wcur, dt, h_local)
  %COMPUTE_MAX_CFL Compute maximum CFL number across all nodes
  %
  % INPUTS:
  %   Wcur     - Current velocity vector [U; V] on V-grid [2*N x 1]
  %   dt       - Time step size
  %   h_local  - Per-node spacing on V-grid [N x 1]
  %
  % OUTPUTS:
  %   cfl_max  - Maximum CFL number across all nodes

  N = length(h_local);
  U = Wcur(1:N);
  V = Wcur(N + 1:end);

  speed = sqrt(max(U.^2 + V.^2, 0));
  cfl = speed .* (dt ./ max(h_local, eps));
  cfl_max = max(cfl);
end

function cfl_viscous_max = compute_max_cfl_viscous(dt, nu, h_local)
  %COMPUTE_MAX_CFL_VISCOUS Compute maximum viscous CFL number across all nodes
  %
  % INPUTS:
  %   dt       - Time step size
  %   nu       - Kinematic viscosity
  %   h_local  - Per-node spacing on V-grid [N x 1]
  %
  % OUTPUTS:
  %   cfl_viscous_max - Maximum viscous CFL number (nu*dt/h^2)

  cfl_viscous = nu * dt ./ max(h_local.^2, eps);
  cfl_viscous_max = max(cfl_viscous);
end

function check_cfl_combined(j, Wcur, dt, nu, h_local, xy1, cfg)
  %CHECK_CFL_COMBINED Combined convective and viscous CFL diagnostics
  %
  % INPUTS:
  %   j        - Current time step index
  %   Wcur     - Current velocity vector [U; V] on V-grid [2*N x 1]
  %   dt       - Time step size
  %   nu       - Kinematic viscosity
  %   h_local  - Per-node spacing on V-grid [N x 1]
  %   xy1      - V-grid coordinates [N x 2]
  %   cfg      - Configuration struct

  N = length(h_local);
  U = Wcur(1:N);
  V = Wcur(N + 1:end);

  % Convective CFL
  speed = sqrt(max(U.^2 + V.^2, 0));
  cfl_conv = speed .* (dt ./ max(h_local, eps));
  [cfl_conv_max, conv_idx] = max(cfl_conv);
  conv_pt = xy1(conv_idx, :);

  % Viscous CFL
  cfl_visc = nu * dt ./ max(h_local.^2, eps);
  [cfl_visc_max, visc_idx] = max(cfl_visc);
  visc_pt = xy1(visc_idx, :);

  % Combined reporting
  fprintf('[cfl  %5d] conv=%.3g @[(%.3g,%.3g)] visc=%.3g @[(%.3g,%.3g)]\n', ...
          j, cfl_conv_max, conv_pt(1), conv_pt(2), cfl_visc_max, visc_pt(1), visc_pt(2));

  % Warnings based on thresholds
  if cfg.logging.cfl_monitoring
    if isfinite(cfl_conv_max) && cfl_conv_max > cfg.logging.cfl_warning_threshold
      fprintf('  [WARNING] Convective CFL=%.3g > %.3g\n', cfl_conv_max, cfg.logging.cfl_warning_threshold);
    end
    if isfinite(cfl_visc_max) && cfl_visc_max > 0.5  % Standard viscous CFL limit
      fprintf('  [WARNING] Viscous CFL=%.3g > 0.5\n', cfl_visc_max);
    end
  end
end
