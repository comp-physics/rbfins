function [tracers, tracer_vel] = advect_tracers(tracers, varargin)
  %ADVECT_TRACERS Advect tracers with Heun's method using fluid at t^n and t^{n+1}
  %
  % This function advances tracer particles using Heun's method (explicit trapezoidal)
  % which is second-order accurate and uses the fluid velocity at both the beginning
  % and end of the time step. Supports both massless tracers (follow fluid exactly)
  % and Stokes particles (one-way coupling with drag and optional gravity).
  %
  % USAGE (massless tracers - original behavior):
  %   tracers = advect_tracers(tracers, dt, xy1, W_prev, W_now, cfg, fd_obs, domain)
  %
  % USAGE (Stokes particles - new physics):
  %   [tracers, tracer_vel] = advect_tracers(tracers, tracer_vel, dt, xy1, W_prev, W_now, cfg, fd_obs, domain)
  %
  % INPUTS:
  %   tracers    - [N x 2] tracer positions at t^n
  %   tracer_vel - [N x 2] particle velocities at t^n (Stokes mode only)
  %   dt         - time step size
  %   xy1        - [NV x 2] V-grid coordinates (interior + boundary nodes)
  %   W_prev     - [2*NV x 1] velocity field at t^n   (stacked [U; V])
  %   W_now      - [2*NV x 1] velocity field at t^{n+1} (stacked [U; V])
  %   cfg        - configuration structure (uses cfg.tracers.*)
  %   fd_obs     - obstacle signed distance function (negative inside), or []
  %   domain     - struct with x_min, x_max, y_min, y_max
  %
  % OUTPUTS:
  %   tracers    - [N x 2] tracer positions at t^{n+1}
  %   tracer_vel - [N x 2] particle velocities at t^{n+1} (Stokes mode only)
  %
  % ALGORITHM:
  %   Massless: x^{n+1} = x^n + 0.5*dt*(u^n + u^{n+1})
  %             where u^n = u(x^n, t^n) and u^{n+1} = u(x^n + dt*u^n, t^{n+1})
  %   Stokes:   dX/dt = V, dV/dt = (u(X,t) - V)/tau_p + (1 - rho_f/rho_p)*g
  %             Integrated with Heun's method using same velocity interpolation

  if isempty(tracers)
    tracer_vel = [];
    return
  end

  % Parse input arguments to determine mode (massless vs Stokes)
  if nargin == 8
    % Massless mode: advect_tracers(tracers, dt, xy1, W_prev, W_now, cfg, fd_obs, domain)
    [dt, xy1, W_prev, W_now, cfg, fd_obs, domain] = deal(varargin{:});
    is_stokes = false;
    tracer_vel = [];
  elseif nargin == 9
    % Stokes mode: advect_tracers(tracers, tracer_vel, dt, xy1, W_prev, W_now, cfg, fd_obs, domain)
    [tracer_vel, dt, xy1, W_prev, W_now, cfg, fd_obs, domain] = deal(varargin{:});
    is_stokes = true;
  else
    error('Invalid number of arguments. Use 8 for massless mode or 9 for Stokes mode.');
  end

  % Validate Stokes mode configuration
  if is_stokes && ~strcmpi(cfg.tracers.dynamics, 'stokes')
    warning('Stokes mode called but cfg.tracers.dynamics is not ''stokes''. Proceeding with Stokes dynamics.');
  end

  % Extract velocity components
  NV = size(xy1, 1);
  U_prev = W_prev(1:NV);      % u-velocity at t^n
  V_prev = W_prev(NV + 1:end);  % v-velocity at t^n
  U_now  = W_now(1:NV);       % u-velocity at t^{n+1}
  V_now  = W_now(NV + 1:end);   % v-velocity at t^{n+1}

  % IDW interpolation parameters
  k = cfg.tracers.k_neighbors;
  p = cfg.tracers.idw_power;
  eps_w = 1e-12;  % Small regularization to avoid division by zero

  % Persistent caches for fast interpolation across calls
  persistent FuPrev FvPrev FuNow FvNow cached_NV step_count cached_idx DT tri_nv
  if isempty(step_count)
    step_count = 0;
  end
  step_count = step_count + 1;

  % Nested function for velocity interpolation using optimized methods
  function vel = interp_vel(pts, U, V)
    %INTERP_VEL Fast velocity interpolation at arbitrary points
    %
    % INPUTS:
    %   pts - [N x 2] query points
    %   U,V - [NV x 1] velocity components on V-grid
    %
    % OUTPUT:
    %   vel - [N x 2] interpolated velocities [u, v]

    if isempty(pts)
      vel = [];
      return
    end

    % Determine interpolation method
    method = 'scattered';
    if isfield(cfg, 'tracers') && isfield(cfg.tracers, 'interp_method')
      method = cfg.tracers.interp_method;
    end

    switch lower(method)
      case 'scattered'
        % Micro-optimized: separate interpolants per time level to reduce value updates
        % Determine which time level we're interpolating (prev or now)
        is_prev_time = isequal(U, U_prev) && isequal(V, V_prev);

        if is_prev_time
          % Handle previous time level (t^n)
          if isempty(FuPrev) || isempty(FvPrev) || isempty(cached_NV) || cached_NV ~= NV
            FuPrev = scatteredInterpolant(xy1(:, 1), xy1(:, 2), U, 'linear', 'none');
            FvPrev = scatteredInterpolant(xy1(:, 1), xy1(:, 2), V, 'linear', 'none');
            cached_NV = NV;
          else
            FuPrev.Values = U;
            FvPrev.Values = V;
          end
          u = FuPrev(pts(:, 1), pts(:, 2));
          v = FvPrev(pts(:, 1), pts(:, 2));
        else
          % Handle current time level (t^{n+1})
          if isempty(FuNow) || isempty(FvNow) || isempty(cached_NV) || cached_NV ~= NV
            FuNow = scatteredInterpolant(xy1(:, 1), xy1(:, 2), U, 'linear', 'none');
            FvNow = scatteredInterpolant(xy1(:, 1), xy1(:, 2), V, 'linear', 'none');
            cached_NV = NV;
          else
            FuNow.Values = U;
            FvNow.Values = V;
          end
          u = FuNow(pts(:, 1), pts(:, 2));
          v = FvNow(pts(:, 1), pts(:, 2));
        end
        vel = [u, v];

      case 'tri_bary'
        % Use persistent triangulation (declared at function top level)
        if isempty(DT) || isempty(tri_nv) || tri_nv ~= NV
          DT = delaunayTriangulation(xy1(:, 1), xy1(:, 2));
          tri_nv = NV;
        end

        % Locate triangles and compute barycentric weights
        T = pointLocation(DT, pts);              % [Nq x 1], NaN if outside hull
        inside = ~isnan(T);
        Nq = size(pts, 1);
        u = zeros(Nq, 1);
        v = zeros(Nq, 1);

        if any(inside)
          tri = DT.ConnectivityList;            % [Nt x 3]
          verts = tri(T(inside), :);            % [Ni x 3] vertex indices
          bc = cartesianToBarycentric(DT, T(inside), pts(inside, :)); % [Ni x 3]
          Uv = [U(verts(:, 1)) U(verts(:, 2)) U(verts(:, 3))];
          Vv = [V(verts(:, 1)) V(verts(:, 2)) V(verts(:, 3))];
          u(inside) = sum(bc .* Uv, 2);
          v(inside) = sum(bc .* Vv, 2);
        end

        if any(~inside)
          q = pts(~inside, :);
          idx1 = knnsearch(q, xy1, 1);          % nearest-neighbor fallback
          u(~inside) = U(idx1);
          v(~inside) = V(idx1);
        end

        vel = [u, v];

      otherwise  % 'idw' (original), but with cached neighbor sets
        refresh_int = 10;
        if isfield(cfg.tracers, 'knn_refresh_interval')
          refresh_int = max(1, cfg.tracers.knn_refresh_interval);
        end

        % Rebuild KNN neighbor indices only every refresh_int steps or on size change
        need_refresh = isempty(cached_idx) || (size(cached_idx, 1) ~= size(pts, 1)) || (mod(step_count - 1, refresh_int) == 0);
        if need_refresh
          cached_idx = knnsearch(pts, xy1, k);  % [N x k] indices into xy1
        end

        % Compute distances only to cached neighbors (O(N*k)), then IDW weights
        Nq = size(pts, 1);
        u = zeros(Nq, 1);
        v = zeros(Nq, 1);
        for i = 1:Nq
          nei = cached_idx(i, :);
          dx = xy1(nei, 1) - pts(i, 1);
          dy = xy1(nei, 2) - pts(i, 2);
          d = sqrt(dx .* dx + dy .* dy);
          w = 1 ./ max(d, eps_w).^p;
          ws = sum(w);
          u(i) = (w(:)' * U(nei(:))) / ws;
          v(i) = (w(:)' * V(nei(:))) / ws;
        end
        vel = [u, v];
    end
  end

  % Helper function for periodic boundary wrapping
  function Pw = wrap_periodic(P, domain)
    %WRAP_PERIODIC Apply periodic boundary conditions to particle positions
    %
    % INPUTS:
    %   P      - [N x 2] particle positions
    %   domain - struct with x_min, x_max, y_min, y_max
    %
    % OUTPUT:
    %   Pw     - [N x 2] wrapped positions

    Pw = P;
    Lx = domain.x_max - domain.x_min;
    Ly = domain.y_max - domain.y_min;

    if Lx > 0
      Pw(:, 1) = domain.x_min + mod(P(:, 1) - domain.x_min, Lx);
    end
    if Ly > 0
      Pw(:, 2) = domain.y_min + mod(P(:, 2) - domain.y_min, Ly);
    end
  end

  % Branch on dynamics mode
  if is_stokes
    % Stokes particle dynamics: dX/dt = V, dV/dt = (u(X,t) - V)/tau_p + (1 - rho_f/rho_p)*g

    % Compute Stokes parameters
    nu = cfg.simulation.viscosity;              % Kinematic viscosity
    rho_f = cfg.tracers.rho_f;                  % Fluid density
    rho_p = cfg.tracers.rho_p;                  % Particle density
    dp = cfg.tracers.diameter;                  % Particle diameter
    mu = nu * rho_f;                            % Dynamic viscosity
    tau_p = (rho_p * dp^2) / (18 * mu);         % Particle response time

    % Gravitational acceleration (dimensionless)
    g = [0, 0];
    if isfield(cfg.tracers, 'gravity_enable') && cfg.tracers.gravity_enable && ...
       isfield(cfg.tracers, 'g') && ~isempty(cfg.tracers.g)
      g = cfg.tracers.g;
    end

    % Current state
    Pn = tracers;                               % x^n (current positions)
    Vn = tracer_vel;                            % V^n (current particle velocities)

    % Interpolate fluid velocity at current positions and time t^n
    un = interp_vel(Pn, U_prev, V_prev);       % u(x^n, t^n)

    % Right-hand side at t^n: dV/dt = (u - V)/tau_p + (1 - rho_f/rho_p)*g
    buoyancy_factor = 1 - rho_f / rho_p;
    Rn = (un - Vn) ./ tau_p + buoyancy_factor .* g;

    % Predictor step
    Ppred = Pn + dt * Vn;                       % Predicted position
    Vpred = Vn + dt * Rn;                       % Predicted velocity

    % Apply periodic wrapping to predictor positions if enabled
    if isfield(cfg.tracers, 'periodic') && cfg.tracers.periodic
      Ppred = wrap_periodic(Ppred, domain);
    end

    % Interpolate fluid velocity at predicted positions and time t^{n+1}
    unp1 = interp_vel(Ppred, U_now, V_now);    % u(x_pred, t^{n+1})

    % Right-hand side at t^{n+1}
    Rnp1 = (unp1 - Vpred) ./ tau_p + buoyancy_factor .* g;

    % Heun corrector step
    Vnew = Vn + 0.5 * dt * (Rn + Rnp1);        % Final particle velocity
    Pnew = Pn + 0.5 * dt * (Vn + Vnew);        % Final position using average velocity

  else
    % Massless tracer dynamics (original behavior): follow fluid exactly
    Pn = tracers;                               % x^n (current positions)
    Vn = interp_vel(Pn, U_prev, V_prev);       % u(x^n, t^n)

    % Predictor step: estimate position at t^{n+1} using velocity at t^n
    Ppred = Pn + dt * Vn;

    % Apply periodic wrapping to predictor positions if enabled
    if isfield(cfg.tracers, 'periodic') && cfg.tracers.periodic
      Ppred = wrap_periodic(Ppred, domain);
    end

    % Corrector step: evaluate velocity at predicted position and t^{n+1}
    Vnp1 = interp_vel(Ppred, U_now, V_now);    % u(x_pred, t^{n+1})

    % Final Heun update: average of velocities at t^n and t^{n+1}
    Pnew = Pn + 0.5 * dt * (Vn + Vnp1);
  end

  % Apply boundary conditions
  if isfield(cfg.tracers, 'periodic') && cfg.tracers.periodic
    % Periodic wrap instead of clamp
    Pnew = wrap_periodic(Pnew, domain);
  else
    % Enforce domain boundaries (clamp to domain limits)
    Pnew(:, 1) = min(max(Pnew(:, 1), domain.x_min), domain.x_max);
    Pnew(:, 2) = min(max(Pnew(:, 2), domain.y_min), domain.y_max);
  end

  % Optional obstacle avoidance via step shrinking
  if cfg.tracers.pushback_on_obstacle && ~isempty(fd_obs)
    % Check which particles have entered obstacles
    dnew = fd_obs(Pnew);
    bad = dnew < 0;  % Particles inside obstacles (negative distance)

    if any(bad)
      % Apply step shrinking to particles that entered obstacles
      if is_stokes
        base_pos = Pn(bad, :);              % Original positions
        base_vel = Vn(bad, :);              % Original velocities
        step_pos = Pnew(bad, :) - base_pos; % Full position step vectors
        step_vel = Vnew(bad, :) - base_vel; % Full velocity step vectors
      else
        base = Pn(bad, :);                  % Original positions
        step = Pnew(bad, :) - base;         % Full step vectors
      end
      scale = 0.5;                          % Step reduction factor

      % Iteratively shrink steps until particles are outside obstacles
      for it = 1:cfg.tracers.max_pushback_iters
        if is_stokes
          cand_pos = base_pos + scale * step_pos; % Candidate positions with reduced step
          cand_vel = base_vel + scale * step_vel; % Candidate velocities with reduced step
          d_cand = fd_obs(cand_pos);              % Distance to obstacles
        else
          cand = base + scale * step;             % Candidate positions with reduced step
          d_cand = fd_obs(cand);                  % Distance to obstacles
        end
        ok = d_cand >= 0;                         % Particles now outside obstacles

        % Accept positions that are now valid
        if is_stokes
          base_pos(ok, :) = cand_pos(ok, :);
          base_vel(ok, :) = cand_vel(ok, :);
          % Further shrink steps for particles still inside
          step_pos(~ok, :) = scale * step_pos(~ok, :);
          step_vel(~ok, :) = scale * step_vel(~ok, :);
        else
          base(ok, :) = cand(ok, :);
          % Further shrink steps for particles still inside
          step(~ok, :) = scale * step(~ok, :);
        end

        % Stop if all particles are now outside
        if all(ok)
          break
        end
      end

      % Update positions (and velocities for Stokes) for particles that were inside obstacles
      if is_stokes
        Pnew(bad, :) = base_pos;
        Vnew(bad, :) = base_vel;
      else
        Pnew(bad, :) = base;
      end
    end
  end

  % Handle boundary conditions: periodic wrapping or removal
  if isfield(cfg.tracers, 'periodic') && cfg.tracers.periodic
    % Periodic boundaries: keep all particles (already wrapped)
    tracers = Pnew;
    if is_stokes
      tracer_vel = Vnew;
    end
  else
    % Remove particles that have left or are very close to leaving the domain
    x_coords = Pnew(:, 1);
    y_coords = Pnew(:, 2);

    % Add a small margin to remove particles before they get stuck at boundaries
    boundary_margin = 0.1; % Remove particles within this distance of boundary

    % Check which particles are still well inside the domain
    inside_domain = (x_coords >= domain.x_min + boundary_margin) & ...
                    (x_coords <= domain.x_max - boundary_margin) & ...
                    (y_coords >= domain.y_min + boundary_margin) & ...
                    (y_coords <= domain.y_max - boundary_margin);

    % Keep only particles that are inside the domain
    tracers = Pnew(inside_domain, :);
    if is_stokes
      tracer_vel = Vnew(inside_domain, :);
    end

    % Report how many particles were removed (only if some were removed)
    num_removed = sum(~inside_domain);
    if num_removed > 0
      fprintf('Removed %d tracer particles that approached domain boundary\n', num_removed);
    end
  end

end
