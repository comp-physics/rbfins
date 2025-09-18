function tracers = advect_tracers(tracers, dt, xy1, W_prev, W_now, cfg, fd_obs, domain)
  %ADVECT_TRACERS Advect tracers with Heun's method using fluid at t^n and t^{n+1}
  %
  % This function advances tracer particles using Heun's method (explicit trapezoidal)
  % which is second-order accurate and uses the fluid velocity at both the beginning
  % and end of the time step. Velocity interpolation uses Inverse Distance Weighting
  % (IDW) over k nearest neighbors from the scattered velocity grid.
  %
  % INPUTS:
  %   tracers - [N x 2] tracer positions at t^n
  %   dt      - time step size
  %   xy1     - [NV x 2] V-grid coordinates (interior + boundary nodes)
  %   W_prev  - [2*NV x 1] velocity field at t^n   (stacked [U; V])
  %   W_now   - [2*NV x 1] velocity field at t^{n+1} (stacked [U; V])
  %   cfg     - configuration structure (uses cfg.tracers.*)
  %   fd_obs  - obstacle signed distance function (negative inside), or []
  %   domain  - struct with x_min, x_max, y_min, y_max
  %
  % OUTPUTS:
  %   tracers - [N x 2] tracer positions at t^{n+1}
  %
  % ALGORITHM:
  %   1. Heun's method: x^{n+1} = x^n + 0.5*dt*(v^n + v^{n+1})
  %      where v^n = u(x^n, t^n) and v^{n+1} = u(x^n + dt*v^n, t^{n+1})
  %   2. Velocity interpolation via IDW over k nearest neighbors
  %   3. Domain boundary enforcement (clamp to domain limits)
  %   4. Obstacle avoidance via step shrinking if particles enter obstacles

  if isempty(tracers)
    return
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

  % Nested function for velocity interpolation using IDW
  function vel = interp_vel(pts, U, V)
    %INTERP_VEL Interpolate velocity at arbitrary points using IDW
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

    % Find k nearest neighbors for each query point
    [idx, D] = knnsearch(pts, xy1, k);  % pts as queries, xy1 as references

    % Compute IDW weights: w = 1/d^p (with regularization)
    w = 1 ./ max(D, eps_w).^p;          % [N x k] weights
    wsum = sum(w, 2);                   % [N x 1] weight normalization

    % Gather velocity values at neighbor nodes
    U_nei = U(idx);  % [N x k] u-velocities at neighbors
    V_nei = V(idx);  % [N x k] v-velocities at neighbors

    % Compute weighted averages
    u = sum(w .* U_nei, 2) ./ wsum;     % [N x 1] interpolated u
    v = sum(w .* V_nei, 2) ./ wsum;     % [N x 1] interpolated v

    vel = [u, v];                       % [N x 2] velocity vector
  end

  % Heun's method (explicit trapezoidal rule)
  Pn = tracers;                                    % x^n (current positions)
  Vn = interp_vel(Pn, U_prev, V_prev);           % u(x^n, t^n)

  % Predictor step: estimate position at t^{n+1} using velocity at t^n
  Ppred = Pn + dt * Vn;

  % Corrector step: evaluate velocity at predicted position and t^{n+1}
  Vnp1 = interp_vel(Ppred, U_now, V_now);        % u(x_pred, t^{n+1})

  % Final Heun update: average of velocities at t^n and t^{n+1}
  Pnew = Pn + 0.5 * dt * (Vn + Vnp1);

  % Enforce domain boundaries (clamp to domain limits)
  Pnew(:, 1) = min(max(Pnew(:, 1), domain.x_min), domain.x_max);
  Pnew(:, 2) = min(max(Pnew(:, 2), domain.y_min), domain.y_max);

  % Optional obstacle avoidance via step shrinking
  if cfg.tracers.pushback_on_obstacle && ~isempty(fd_obs)
    % Check which particles have entered obstacles
    dnew = fd_obs(Pnew);
    bad = dnew < 0;  % Particles inside obstacles (negative distance)

    if any(bad)
      % Apply step shrinking to particles that entered obstacles
      base = Pn(bad, :);                    % Original positions
      step = Pnew(bad, :) - base;           % Full step vectors
      scale = 0.5;                          % Step reduction factor

      % Iteratively shrink steps until particles are outside obstacles
      for it = 1:cfg.tracers.max_pushback_iters
        cand = base + scale * step;         % Candidate positions with reduced step
        d_cand = fd_obs(cand);              % Distance to obstacles
        ok = d_cand >= 0;                   % Particles now outside obstacles

        % Accept positions that are now valid
        base(ok, :) = cand(ok, :);

        % Further shrink steps for particles still inside
        step(~ok, :) = scale * step(~ok, :);

        % Stop if all particles are now outside
        if all(ok)
          break
        end
      end

      % Update positions for particles that were inside obstacles
      Pnew(bad, :) = base;
    end
  end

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
  
  % Report how many particles were removed (only if some were removed)
  num_removed = sum(~inside_domain);
  if num_removed > 0
    fprintf('Removed %d tracer particles that approached domain boundary\n', num_removed);
  end

end
