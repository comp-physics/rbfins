function tracers = seed_tracers(cfg, G, isCI, isTest)
  %SEED_TRACERS Initialize tracer particle positions outside obstacles and walls
  %
  % This function seeds tracer particles randomly throughout the domain while
  % ensuring they are placed outside obstacles (with margin) and away from
  % domain boundaries. Uses rejection sampling with batched generation for
  % efficiency.
  %
  % INPUTS:
  %   cfg      - Configuration structure containing tracer parameters
  %   G        - Geometry structure (must contain fd_obs obstacle distance function)
  %   isCI     - Boolean flag indicating CI environment (reduces particle count)
  %   isTest   - Boolean flag indicating test environment (reduces particle count)
  %
  % OUTPUTS:
  %   tracers  - [N x 2] array of tracer positions [x, y]
  %
  % ALGORITHM:
  %   1. Determine target number of particles based on environment
  %   2. Define seeding domain with wall margins
  %   3. Use rejection sampling in batches to find valid positions
  %   4. Reject points inside obstacles using G.fd_obs distance function
  %   5. Return up to target number of valid positions

  if ~cfg.tracers.enable
    tracers = [];
    return
  end

  % Set random seed for reproducible tracer seeding
  if isfield(cfg.simulation, 'random_seed') && ~isempty(cfg.simulation.random_seed)
    % Use a different seed for tracers to avoid conflicts with mesh generation
    tracer_seed = cfg.simulation.random_seed + 1000;  % Offset to avoid mesh conflicts
    rng(tracer_seed);
  end

  % Determine target number of particles
  N_target = cfg.tracers.num_particles;
  if isCI || isTest
    N_target = cfg.tracers.num_particles_ci;
  end

  % Define seeding domain with wall margins
  x_min = cfg.domain.x_min + cfg.tracers.wall_margin;
  x_max = cfg.domain.x_max - cfg.tracers.wall_margin;
  y_min = cfg.domain.y_min + cfg.tracers.wall_margin;
  y_max = cfg.domain.y_max - cfg.tracers.wall_margin;

  % Safety check for valid domain
  if x_min >= x_max || y_min >= y_max
    warning('Invalid seeding domain after applying wall margins. No tracers seeded.');
    tracers = [];
    return
  end

  margin_obs = cfg.tracers.obstacle_margin;
  max_tries = max(1, cfg.tracers.max_seed_tries);

  % Initialize output array
  tracers = zeros(N_target, 2);
  n = 0;  % Number of valid tracers found
  tries = 0;  % Number of batch attempts

  fprintf('Seeding %d tracer particles (target)...\n', N_target);

  while n < N_target && tries < max_tries
    % Generate batch of candidate positions
    batch_size = max(1000, ceil(1.5 * (N_target - n)));  % Oversample for efficiency
    xs = x_min + (x_max - x_min) * rand(batch_size, 1);
    ys = y_min + (y_max - y_min) * rand(batch_size, 1);
    pts = [xs, ys];

    % Filter out points inside obstacles (with margin)
    if isfield(G, 'fd_obs') && ~isempty(G.fd_obs)
      d = G.fd_obs(pts);  % Negative inside obstacle, positive outside
      ok = d > margin_obs;  % Keep points outside obstacle with margin
    else
      ok = true(size(xs));  % No obstacles, all points valid
    end

    % Take up to remaining needed particles
    n_valid = sum(ok);
    n_take = min(n_valid, N_target - n);

    if n_take > 0
      pts_ok = pts(ok, :);
      tracers(n + (1:n_take), :) = pts_ok(1:n_take, :);
      n = n + n_take;
    end

    tries = tries + 1;

    % Progress reporting
    if mod(tries, 5) == 0 && n < N_target
      fprintf('  Batch %d: found %d/%d tracers (%.1f%% success rate this batch)\n', ...
              tries, n, N_target, 100 * n_take / batch_size);
    end
  end

  % Trim array if we couldn't find enough valid positions
  if n < N_target
    tracers = tracers(1:n, :);
    if n == 0
      warning('Could not seed any valid tracer particles after %d attempts', tries);
    else
      fprintf('Warning: Only seeded %d/%d tracers after %d attempts\n', n, N_target, tries);
    end
  else
    fprintf('Successfully seeded %d tracer particles in %d batches\n', n, tries);
  end

end
