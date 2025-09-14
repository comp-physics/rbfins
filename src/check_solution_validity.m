function [is_valid, failure_type, failure_details] = check_solution_validity(W_current, p_current, tolerance)
  %CHECK_SOLUTION_VALIDITY Check if velocity field is valid (NaN/Inf and near-zero collapse)
  %
  % This function checks for both NaN/Inf values and near-zero collapse in
  % the velocity field, which both indicate numerical failure.
  % Pressure is only checked for NaN/Inf (not near-zero since it starts at zero).
  %
  % INPUTS:
  %   W_current  - Current velocity field [N x 1]
  %   p_current  - Current pressure field [M x 1] (optional, can be empty)
  %   tolerance  - Tolerance for near-zero detection in velocity (default: 1e-12)
  %
  % OUTPUTS:
  %   is_valid       - true if solution is valid, false if failed
  %   failure_type   - string describing the type of failure
  %   failure_details - structure with detailed failure information

  if nargin < 3
    tolerance = 1e-12;
  end

  % Initialize outputs
  is_valid = true;
  failure_type = '';
  failure_details = struct();

  % Check velocity field
  if isempty(W_current)
    is_valid = false;
    failure_type = 'Empty velocity field';
    failure_details.velocity_nodes = 0;
    failure_details.velocity_nan_count = 0;
    failure_details.velocity_zero_count = 0;
    return
  end

  % Count NaN/Inf values in velocity
  velocity_nan_count = sum(~isfinite(W_current));
  velocity_total = length(W_current);

  % Count near-zero values in velocity
  velocity_zero_count = sum(abs(W_current) < tolerance);

  % Store details
  failure_details.velocity_nodes = velocity_total;
  failure_details.velocity_nan_count = velocity_nan_count;
  failure_details.velocity_zero_count = velocity_zero_count;
  failure_details.velocity_max = max(abs(W_current));
  failure_details.velocity_mean = mean(abs(W_current));
  failure_details.tolerance = tolerance;

  % Check for NaN/Inf in velocity
  if velocity_nan_count > 0
    is_valid = false;
    failure_type = 'NaN/Inf in velocity field';
    failure_details.nan_percentage = 100 * velocity_nan_count / velocity_total;
    return
  end

  % Check for near-zero collapse in velocity (all values near zero)
  if velocity_zero_count == velocity_total
    is_valid = false;
    failure_type = 'Velocity field collapsed to zero';
    failure_details.zero_percentage = 100.0;
    return
  end

  % Check for mostly zero velocity (>90% near zero, but not all)
  if velocity_zero_count > velocity_total * 0.90 && velocity_zero_count < velocity_total
    is_valid = false;
    failure_type = 'Velocity field mostly collapsed to zero';
    failure_details.zero_percentage = 100 * velocity_zero_count / velocity_total;
    return
  end

  % Check pressure field if provided (only for NaN/Inf, not near-zero)
  if ~isempty(p_current)
    pressure_nan_count = sum(~isfinite(p_current));
    pressure_total = length(p_current);

    % Store pressure details (no zero count since we don't check for near-zero collapse)
    failure_details.pressure_nodes = pressure_total;
    failure_details.pressure_nan_count = pressure_nan_count;
    failure_details.pressure_max = max(abs(p_current));
    failure_details.pressure_mean = mean(abs(p_current));

    % Check for NaN/Inf in pressure (but not near-zero collapse)
    if pressure_nan_count > 0
      is_valid = false;
      failure_type = 'NaN/Inf in pressure field';
      failure_details.pressure_nan_percentage = 100 * pressure_nan_count / pressure_total;
      return
    end
  end

  % If we get here, solution appears valid
  failure_details.status = 'Valid solution';
end
