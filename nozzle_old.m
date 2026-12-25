
function [thrust_array, mdot_array, Pe_array, Ve_array] = nozzle( ...
    P0, T0, duty_array, At, Ae, Cd, gamma, R, Pa, mdot_reg_max)
% NOZZLE: Four parallel PWM-controlled converging nozzles.
%
% Inputs:
% P0           : Manifold stagnation pressure [Pa]
% T0           : Manifold stagnation temperature [K]
% duty_array   : Four valve commands, each between 0 and 1
% At           : Throat area of each nozzle [m^2]
% Ae           : Exit area of each nozzle [m^2]
% Cd           : Discharge coefficient [0,1]
% gamma        : Specific heat ratio
% R            : Specific gas constant [J/(kg K)]
% Pa           : Ambient pressure [Pa]
% mdot_reg_max : Maximum total regulator flow [kg/s]
%                Use Inf for unlimited capacity.
%
% Outputs:
% thrust_array : Average axial thrust of each branch [N]
% mdot_array   : Average mass flow of each branch [kg/s]
% Pe_array     : Exit static pressure [Pa]
% Ve_array     : Exit velocity [m/s]
%
% Model:
% - Four identical converging nozzles.
% - Ideal gas and isentropic flow.
% - Choked and unchoked flow conditions.
% - PWM averaged or instantaneous ON/OFF commands.
% - Simplified common regulator flow limitation.

    N = 4;

    %% 1. Validate valve commands

    if numel(duty_array) ~= N
        error('nozzle:InvalidValveCount', ...
            'Exactly four valve commands are required.');
    end

    if ~isreal(duty_array) || any(~isfinite(duty_array(:)))
        error('nozzle:InvalidDuty', ...
            'Valve commands must be real and finite.');
    end

    duty = reshape(duty_array, N, 1);

    if any(duty < 0) || any(duty > 1)
        error('nozzle:InvalidDuty', ...
            'Valve commands must lie between 0 and 1.');
    end

    %% 2. Validate physical parameters

    params = [P0, T0, At, Ae, Cd, gamma, R, Pa];

    if ~isreal(params) || any(~isfinite(params))
        error('nozzle:InvalidParameters', ...
            'Physical parameters must be real and finite.');
    end

    if ~isscalar(mdot_reg_max) || ~isreal(mdot_reg_max) || ...
            isnan(mdot_reg_max) || mdot_reg_max < 0
        error('nozzle:InvalidRegulatorFlow', ...
            'Regulator capacity must be nonnegative or Inf.');
    end

    if P0 <= 0 || T0 <= 0 || At <= 0 || Ae <= 0 || ...
            R <= 0 || Pa < 0 || gamma <= 1
        error('nozzle:InvalidParameters', ...
            'Invalid pressure, temperature, area or gas properties.');
    end

    if Cd < 0 || Cd > 1
        error('nozzle:InvalidCd', ...
            'Cd must lie between 0 and 1.');
    end

    %% 3. Validate converging nozzle geometry

    area_tolerance = 1e-6 * max(At, Ae);

    if abs(Ae - At) > area_tolerance
        error('nozzle:InvalidGeometry', ...
            'For a converging-only nozzle, Ae must equal At.');
    end

    %% 4. Initialize outputs

    thrust_array = zeros(N,1);
    mdot_array = zeros(N,1);
    Pe_array = zeros(N,1);
    Ve_array = zeros(N,1);

    %% 5. Check for forward flow

    if P0 <= Pa || all(duty == 0) || Cd == 0
        return;
    end

    %% 6. Calculate critical pressure ratio

    critical_ratio = ...
        (2/(gamma + 1))^(gamma/(gamma - 1));

    pressure_ratio = Pa/P0;

    %% 7. Calculate nozzle exit conditions

    if pressure_ratio <= critical_ratio

        % =========================================
        % CHOKED FLOW
        % =========================================

        % Exit Mach number
        Me_exit = 1.0;

        % Exit temperature
        Te = T0 * 2/(gamma + 1);

        % Exit pressure
        Pe = P0 * critical_ratio;

        % Exit velocity
        Ve = sqrt(gamma * R * Te);

        % Choked mass flow rate
        mdot_open = Cd * At * P0 / sqrt(R*T0) * ...
            sqrt(gamma) * ...
            (2/(gamma + 1))^ ...
            ((gamma + 1)/(2*(gamma - 1)));

    else

        % =========================================
        % UNCHOKED FLOW
        % =========================================

        % Exit pressure equals ambient pressure
        Pe = Pa;

        % Exit temperature
        Te = T0 * pressure_ratio^((gamma - 1)/gamma);

        % Exit Mach number
        Me_exit = sqrt( ...
            (2/(gamma - 1)) * ...
            ((P0/Pa)^((gamma - 1)/gamma) - 1));

        % Numerical protection
        Me_exit = min(max(Me_exit, 0), 1);

        % Exit velocity
        Ve = Me_exit * sqrt(gamma * R * Te);

        % Unchoked mass flow rate
        flow_term = (2*gamma/(gamma - 1)) * ...
            (pressure_ratio^(2/gamma) - ...
             pressure_ratio^((gamma + 1)/gamma));

        flow_term = max(flow_term, 0);

        mdot_open = Cd * At * P0 / sqrt(R*T0) * ...
            sqrt(flow_term);

    end

    %% 8. Apply regulator flow limitation

    mdot_requested = duty * mdot_open;

    total_requested = sum(mdot_requested);

    scale = 1.0;

    if total_requested > mdot_reg_max && total_requested > 0

        scale = mdot_reg_max / total_requested;

    end

    effective_duty = duty * scale;

    mdot_array = mdot_requested * scale;

    %% 9. Calculate exit conditions for all branches

    Pe_array(:) = Pe;
    Ve_array(:) = Ve;

    %% 10. Calculate PWM-averaged thrust

    thrust_open = mdot_open * Ve + ...
                  (Pe - Pa) * Ae;

    thrust_array = effective_duty * thrust_open;

end
