function [thrust_magnitude_array, mdot_array, Pe_array, Ve_array] = nozzle( ...
    P0, T0, duty_array, At, Ae, Cd, gamma, R, Pa, Me, mdot_reg_max)
%NOZZLE Four PWM-controlled CONVERGING cold-gas nozzle branches.
%
% Common regulated manifold -> four independent PWM valves -> four
% identical converging-only nozzles.
%
% CONVERGING-NOZZLE PHYSICS:
%   Ae = At. The exit is the minimum-area section.
%   Unchoked: 0 <= M_exit < 1, and Pe = Pa.
%   Choked:   M_exit = 1, and Pe = P0*(2/(gamma+1))^(gamma/(gamma-1)).
%   A converging-only nozzle NEVER has a supersonic exit.
%
% Me is retained only for compatibility with the previous function call.
% It is checked as a positive finite scalar, but is not used in calculations.
%
% Inputs:
%   P0 [Pa]             manifold stagnation pressure
%   T0 [K]              manifold stagnation temperature
%   duty_array          four PWM duty fractions in [0,1]
%   At, Ae [m^2]        throat and exit area of EACH nozzle; Ae must equal At
%   Cd                  discharge coefficient, 0 < Cd <= 1
%   gamma               ratio of specific heats, > 1
%   R [J/(kg K)]        specific gas constant
%   Pa [Pa]             ambient pressure
%   Me                  legacy input; unused by this converging-nozzle model
%   mdot_reg_max [kg/s] maximum TOTAL regulator flow, or +Inf
%
% Outputs: four-element column arrays of PWM-averaged thrust [N], mass
% flow [kg/s], exit pressure [Pa], and exit velocity [m/s].

    N = 4;

    %% Validate scalar inputs
    x = {P0 ,T0 ,At ,Ae,Cd,gamma,R,Pa,Me,mdot_reg_max};
    names = {'P0','T0','At','Ae','Cd','gamma','R','Pa','Me','mdot_reg_max'};
    for k = 1:numel(x)
        if ~isnumeric(x{k}) || ~isreal(x{k}) || ~isscalar(x{k}) || isnan(x{k})
            error('nozzle:InvalidScalarInput', ...
                '%s must be a real numeric scalar.', names{k});
        end
    end

    if any(~isfinite([P0,T0,At,Ae,Cd,gamma,R,Pa,Me]))
        error('nozzle:NonfiniteInput', ...
            'P0, T0, At, Ae, Cd, gamma, R, Pa and Me must be finite.');
    end
    if mdot_reg_max < 0 || (isinf(mdot_reg_max) && mdot_reg_max < 0)
        error('nozzle:InvalidRegulatorLimit', ...
            'mdot_reg_max must be nonnegative or +Inf.');
    end
    if P0 <= 0, error('nozzle:InvalidP0','P0 must be > 0.'); end
    if T0 <= 0, error('nozzle:InvalidT0','T0 must be > 0.'); end
    if Pa < 0, error('nozzle:InvalidPa','Pa must be >= 0.'); end
    if At <= 0 || Ae <= 0
        error('nozzle:InvalidArea','At and Ae must be > 0.');
    end
    if Cd <= 0 || Cd > 1
        error('nozzle:InvalidCd','Cd must satisfy 0 < Cd <= 1.');
    end
    if gamma <= 1, error('nozzle:InvalidGamma','gamma must be > 1.'); end
    if R <= 0, error('nozzle:InvalidR','R must be > 0.'); end
    if Me <= 0
        error('nozzle:InvalidLegacyMe','Legacy Me input must be positive.');
    end

    % A converging-only nozzle has its exit at the throat.
    areaTol = 1e-8 * max(At,Ae);
    if abs(Ae-At) > areaTol
        error('nozzle:AreaMismatch', ...
            'For a converging-only nozzle, set Ae equal to At.');
    end

    %% Validate four PWM commands
    if ~isnumeric(duty_array) || ~isreal(duty_array) || numel(duty_array) ~= N
        error('nozzle:InvalidDutyArray', ...
            'duty_array must be a real numeric array with exactly four elements.');
    end
    duty = reshape(duty_array,N,1);
    if any(~isfinite(duty))
        error('nozzle:NonfiniteDuty','PWM duty values must be finite.');
    end
    if any(duty < 0) || any(duty > 1)
        error('nozzle:DutyOutOfRange','Each PWM duty must be in [0,1].');
    end

    %% Initialize fixed-size outputs
    thrust_magnitude_array = zeros(N,1);
    mdot_array = zeros(N,1);
    Pe_array = zeros(N,1);
    Ve_array = zeros(N,1);

    % Valid no-forward-flow condition, not an invalid-input fallback.
    if P0 <= Pa || all(duty == 0) || mdot_reg_max == 0
        Pe_array(:) = Pa;
        return;
    end

    %% Isentropic converging-nozzle solution
    critical_ratio = (2/(gamma+1))^(gamma/(gamma-1));
    pressureRatio = Pa/P0;

    if pressureRatio <= critical_ratio
        % CHOKED: sonic exit at the throat; no divergent section exists.
        Te = 2*T0/(gamma+1);
        Pe = P0*critical_ratio;
        Ve = sqrt(gamma*R*Te);

        mdot_open = Cd*At*P0*sqrt(gamma/(R*T0)) * ...
            (2/(gamma+1))^((gamma+1)/(2*(gamma-1)));
    else
        % UNCHOKED: subsonic exit; static exit pressure equals ambient.
        Pe = Pa;
        Te = T0*pressureRatio^((gamma-1)/gamma);

        Me_exit_sq = (2/(gamma-1)) * ...
            (pressureRatio^(-(gamma-1)/gamma)-1);
        Me_exit = sqrt(max(Me_exit_sq,0));
        Me_exit = min(Me_exit,1);  % numerical round-off protection
        Ve = Me_exit*sqrt(gamma*R*Te);

        flowTerm = (2*gamma/(gamma-1)) * ...
            (pressureRatio^(2/gamma)-pressureRatio^((gamma+1)/gamma));
        flowTerm = max(flowTerm,0);
        mdot_open = Cd*At*P0/sqrt(R*T0)*sqrt(flowTerm);
    end

    %% Apply PWM commands and shared regulator flow limit
    mdot_requested = duty*mdot_open;
    total_requested = sum(mdot_requested);

    capacityScale = 1;
    if total_requested > mdot_reg_max
        capacityScale = mdot_reg_max/total_requested;
    end

    mdot_array = capacityScale*mdot_requested;
    Pe_array(:) = Pe;
    Ve_array(:) = Ve;

    % Pressure thrust is zero when unchoked (Pe = Pa).
    % When choked, Pe is the sonic-plane static pressure.
    thrust_open = mdot_open*Ve + (Pe-Pa)*At;

    % PWM-averaged thrust; never return a negative magnitude.
    thrust_magnitude_array = capacityScale*duty*max(thrust_open,0);
end
