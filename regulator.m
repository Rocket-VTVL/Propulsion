function [Pout, mdotMax] = regulator(Ptank, reg)
%REGULATOR Ideal pressure-regulator model downstream of a storage tank.
%
% [Pout, mdotMax] = regulator(Ptank, reg)
%
% Inputs:
%   Ptank       Tank inlet pressure [Pa]
%   reg.Pset    Desired regulated outlet pressure [Pa]
%   reg.Pamb    Ambient / downstream reference pressure [Pa]
%   reg.dPmin   Minimum pressure drop required across regulator [Pa]
%   reg.mdotMax Maximum regulator flow capacity [kg/s]
%
% Outputs:
%   Pout        Regulator outlet pressure [Pa]
%   mdotMax     Maximum permitted mass flow [kg/s]
%
% Model assumptions:
%   - Ideal, instantaneous pressure regulation.
%   - The regulator maintains Pset while Ptank >= Pset + dPmin.
%   - Below that inlet pressure, Pout follows Ptank - dPmin.
%   - No flow is possible when Pout <= Pamb.
%
% This is a quasi-steady model, not a detailed diaphragm/valve model.

    validateattributes(Ptank, {'numeric'}, ...
        {'scalar','real','finite','nonnegative'});
    required = {'Pset','Pamb','dPmin','mdotMax'};
    for k = 1:numel(required)
        if ~isfield(reg, required{k})
            error('regulator:MissingField', ...
                'Regulator settings must contain field "%s".', required{k});
        end
    end

    validateattributes(reg.Pset, {'numeric'}, ...
        {'scalar','real','finite','positive'});
    validateattributes(reg.Pamb, {'numeric'}, ...
        {'scalar','real','finite','nonnegative'});
    validateattributes(reg.dPmin, {'numeric'}, ...
        {'scalar','real','finite','nonnegative'});
    validateattributes(reg.mdotMax, {'numeric'}, ...
        {'scalar','real','finite','nonnegative'});

    % Regulator cannot deliver a pressure above its set point or
    % above the available tank pressure minus required pressure drop.
    Pout = min(reg.Pset, Ptank - reg.dPmin);

    % Clamp the outlet to ambient. The nozzle function then returns zero flow.
    Pout = max(reg.Pamb, Pout);

    mdotMax = reg.mdotMax;
end
