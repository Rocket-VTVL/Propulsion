function gas = gasN2()
% GASN2 Nitrogen properties used by the tank model (SI units).
gas.gamma = 1.4;
gas.R      = 296.8;       % J/(kg K)
gas.Pr     = 0.72;        % Prandtl number
gas.mu_ref = 1.781e-5;    % Pa s
gas.T_ref  = 300.55;      % K
gas.S      = 111.0;       % K

gas.cp = gas.gamma*gas.R/(gas.gamma - 1);
gas.cv = gas.R/(gas.gamma - 1);

gas.mu = @(T) gas.mu_ref .* (T./gas.T_ref).^1.5 .* ...
              (gas.T_ref + gas.S)./(T + gas.S);
gas.k  = @(T) gas.cp .* gas.mu(T)./gas.Pr;
gas.density = @(P,T) P./(gas.R.*T);
end
