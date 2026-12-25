%% TEST_TANK  Nitrogen blowdown model and verification cases
clear; clc;

g = gasN2();
V = 0.00445;          % m^3, total internal volume including heads
D = 0.10;             % m, internal diameter
tw = 0.003;           % m, wall thickness
P0 = 100e5;           % Pa
T0 = 300;             % K
Tamb = 300;           % K
A_or = pi/4*(0.004)^2; % m^2, 4 mm orifice
K = (2/(g.gamma+1))^((g.gamma+1)/(2*(g.gamma-1)));

STEEL = struct('rho',7850,'cp',490,'k',45);
ALUMINUM = struct('rho',2700,'cp',896,'k',167);

% Choked ideal-gas orifice mass-flow relation used in the original tests.
mdotChoked = @(P,T) A_or.*P.*sqrt(g.gamma./(g.R.*T)).*K;

%% 1. Adiabatic blowdown: numerical result vs analytical pressure
tankA = Tank.fromCylinder(V,D,tw,STEEL,0,0,g);
[tA,yA] = runBlowdown(tankA,3.0,P0,T0,Tamb,mdotChoked);
tau = V/(A_or*K*sqrt(g.gamma*g.R*T0));
a = (g.gamma-1)/2;
P_analytic = P0*(1+a*tA/tau).^(-2*g.gamma/(g.gamma-1));
P_numeric = arrayfun(@(i) tankA.pressure(yA(i,1),yA(i,2)),1:numel(tA))';
errA = max(abs(P_numeric-P_analytic))/P0;
fprintf('Adiabatic maximum normalized error: %.6g\n',errA);

%% 2. Isothermal-limit check
tankI = Tank(V,1.0,1.0,1e6,500,0.5,0,1e7,g);
[tI,yI] = runBlowdown(tankI,3.0,P0,T0,Tamb,mdotChoked);
P_iso = P0*exp(-tI/tau);
P_I = arrayfun(@(i) tankI.pressure(yI(i,1),yI(i,2)),1:numel(tI))';
errI = max(abs(P_I-P_iso))/P0;
fprintf('Isothermal maximum normalized error: %.6g\n',errI);

%% 3. No-flow energy conservation
tankN = Tank.fromCylinder(V,D,tw,ALUMINUM,0,[],g);
y0 = tankN.initialState(P0,200,300);
opts = odeset('RelTol',1e-9,'AbsTol',1e-9);
[~,yN] = ode15s(@(t,y) tankN.derivatives(y,0,300),[0 600],y0,opts);
m = yN(end,1); %#ok<NASGU>
Tfinal = yN(end,2);
Twfinal = yN(end,3);
Cg = y0(1)*g.cv;
Cw = tankN.wall_mass*tankN.wall_cp;
Teq = (Cg*200 + Cw*300)/(Cg+Cw);
fprintf('No-flow final Tgas=%.3f K, Twall=%.3f K, expected=%.3f K\n', ...
        Tfinal,Twfinal,Teq);

%% 4. Realistic blowdown with heat transfer
tankR = Tank.fromCylinder(V,D,tw,STEEL,10,[],g);
[tR,yR] = runBlowdown(tankR,3.0,P0,T0,Tamb,mdotChoked);
Pend = tankR.pressure(yR(end,1),yR(end,2));
h0 = tankR.hInternal(yR(1,1),yR(1,2),yR(1,3));
fprintf('Realistic 3 s: P=%.2f bar, Tgas=%.2f K, Twall=%.2f K, h_int(0)=%.2f W/m^2K\n', ...
        Pend/1e5,yR(end,2),yR(end,3),h0);
[thrust, mdot] = plotThrustVsTime( ...
    tR, yR, tankR, mdotChoked, A_or, g, 1.01325e5);
%% Plot results
figure;
plot(tR,yR(:,2),'LineWidth',1.5); hold on;
plot(tR,yR(:,3),'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Temperature (K)');
legend('Gas temperature','Wall temperature','Location','best');
title('Tank blowdown temperatures');

figure;
P_R = arrayfun(@(i) tankR.pressure(yR(i,1),yR(i,2)),1:numel(tR))';
plot(tR,P_R/1e5,'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Pressure (bar)');
title('Tank blowdown pressure');

%% Local integration function
function [t,y] = runBlowdown(tank,tEnd,P0,T0,Tamb,mdotFunction)
    y0 = tank.initialState(P0,T0);
    opts = odeset('RelTol',1e-8,'AbsTol',1e-10, ...
                  'Events',@(t,y) emptyTankEvent(t,y));
    [t,y] = ode15s(@rhs,[0 tEnd],y0,opts);

    function dy = rhs(~,state)
        % Guard against solver trial points at or beyond zero mass.
        if state(1) <= 0
            dy = zeros(3,1);
            return
        end
        P = tank.pressure(state(1),state(2));
        mdot = mdotFunction(P,state(2));
        dy = tank.derivatives(state,mdot,Tamb);
    end
end

function [value,isterminal,direction] = emptyTankEvent(~,y)
    value = y(1)-1e-10;
    isterminal = 1;
    direction = -1;
end

function [thrust, mdot] = plotThrustVsTime(t, y, tank, mdotFunction, A_exit, gas, P_amb)

    % Calculate ideal choked-flow thrust during tank blowdown.
    % A_exit is the effective exit/throat area.
    % y columns: [gas mass, gas temperature, wall temperature]

    thrust = zeros(length(t),1);
    mdot   = zeros(length(t),1);

    for i = 1:length(t)

        m = y(i,1);
        T = y(i,2);

        if m <= 0 || T <= 0
            continue;
        end

        % Tank pressure
        P0 = tank.pressure(m,T);

        % No flow if tank pressure is below ambient
        if P0 <= P_amb
            continue;
        end

        % Choked mass flow rate
        mdot(i) = mdotFunction(P0,T);

        % Sonic conditions at the throat
        T_star = T * 2/(gas.gamma + 1);

        P_star = P0 * ...
            (2/(gas.gamma + 1))^(gas.gamma/(gas.gamma-1));

        % Sonic exit velocity
        u_star = sqrt(gas.gamma * gas.R * T_star);

        % Ideal thrust equation
        thrust(i) = mdot(i)*u_star ...
                  + (P_star - P_amb)*A_exit;
    end

    % Plot thrust against time
    figure;
    plot(t, thrust, 'LineWidth', 1.8);

    grid on;
    xlabel('Time (s)');
    ylabel('Thrust (N)');
    title('Thrust vs Time');

end

