%% TEST_REGULATED_SYSTEM
% Four-nozzle cold-gas propulsion test:
% Tank -> common pressure regulator -> 4 independently PWM-controlled
% valves/nozzles.
%
% Required files on the MATLAB path:
%   Tank.m, gasN2.m, regulator.m,   nozzle.m
%
% The PWM commands below are duty fractions (0 to 1), averaged over a PWM
% cycle. Replace dutyFcn with controller outputs when connecting Simulink.

clear; clc; close all;

%% 1. Gas and tank setup
g = gasN2();

V  = 0.00445;       % Total internal tank volume [m^3]
D  = 0.10;          % Internal tank diameter [m]
tw = 0.003;         % Tank wall thickness [m]

P0   = 200e5;       % Initial tank pressure [Pa]
T0   = 300;         % Initial gas temperature [K]
Tamb = 300;         % Ambient temperature [K]
tEnd = 20;          % Simulation duration [s]

ALUMINUM = struct('rho',2700,'cp',896,'k',167);

% Keep the existing Tank class and tank geometry unchanged.
tank = Tank.fromCylinder(V,D,tw,ALUMINUM,10,[],g);

%% 2. Common regulator settings
reg.Pset    = 10e5;        % Regulated manifold pressure target [Pa]
reg.Pamb    = 1.01325e5;   % Ambient pressure [Pa]
reg.dPmin   = 2e5;         % Minimum regulator inlet-outlet drop [Pa]
reg.mdotMax = 0.14421;        % Maximum TOTAL flow through common regulator [kg/s]

%% 3. Four identical nozzle branches
% These are per-nozzle values, not totals.
noz.count = 4;

noz.At = pi/4*(0.004)^2;  % Throat area of each nozzle
noz.Ae = noz.At;          % Converging nozzle: exit area = throat area

noz.Cd = 0.90;
noz.Me = 1.0;
%% 4. Four independent PWM duty commands
% Each element corresponds to valve/nozzle 1, 2, 3, or 4.
% Values are PWM duty fractions averaged over a switching cycle.
% Replace these values with the four Controller outputs later.
%dutyFcn = @(time) [1.00; 0.75; 0.50; 0.25];

% Example alternative: all valves fully open
dutyFcn = @(time) [1; 1; 1; 1];

%% 5. Integrate coupled tank + regulator + four-nozzle system
y0 = tank.initialState(P0,T0);

opts = odeset('RelTol',1e-8,'AbsTol',1e-10, ...
              'Events',@emptyTankEvent);

[t,y] = ode15s(@(time,state) tankRhsFourNozzles( ...
    time,state,tank,reg,noz,dutyFcn,g,Tamb), ...
    [0 tEnd],y0,opts);

%% 6. Reconstruct pressure, mass-flow and thrust histories
n = numel(t);

Ptank = zeros(n,1);
Pout  = zeros(n,1);
duty_history = zeros(n,4);

mdot_array = zeros(n,4);
thrust_array = zeros(n,4);
Pe_array = zeros(n,4);
Ve_array = zeros(n,4);

for k = 1:n
    Ptank(k) = tank.pressure(y(k,1),y(k,2));
    [Pout(k),mdotLimit] = regulator(Ptank(k),reg);

    duty_now = dutyFcn(t(k));
    duty_now = reshape(duty_now,4,1);
    duty_history(k,:) = duty_now.';

    [F_now,mdot_now,Pe_now,Ve_now] = nozzle( ...
        Pout(k), y(k,2), duty_now, ...
        noz.At, noz.Ae, noz.Cd, g.gamma, g.R, ...
        reg.Pamb, noz.Me, mdotLimit);

    thrust_array(k,:) = F_now.';
    mdot_array(k,:) = mdot_now.';
    Pe_array(k,:) = Pe_now.';
    Ve_array(k,:) = Ve_now.';
end

total_mdot = sum(mdot_array,2);
total_thrust_magnitude = sum(thrust_array,2);

% For the current nozzle model, all nozzle axes are assumed aligned.
% In the rocket model, use calcThrustVector to apply each nozzle direction.

%% 7. Plots

% Tank and regulator pressure
figure('Name','Tank and Regulator Pressure');
plot(t,Ptank/1e5,'LineWidth',1.6); hold on;
plot(t,Pout/1e5,'LineWidth',1.6);
yline(reg.Pset/1e5,'--','Regulator set pressure');
grid on;
xlabel('Time (s)');
ylabel('Pressure (bar)');
legend('Tank pressure','Regulator outlet pressure','Set pressure', ...
       'Location','best');
title('Tank and Common Regulator Pressure');

% Four individual valve duty commands
figure('Name','Four PWM Duty Commands');
plot(t,duty_history,'LineWidth',1.4);
grid on;
xlabel('Time (s)');
ylabel('PWM duty fraction');
ylim([0 1.05]);
legend('Valve 1','Valve 2','Valve 3','Valve 4','Location','best');
title('Independent PWM Valve Commands');

% Four individual mass flow rates and total
figure('Name','Four Nozzle Mass Flow Rates');
plot(t,mdot_array,'LineWidth',1.4); hold on;
plot(t,total_mdot,'k--','LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Mass flow rate (kg/s)');
legend('Nozzle 1','Nozzle 2','Nozzle 3','Nozzle 4','Total', ...
       'Location','best');
title('Individual and Total Nozzle Mass Flow');

% Individual thrust and summed thrust magnitude
figure('Name','Four Nozzle Thrust');
plot(t,thrust_array,'LineWidth',1.4); hold on;
plot(t,total_thrust_magnitude,'k--','LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Thrust magnitude (N)');
legend('Nozzle 1','Nozzle 2','Nozzle 3','Nozzle 4','Sum of magnitudes', ...
       'Location','best');
title('Individual Nozzle Thrust');

% Gas and wall temperatures
figure('Name','Tank Temperatures');
plot(t,y(:,2),'LineWidth',1.6); hold on;
plot(t,y(:,3),'LineWidth',1.6);
grid on;
xlabel('Time (s)');
ylabel('Temperature (K)');
legend('Tank gas','Tank wall','Location','best');
title('Tank Blowdown Temperatures');

%% 8. Summary
fprintf('\nFour-nozzle regulated propulsion test completed.\n');
fprintf('Simulation end time: %.4f s\n',t(end));
fprintf('Final tank pressure: %.3f bar\n',Ptank(end)/1e5);
fprintf('Final regulator outlet pressure: %.3f bar\n',Pout(end)/1e5);
fprintf('Maximum total mass flow: %.6f kg/s\n',max(total_mdot));
fprintf('Maximum sum of nozzle thrust magnitudes: %.4f N\n', ...
        max(total_thrust_magnitude));

fprintf('\nMaximum individual nozzle mass flows [kg/s]:\n');
disp(max(mdot_array,[],1));

fprintf('Maximum individual nozzle thrusts [N]:\n');
disp(max(thrust_array,[],1));

%% Local functions must remain at the end of this script.
function dydt = tankRhsFourNozzles(time,state,tank,reg,noz,dutyFcn,g,Tamb)

    if state(1) <= 0 || state(2) <= 0
        dydt = zeros(3,1);
        return;
    end

    % Tank pressure -> common regulator.
    P_tank_now = tank.pressure(state(1),state(2));
    [P_out_now,mdot_limit_now] = regulator(P_tank_now,reg);

    % Four independent PWM valve commands. The same interface also
    % supports time-varying commands supplied by a controller/test profile.
    duty_now = dutyFcn(time);
    duty_now = reshape(duty_now,4,1);

    [~,mdot_now,~,~] = nozzle( ...
        P_out_now,state(2),duty_now, ...
        noz.At,noz.Ae,noz.Cd,g.gamma,g.R, ...
        reg.Pamb,noz.Me,mdot_limit_now);

    % One common tank supplies all four nozzles.
    total_mdot_now = sum(mdot_now);

    % Tank model receives total outflow, not an individual branch flow.
    dydt = tank.derivatives(state,total_mdot_now,Tamb);
end

function [value,isterminal,direction] = emptyTankEvent(~,state)
    value = state(1)-1e-10;
    isterminal = 1;
    direction = -1;
end
