classdef Tank
    % TANK Lumped gas + lumped wall pressure-vessel model.
    % State vector y = [gas mass (kg); gas temperature (K); wall temp (K)].

    properties
        volume
        area_in
        area_out
        wall_mass
        wall_cp
        L_char
        h_ext = 10
        h_int_const = [] % represent empty array
        gas
    end

    methods
        function obj = Tank(volume, area_in, area_out, wall_mass, wall_cp, ...
                            L_char, h_ext, h_int_const, gas)
            if nargin < 9 || isempty(gas), gas = gasN2(); end
            if nargin < 8, h_int_const = []; end % if we don't give the 8th input, code will calculate the h 
            if nargin < 7 || isempty(h_ext), h_ext = 10; end % ye gayab hoga to 10 le lega

            validateattributes(volume, {'numeric'}, {'scalar','real','finite','positive'}); % neighter NaN
            validateattributes(area_in, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(area_out, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(wall_mass, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(wall_cp, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(L_char, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(h_ext, {'numeric'}, {'scalar','real','finite','nonnegative'});
            if ~isempty(h_int_const)
                validateattributes(h_int_const, {'numeric'}, {'scalar','real','finite','nonnegative'});
            end

            obj.volume = volume; % now it is stored as a object/property
            obj.area_in = area_in;
            obj.area_out = area_out;
            obj.wall_mass = wall_mass;
            obj.wall_cp = wall_cp;
            obj.L_char = L_char;
            obj.h_ext = h_ext;
            obj.h_int_const = h_int_const;
            obj.gas = gas;
        end

        

        function y0 = initialState(obj, P0, T0, Tw0)
            validateattributes(P0, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(T0, {'numeric'}, {'scalar','real','finite','positive'});
            if nargin < 4 || isempty(Tw0), Tw0 = T0; end
            validateattributes(Tw0, {'numeric'}, {'scalar','real','finite','positive'});
            m0 = P0*obj.volume/(obj.gas.R*T0); %obj.gas. takes R va;ue from properties 
            y0 = [m0; T0; Tw0];
        end

        function P = pressure(obj, m, T) % pressure is our derived var
            if m <= 0 || T <= 0
                error('Gas mass and temperature must remain positive.');
            end
            P = m*obj.gas.R*T/obj.volume;
        end

        function h = hInternal(obj, m, T, Tw)
            if ~isempty(obj.h_int_const)
                h = obj.h_int_const;
                return
            end
            if m <= 0 || T <= 0 || Tw <= 0
                error('Mass and temperatures must remain positive.');
            end
            g = obj.gas;
            Tf = 0.5*(T + Tw); % for viscosity and thermal conductivity we uses the av of wall and gas
            P = obj.pressure(m,T);
            rho = g.density(P,Tf);
            mu = g.mu(Tf);
            dT = max(abs(Tw-T),1e-6);
            Ra = 9.81*(1/Tf)*dT*obj.L_char^3*rho^2*g.Pr/mu^2;
            Nu = (0.825 + 0.387*Ra^(1/6) / ...
                 (1 + (0.492/g.Pr)^(9/16))^(8/27))^2; % by churchill-Chu
            h = Nu*g.k(Tf)/obj.L_char;
        end

        function Q = heatToGas(obj,m,T,Tw)
            Q = obj.hInternal(m,T,Tw)*obj.area_in*(Tw-T);
        end

        function dydt = derivatives(obj,y,mdot_out,Tamb)
            m = y(1); T = y(2); Tw = y(3);
            if m <= 0 || T <= 0 || Tw <= 0 || Tamb <= 0
                error('Mass and all temperatures must be positive.');
            end
            validateattributes(mdot_out, {'numeric'}, {'scalar','real','finite','nonnegative'});
            Q_in = obj.heatToGas(m,T,Tw);
            Q_amb = obj.h_ext*obj.area_out*(Tamb-Tw);
            dydt = [-mdot_out; ...
                    (-mdot_out*obj.gas.R*T + Q_in)/(m*obj.gas.cv); ...
                    (-Q_in + Q_amb)/(obj.wall_mass*obj.wall_cp)];
        end
    end

    methods (Static) % can be called directly
    function obj = fromCylinder(volume, D_in, t_wall, material, ...
                                    h_ext, h_int_const, gas)
            % Cylinder with two hemispherical heads. # ellipsodial can be
            % taken asit economically feasible
            % volume is total INTERNAL volume, including both heads.
            if nargin < 5 || isempty(h_ext), h_ext = 10; end
            if nargin < 6, h_int_const = []; end
            if nargin < 7 || isempty(gas), gas = gasN2(); end

            validateattributes(volume, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(D_in, {'numeric'}, {'scalar','real','finite','positive'});
            validateattributes(t_wall, {'numeric'}, {'scalar','real','finite','positive'});
            required = {'rho','cp','k'};
            for q = 1:numel(required)
                if ~isfield(material, required{q}) || ...
                   ~isscalar(material.(required{q})) || material.(required{q}) <= 0
                    error('Material must contain positive scalar fields rho, cp, and k.');
                end
            end

            V_heads_in = pi*D_in^3/6; % two hemispheres = one sphere
            if volume <= V_heads_in
                error('Total internal volume must exceed the volume of the two heads.');
            end

            A_cross = pi*D_in^2/4;
            L = (volume - V_heads_in)/A_cross; % corrected straight barrel length
            D_out = D_in + 2*t_wall;

            % Inner/outer wetted areas: barrel + full spherical area of two heads.
            area_in = pi*D_in*L + pi*D_in^2;
            area_out = pi*D_out*L + pi*D_out^2;

            % Exact shell-volume difference for cylindrical barrel and hemispherical heads.
            V_wall_barrel = pi/4*(D_out^2 - D_in^2)*L;
            V_wall_heads = pi/6*(D_out^3 - D_in^3);
            wall_mass = material.rho*(V_wall_barrel + V_wall_heads);

            obj = Tank(volume, area_in, area_out, wall_mass, material.cp, ...
                       L, h_ext, h_int_const, gas);
        end
    end
end
