%% 401 WS4
%  Mo Widad & Cooper Kelleher
%  Dual-mode ramjet/scramjet model along a Mach 3-9 flight path

clear; clc;

%% ========================= SECTION 1 =========================

%% Load flight path CSV
data = readtable('401_flight_path.csv');   % constant-q (1000 psf) flight path, Mach 3-9

%% First constants
gamma = 1.4;        % ratio of specific heats (air)
R     = 287;        % J/kg-K, gas constant for air
cp    = 1004.5;     % J/kg-K, specific heat at constant pressure
g     = 9.81;       % m/s^2

% %% Fuel: Hydrogen is on. To switch back to JP7, comment the Hydrogen block and uncomment the JP7 block
% % --- Hydrogen ---
% fuel_name = 'H2';
% LHV   = 120e6;      % J/kg, lower heating value (energy per kg fuel)
% f_st  = 0.0292;     % stoichiometric fuel-air ratio (kg fuel / kg air)
% price = 5;          % $/kg, fuel price (placeholder, cite a source)
% EF    = 0;          % kg CO2 per kg fuel (hydrogen only makes water)
% --- JP-7 ---
fuel_name = 'JP-7';
LHV   = 43.5e6;     % J/kg, lower heating value (energy per kg fuel)
f_st  = 0.068;      % stoichiometric fuel-air ratio (kg fuel / kg air)
price = 0.83;       % $/kg, fuel price (placeholder, Jet-A proxy, cite a source)
EF    = 3.16;       % kg CO2 per kg fuel
f     = f_st;       % say fuel burns at the perfect amount of fuel

%% Flight path
t    = data.t;      % s,  time        (from CSV)
Mach = data.mach;   % -,  flight Mach (from CSV)
alt  = data.alt;    % m,  altitude    (from CSV)
N    = length(t);   % number of flight points

dt = [diff(t); 0];  % s, time step between points (last point has none)

% Standard air lookup (US Standard Atmosphere, needs Aerospace Toolbox)
[T0, ~, P0, rho0] = atmoscoesa(alt);   % K, Pa, kg/m^3 at each altitude

%% Inlet
Ac       = 0.1;         % m^2, inlet opening (placeholder, set real value)
theta    = [8, 8, 8];   % deg, ramp angles (best of sweep: [6 6], [4 4 4], [9 9], [6 6 6], [8 8 8])
% M2_scram = 2.5;       % not used: ramp angles set the scramjet burner entry Mach

%% Limits
Tmax = 2500;        % K, max temperature

%% ========================= SECTION 2 =========================

%% Switch Mach values to try
M_switch_list = 3 : 0.25 : 9.25; % repeat loop for different Mach switch values
                                 % (3 = scramjet whole flight, 9.25 = ramjet whole flight)
nS = length(M_switch_list);

% Storage: one row per switch Mach, one column per flight point
F_all      = zeros(nS, N);       % N,    thrust
Isp_all    = zeros(nS, N);       % s,    specific impulse
mdotf_all  = zeros(nS, N);       % kg/s, fuel flow
f_all      = zeros(nS, N);       % -,    fuel-air ratio actually used
mode_all   = cell(nS, N);        % 'ramjet' or 'scramjet'
total_fuel = zeros(nS, 1);       % kg,   total fuel for the whole flight
total_impulse = zeros(nS, 1);    % N*s,  total thrust x time for the whole flight
V0_all     = zeros(1, N);        % m/s,  flight speed (same for every switch)

for s = 1:nS

    M_switch = M_switch_list(s);  % set switch Mach
    fuel_sum = 0;                 % set total fuel = 0
    impulse_sum = 0;              % running total of thrust x time

    for i = 1:N                   % for each point on flight path

        % Get air temp, pressure, density at this point
        T0i   = T0(i);
        P0i   = P0(i);
        rho0i = rho0(i);

        % Flight speed = Mach x speed of sound
        a0 = sqrt(gamma*R*T0i);              % m/s, speed of sound
        V0 = Mach(i)*a0;                     % m/s, flight speed
        V0_all(i) = V0;

        % Find mass flow into inlet = rho * V * A
        mdot_air = rho0i*V0*Ac;              % kg/s

        % Stagnation (total) temperature and pressure of incoming air
        Tt0 = T0i*(1 + (gamma-1)/2*Mach(i)^2);
        Pt0 = P0i*(Tt0/T0i)^(gamma/(gamma-1));

        % Mode check
        if Mach(i) < M_switch
            mode = 'ramjet';
        else
            mode = 'scramjet';
        end
        mode_all{s,i} = mode;

        % Inlet: one oblique shock per ramp angle in theta
        M  = Mach(i);
        Pt = Pt0;
        for k = 1:length(theta)
            [M, Pt_ratio] = obliqueShock(M, theta(k), gamma);
            Pt = Pt*Pt_ratio;
        end

        if strcmp(mode, 'ramjet')
            % then 1 normal shock to go subsonic
            [M, Pt_ratio] = normalShock(M, gamma);
            Pt = Pt*Pt_ratio;
            % slow air down to a specific Mach number before the burner
            M2 = 0.3;          % subsonic diffuser, no extra Pt loss
        else
            % scramjet: oblique shocks only, air stays > Mach 1
            M2 = M;
        end
        Pt2 = Pt;
        Tt2 = Tt0;             % shocks don't change total temperature

        % Burner
        f   = f_st;                                  % start with perfect fuel
        df  = f_st/100;                              % how much to cut fuel each try
        Tt_star = Tt2/rayleighTt(M2, gamma);         % temperature where flow chokes

        while true
            Tt4 = (cp*Tt2 + f*LHV)/((1+f)*cp);       % energy balance
            choked = Tt4 >= Tt_star;
            if ~choked
                M4 = rayleighExitMach(M2, Tt4/Tt_star, gamma);
                T4 = Tt4/(1 + (gamma-1)/2*M4^2);     % static temp at burner exit
            end
            % if flow chokes or temp is too high, use less fuel and repeat
            if (choked || T4 > Tmax) && f > df
                f = f - df;
            else
                break
            end
        end

        if choked                % still choked at the smallest fuel amount
            Tt4 = Tt_star;
            M4  = 1;
        end

        % return exit Mach number and pressure
        Pt4 = Pt2*rayleighPt(M4, gamma)/rayleighPt(M2, gamma);

        % Nozzle: expand gas back to outside pressure, find exhaust speed
        V9 = sqrt(max(0, 2*cp*Tt4*(1 - (P0i/Pt4)^((gamma-1)/gamma))));

        % Performance
        F      = mdot_air*((1+f)*V9 - V0);   % thrust
        mdot_f = f*mdot_air;                  % fuel flow
        Isp    = F/(mdot_f*g);                % specific impulse
        fuel_sum = fuel_sum + mdot_f*dt(i);   % add this time step to total fuel
        impulse_sum = impulse_sum + F*dt(i);  % add this time step's thrust x time

        % store results
        F_all(s,i)     = F;
        Isp_all(s,i)   = Isp;
        mdotf_all(s,i) = mdot_f;
        f_all(s,i)     = f;
    end

    total_fuel(s)    = fuel_sum;
    total_impulse(s) = impulse_sum;
end

% Whole-flight efficiency for each switch Mach (thrust you got per fuel burned)
Isp_overall = total_impulse./(total_fuel*g);     % s

%% ========================= SECTION 3 =========================

%% Transition Mach
% Ramjet-only and scramjet-only runs (first and last switch values)
scr = 1;      % switch at Mach 3     -> scramjet the whole flight
ram = nS;     % switch past Mach 9   -> ramjet the whole flight
Isp_ram = Isp_all(ram,:);   Isp_ram(F_all(ram,:) <= 0) = NaN;   % hide points with no thrust
Isp_scr = Isp_all(scr,:);
F_ram   = F_all(ram,:);     F_ram(F_ram <= 0) = NaN;
F_scr   = F_all(scr,:);

% Transition = first Mach where scramjet Isp beats ramjet Isp (where the lines cross)
cross = find(Isp_scr >= Isp_ram | isnan(Isp_ram), 1);
[~, best] = min(abs(M_switch_list - Mach(cross)));   % switch run closest to the crossover
transition_Mach = M_switch_list(best);

% Figure 1: which mode is better at each Mach (where lines cross = switch)
figure;
subplot(2,1,1);
plot(Mach, Isp_ram, 'LineWidth', 1.5); hold on;
plot(Mach, Isp_scr, 'LineWidth', 1.5);
yl = ylim; plot([transition_Mach transition_Mach], yl, 'k--'); ylim(yl);
xlabel('Flight Mach'); ylabel('Isp (s)'); grid on;
title(['Ramjet vs. Scramjet Isp (' fuel_name ')']);
legend('Ramjet', 'Scramjet', 'Best switch');
subplot(2,1,2);
plot(Mach, F_ram, 'LineWidth', 1.5); hold on;
plot(Mach, F_scr, 'LineWidth', 1.5);
yl = ylim; plot([transition_Mach transition_Mach], yl, 'k--'); ylim(yl);
xlabel('Flight Mach'); ylabel('Thrust (N)'); grid on;
title('Ramjet vs. Scramjet Thrust');
legend('Ramjet', 'Scramjet', 'Best switch');

% Figure 2: whole-flight efficiency for each switch Mach (peak = best switch)
figure;
plot(M_switch_list, Isp_overall, 'o-', 'LineWidth', 1.5); hold on;
plot(transition_Mach, Isp_overall(best), 'r*', 'MarkerSize', 14);
xlabel('Switch Mach'); ylabel('Whole-flight Isp (s)'); grid on;
title(['Whole-Flight Efficiency vs. Switch Mach (' fuel_name ')']);
legend('Whole-flight Isp', 'Best switch');

%% Fuel burned + cost per system
fuel_burned = total_fuel(best);           % sum of (fuel flow x dt) over the flight
cost        = fuel_burned*price;          % $

%% CO2 emissions
CO2 = fuel_burned*EF;                     % kg CO2 (0 for hydrogen, 3.16 per kg for JP-7)

%% Efficiency
eta_o = zeros(1, N);
for i = 1:N                               % for each flight point
    eta_o(i) = (F_all(best,i)*V0_all(i)) / (mdotf_all(best,i)*LHV);  % overall efficiency
end

% Plot Isp vs. Mach and efficiency vs. Mach
figure;
subplot(2,1,1);
plot(Mach, Isp_all(best,:), 'LineWidth', 1.5); grid on;
xlabel('Flight Mach'); ylabel('Isp (s)');
title(['Isp vs. Mach (' fuel_name ', switch at Mach ' num2str(transition_Mach) ')']);
subplot(2,1,2);
plot(Mach, eta_o*100, 'LineWidth', 1.5); grid on;
xlabel('Flight Mach'); ylabel('Overall efficiency (%)');
title(['Overall Efficiency vs. Mach (' fuel_name ')']);

%% Print results
fprintf('\n===== Results (%s) =====\n', fuel_name);
fprintf('Transition Mach:     %.2f\n', transition_Mach);
fprintf('Total fuel burned:   %.1f kg\n', fuel_burned);
fprintf('Fuel cost:           $%.2f\n', cost);
fprintf('CO2 emissions:       %.1f kg\n', CO2);
fprintf('Whole-flight Isp:    %.0f s\n', Isp_overall(best));

%% ========================= FUNCTIONS =========================
%  (functions must stay at the very bottom of the file)

function [M2, Pt_ratio] = obliqueShock(M1, theta_deg, gamma)
% Oblique shock (theta-beta-M relation, weak shock)
    th = deg2rad(theta_deg);
    thetaOfBeta = @(b) atan(2*cot(b).*(M1^2*sin(b).^2 - 1) ./ ...
                            (M1^2*(gamma + cos(2*b)) + 2));
    mu = asin(1/M1);                                     % Mach angle
    beta_max = fminbnd(@(b) -thetaOfBeta(b), mu, pi/2);  % angle of max turning
    if th > thetaOfBeta(beta_max)
        error('Ramp angle %.1f deg too big at Mach %.2f: shock detaches', theta_deg, M1);
    end
    beta = fzero(@(b) thetaOfBeta(b) - th, [mu + 1e-9, beta_max]);
    Mn1  = M1*sin(beta);                                 % Mach normal to shock
    [Mn2, Pt_ratio] = normalShock(Mn1, gamma);
    M2 = Mn2/sin(beta - th);
end

function [M2, Pt_ratio] = normalShock(M1, gamma)
% Normal shock relations
    M2 = sqrt((1 + (gamma-1)/2*M1^2)/(gamma*M1^2 - (gamma-1)/2));
    Pt_ratio = ((gamma+1)*M1^2/((gamma-1)*M1^2 + 2))^(gamma/(gamma-1)) * ...
               ((gamma+1)/(2*gamma*M1^2 - (gamma-1)))^(1/(gamma-1));
end

function r = rayleighTt(M, gamma)
% Rayleigh flow: Tt/Tt* (Tt* = total temp where flow chokes at M = 1)
    r = 2*(gamma+1)*M.^2.*(1 + (gamma-1)/2*M.^2)./(1 + gamma*M.^2).^2;
end

function r = rayleighPt(M, gamma)
% Rayleigh flow: Pt/Pt*
    r = (1+gamma)./(1 + gamma*M.^2) .* ...
        ((1 + (gamma-1)/2*M.^2)/((gamma+1)/2)).^(gamma/(gamma-1));
end

function M4 = rayleighExitMach(M2, TtRatio_target, gamma)
% Rayleigh flow: find burner exit Mach. Heat pushes M toward 1, so
% subsonic stays between M2 and 1, supersonic stays between 1 and M2.
    fun = @(M) rayleighTt(M, gamma) - TtRatio_target;
    if M2 < 1
        M4 = fzero(fun, [M2, 1]);
    else
        M4 = fzero(fun, [1, M2]);
    end
end