clear variables
%% BWSC Race Model - Energy-Based Maximum Speed
%
% STRUCTURE CHANGE from original:
%   Original : Time(ETA) -> Speed -> Power -> Check SoC survives
%   New      : Binary search over speed -> Find max speed where SoC >= SoC_min
%
% For each leg, the question is now:
%   "Given available energy, what is the highest constant average speed
%    we can sustain while (a) arriving within the allowed time window and
%    (b) keeping SoC >= SoC_min at every checkpoint?"
%
%% Fixed Parameters

m   = 200;    % Mass of car (kg)
a   = 0;      % Acceleration (m/s^2)  [steady-state: 0]
Cd  = 0.2;    % Aero drag coefficient  <-- change here and it now matters
p   = 1.18;   % Air density (kg/m^3)
vw  = 0;      % Wind velocity (m/s)
alpha = 90;   % Wind angle relative to forward (deg)
Crr = 0.002;  % Rolling resistance coefficient
g   = 9.81;   % Gravity (m/s^2)

theta1 =  0.37;  % Slope angle, leg 1 Adelaide->Tennant Creek (deg)
theta2 = -0.18;  % Slope angle, leg 2 Tennant Creek->Coober Pedy (deg)
theta3 = -0.17;  % Slope angle, leg 3 Coober Pedy->Adelaide (deg)

%% Variable Parameters

SoC_min_frac = 0.05;   % Minimum allowed SoC fraction at each checkpoint (5%)
                        % Prevents arriving on empty; change as needed
SpeedIncrease = 0.1;   % Minimum speed buffer added on top (km/h)
                        % Ensures the car has a tiny margin vs exact average

%% Battery & Time Parameters

battfull    = 35500 * 3600;          % Full battery energy (J) = 35.5 kWh
SoC_min     = SoC_min_frac * battfull; % Absolute minimum SoC (J)

tpdh_full   = 9;    % Full driving day: 08:00-17:00 (h)
tpds_full   = tpdh_full * 3600;      % (s)

tpdh_first  = 7;    % Day 1: 10:00-17:00 (h)
tpds_first  = tpdh_first * 3600;     % (s)

tpdh_last   = 3.5;  % Final day minimum: 08:00-11:30 (h)
tpds_last   = tpdh_last * 3600;      % (s)

% Maximum allowed lateness at each checkpoint
maxLate1 = 90;   % minutes, Tennant Creek
maxLate2 = 30;   % minutes, Coober Pedy
maxLate3 = 150;  % minutes, Adelaide

%% Solar Parameters

SolarData     = readtable('SolarData.txt');
Solar         = SolarData{:,:};
SolarDataFinal= readtable('FinalDaySolar.txt');
SolarFinal    = SolarDataFinal{:,:};

eff = 0.225 * 0.992;  % Panel + MPPT efficiency
A   = 5;              % Panel area (m^2)

%-- Day 1 (10:00-23:54, 6-min intervals) --
Ein1 = 0;
for T = 100:240
    Is = max(0, 1050 * cosd(Solar(T,1)));
    Ein1 = Ein1 + eff * A * Is * 6 * 60;
end

%-- Days 2-5 (00:00-23:54, 6-min intervals) --
Ein2=0; Ein3=0; Ein4=0; Ein5=0;
for T = 1:240
    for day = 2:5
        Is = max(0, 1050 * cosd(Solar(T, day)));
        E  = eff * A * Is * 6 * 60;
        switch day
            case 2, Ein2 = Ein2 + E;
            case 3, Ein3 = Ein3 + E;
            case 4, Ein4 = Ein4 + E;
            case 5, Ein5 = Ein5 + E;
        end
    end
end

%-- Day 6: precompute Ein6 vs finish time (minute-resolution, 691-841) --
Ein6 = zeros(151, 1);
for TimeInc = 691:841
    E = 0;
    for T = 1:TimeInc
        Is = max(0, 1050 * cosd(SolarFinal(T)));
        E  = E + eff * A * Is * 60;
    end
    Ein6(TimeInc - 690) = E;
end

%% Helper: compute motor-output power for scalar speed v (m/s) and slope

function Pout = motorPower(v, Cd, p, vw, alpha, Crr, m, g, theta)
    % Mechanical power at wheel
    Pm  = v * (0.5*Cd*p*(v + vw*cosd(alpha))^2 + Crr*m*g + m*g*sind(theta));
    % Motor efficiency (same formula as original)
    RPM  = (v * 3.6) / (0.62 * pi * 60 / 1000);
    w    = (2*pi/60) * RPM;
    if w > 0
        effm = (w / (w + 0.1765*(Pm/w))) * 0.985;
    else
        effm = 0.985;
    end
    Pout = Pm / effm;
end

%% Helper: binary search for maximum speed on a leg
%
%   find max v (km/h) in [v_lo, v_hi] such that:
%       SoC_after = SoC_before - Pout*t_drive + Ein_leg  >=  SoC_min
%   AND t_drive <= t_max  (lateness constraint)
%
%   Returns: best_v_kmh, best_SoC_after, best_late_min

function [best_v, best_SoC, best_late] = maxSpeedSearch( ...
        SoC_before, distance_km, Ein_leg, ...
        t_nom_s, maxLate_min, ...
        SoC_min, battfull, ...
        Cd, p, vw, alpha, Crr, m, g, theta, SpeedIncrease)

    % t_nom_s  : nominal driving time at zero lateness (s)
    % maxLate  : maximum allowed lateness (min)
    % We search speed in [v_min, v_cap] where v_cap drives t_nom+maxLate

    v_cap = SpeedIncrease + distance_km / ((t_nom_s + maxLate_min*60) / 3600); % km/h (slowest allowed)
    v_hi  = 150;   % absolute upper cap (km/h) - physically unreachable but safe
    v_lo  = v_cap; % slowest speed that satisfies the time window

    best_v   = NaN;
    best_SoC = NaN;
    best_late = NaN;

    % Tolerance: 0.01 km/h
    for iter = 1:30
        v_mid = (v_lo + v_hi) / 2;
        v_ms  = v_mid / 3.6;

        t_drive = (distance_km / v_mid) * 3600; % seconds
        late    = (t_drive - t_nom_s) / 60;     % minutes late (can be negative = early)

        % Clamp: if faster than nominal, lateness = 0 (arrive early -> fine)
        late = max(late, 0);

        if late > maxLate_min
            % Too slow -> increase speed
            v_lo = v_mid;
            continue;
        end

        Pout    = motorPower(v_ms, Cd, p, vw, alpha, Crr, m, g, theta);
        SoC_after = SoC_before - Pout * t_drive + Ein_leg;
        SoC_after = min(SoC_after, battfull); % cap at full battery

        if SoC_after >= SoC_min
            % Feasible: try going faster
            best_v    = v_mid;
            best_SoC  = SoC_after;
            best_late = late;
            v_lo = v_mid;   % search faster half
        else
            % Infeasible: too fast, uses too much energy -> slow down
            v_hi = v_mid;
        end
    end
end

%% Leg 1: Darwin -> Tennant Creek  (Day 1 10:00 to end of Day 2)

d1          = 988;                         % km
t1_nom_s    = tpds_first + tpds_full - 1.5*3600;  % nominal time (s)
Ein_leg1    = Ein1 + Ein2;                 % solar energy available during leg 1
SoC0        = battfull;                    % start full

[v1, SoC1, late1] = maxSpeedSearch( ...
    SoC0, d1, Ein_leg1, ...
    t1_nom_s, maxLate1, ...
    SoC_min, battfull, ...
    Cd, p, vw, alpha, Crr, m, g, theta1, SpeedIncrease);

%% Leg 2: Tennant Creek -> Coober Pedy  (Day 3 + Day 4)

d2          = 2183 - d1;                   % km
t2_nom_s    = (tpdh_full*2 - 0.5) * 3600; % nominal time (s)
Ein_leg2    = Ein3 + Ein4;

[v2, SoC2, late2] = maxSpeedSearch( ...
    SoC1, d2, Ein_leg2, ...
    t2_nom_s, maxLate2, ...
    SoC_min, battfull, ...
    Cd, p, vw, alpha, Crr, m, g, theta2, SpeedIncrease);

%% Leg 3: Coober Pedy -> Adelaide  (Day 5 full + Day 6 partial)
% Ein6 depends on finishing time, which depends on speed -> use v3 guess
% Iterate once: estimate v3 without Ein6, then refine with corresponding Ein6

d3       = 3020 - d2 - d1;                % km
t3_nom_s = (tpdh_last + tpdh_full) * 3600;

% First pass: ignore Ein6 (conservative lower bound)
[v3_est, ~, late3_est] = maxSpeedSearch( ...
    SoC2, d3, Ein5, ...
    t3_nom_s, maxLate3, ...
    SoC_min, battfull, ...
    Cd, p, vw, alpha, Crr, m, g, theta3, SpeedIncrease);

% Determine which Ein6 index matches estimated finish time
t3_drive_est = (d3 / v3_est) * 3600;  % s
late3_idx    = round(max(0, min(150, (t3_drive_est - t3_nom_s)/60)));
Ein6_est     = Ein6(late3_idx + 1);

% Second pass: with estimated Ein6
[v3, SoC3, late3] = maxSpeedSearch( ...
    SoC2, d3, Ein5 + Ein6_est, ...
    t3_nom_s, maxLate3, ...
    SoC_min, battfull, ...
    Cd, p, vw, alpha, Crr, m, g, theta3, SpeedIncrease);

%% Output

fprintf('\n========== BWSC Energy-Based Maximum Speed Model ==========\n\n');
fprintf('Parameters: Cd=%.3f, Crr=%.4f, Mass=%dkg\n\n', Cd, Crr, m);

if isnan(v1) || isnan(v2) || isnan(v3)
    fprintf('WARNING: No feasible solution found on one or more legs.\n');
    fprintf('The battery cannot sustain travel within the allowed time window.\n');
    fprintf('Consider reducing SoC_min or checking solar/battery parameters.\n\n');
end

fprintf('--- Leg 1: Darwin -> Tennant Creek (%.0f km) ---\n', d1);
if ~isnan(v1)
    fprintf('  Max average speed : %.2f km/h\n', v1);
    fprintf('  Lateness at TC    : %.1f min\n', late1);
    fprintf('  SoC at arrival    : %.2f%%\n\n', (SoC1/battfull)*100);
else
    fprintf('  No feasible speed found.\n\n');
end

fprintf('--- Leg 2: Tennant Creek -> Coober Pedy (%.0f km) ---\n', d2);
if ~isnan(v2)
    fprintf('  Max average speed : %.2f km/h\n', v2);
    fprintf('  Lateness at CP    : %.1f min\n', late2);
    fprintf('  SoC at arrival    : %.2f%%\n\n', (SoC2/battfull)*100);
else
    fprintf('  No feasible speed found.\n\n');
end

fprintf('--- Leg 3: Coober Pedy -> Adelaide (%.0f km) ---\n', d3);
if ~isnan(v3)
    fprintf('  Max average speed : %.2f km/h\n', v3);
    fprintf('  Lateness at ADL   : %.1f min\n', late3);
    fprintf('  Final SoC         : %.2f%%\n\n', (SoC3/battfull)*100);
else
    fprintf('  No feasible speed found.\n\n');
end

fprintf('============================================================\n');
fprintf('Total race distance : %.0f km\n', d1+d2+d3);
fprintf('Sensitivity check   : change Cd or Crr and re-run ->\n');
fprintf('  speeds and SoC values will now respond accordingly.\n');
fprintf('============================================================\n\n');