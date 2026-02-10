# MATLAB-code-for-Variable-Parameter-McCarthy-Muskingum-VPMM-Model
MATLAB code for  Variable Parameter McCarthy  Muskingum (VPMM) Model with the help of numerical
% Variable Parameter McCarthy-Muskingum (VPMM) Flood Routing
clear; clc;

%% 1. Input Parameters (Channel & Simulation)
L = 10000;          % Total Reach Length (m)
dx = 2000;          % Sub-reach length (m)
dt = 3600;          % Time step (seconds) - 1 hour
B = 50;             % Channel Width (m)
S0 = 0.001;         % Bed Slope (m/m)
n = 0.035;          % Manning's Roughness
num_reaches = L/dx; % Number of spatial steps

%% 2. Inflow Hydrograph (Example: Triangular Flood Pulse)
time = 0:dt:86400;  % 24-hour simulation
num_t = length(time);
Q_base = 50;        % Baseflow (m^3/s)
Q_peak = 250;       % Peak flow (m^3/s)
t_peak = 36000;     % Time of peak (10 hours)

% Generate Inflow Hydrograph
I = Q_base + (Q_peak - Q_base) * exp(-((time - t_peak).^2) / (2 * (10000^2)));

%% 3. Pre-allocate Output Matrix
% Rows: Space (reaches), Columns: Time
Q = zeros(num_reaches + 1, num_t);
Q(1, :) = I;        % Boundary condition: Set upstream inflow
Q(:, 1) = Q_base;   % Initial condition: Steady baseflow throughout reach

%% 4. VPMM Routing Loop
for i = 1:num_reaches
    for j = 1:num_t-1
        
        % Current reference flow for parameter calculation
        % Using average of known points (Upstream now, Upstream prev, Downstream prev)
        Q_ref = (Q(i, j+1) + Q(i, j) + Q(i+1, j)) / 3;
        
        % A. Calculate Flow Depth (y) using Manning's Equation
        % Q = (1/n) * B * y * (y)^(2/3) * S0^0.5 -> wide rectangular approx
        y = ( (n * Q_ref) / (B * sqrt(S0)) )^(3/5);
        
        % B. Calculate Kinematic Wave Celerity (ck)
        % ck = dQ/dA = (5/3) * Velocity
        v = Q_ref / (B * y);
        ck = (5/3) * v;
        
        % C. Calculate Variable K and Theta
        K = dx / ck;
        theta = 0.5 * (1 - Q_ref / (B * S0 * ck * dx));
        
        % Stability Clip: theta typically stays between 0 and 0.5
        theta = max(0, min(0.5, theta));
        
        % D. Calculate Routing Coefficients
        denom = K * (1 - theta) + 0.5 * dt;
        C1 = (-K * theta + 0.5 * dt) / denom;
        C2 = (K * theta + 0.5 * dt) / denom;
        C3 = (K * (1 - theta) - 0.5 * dt) / denom;
        
        % E. Compute Downstream Discharge
        Q(i+1, j+1) = C1 * Q(i, j+1) + C2 * Q(i, j) + C3 * Q(i+1, j);
        
        % Mass Balance Check (Optional)
        if Q(i+1, j+1) < 0, Q(i+1, j+1) = Q_base; end
    end
end

%% 5. Visualization

figure('Color', 'w');
plot(time/3600, Q(1, :), 'b', 'LineWidth', 2); hold on;
plot(time/3600, Q(end, :), 'r--', 'LineWidth', 2);
xlabel('Time (hours)');
ylabel('Discharge (m^3/s)');
legend('Inflow (Upstream)', 'Outflow (Downstream)');
title('VPMM Flood Routing Results');
grid on;
