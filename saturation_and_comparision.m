
clear; clc; close all;


M = 2.0; m = 0.1; l = 0.5; g = 9.81;
a0 = (M + m)*g / (M*l); % 20.601
s = tf('s');
G = 1 / (s^2 - a0);


Kp = 315;
Ki = 450;
Kd = 45;
Tf = 0.01;
Cf = Kp + Ki/s + (Kd*s)/(Tf*s + 1);


t = 0:0.001:4;
u_lim = 150;          
x0 = [0; 0; 0; 0];    
opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);


[t_u, x_u] = ode45(@(t,x) cl_ode(t, x, a0, Kp, Ki, Kd, Tf, inf),   t, x0, opts);
[t_s, x_s] = ode45(@(t,x) cl_ode(t, x, a0, Kp, Ki, Kd, Tf, u_lim), t, x0, opts);

u_unsat = calc_u(x_u, Kp, Ki, Kd, Tf, inf);
u_sat   = calc_u(x_s, Kp, Ki, Kd, Tf, u_lim);


f4 = figure('Color', 'w', 'Position', [100, 80, 750, 520]);
try theme(f4, 'light'); catch, end

subplot(2,1,1);
plot(t_u, x_u(:,1), 'b-',  'LineWidth', 1.6); hold on;
plot(t_s, x_s(:,1), 'r--', 'LineWidth', 1.6);
yline(1.0, 'k:');
title('(a) Unsaturated vs. Saturated Unit-Step Response');
ylabel('Angle \theta (rad)');
legend('Unsaturated (Linear)', 'Saturated (\pm150 N)', 'Reference', 'Location', 'southeast');
grid on; xlim([0 4]);

subplot(2,1,2);
plot(t_u, u_unsat, 'b-',  'LineWidth', 1.4); hold on;
plot(t_s, u_sat,   'r--', 'LineWidth', 1.6);
yline( u_lim, 'k--', 'Upper Bound (+150 N)');
yline(-u_lim, 'k--', 'Lower Bound (-150 N)');
title('(b) Corresponding Plant Control Inputs with Actuator Bounds');
xlabel('Time (s)');
ylabel('Control Force u (N)');
legend('Unsaturated u(t)', 'Saturated u_{sat}(t)', 'Location', 'northeast');
ylim([-250 350]);
grid on; xlim([0 4]);

exportgraphics(f4, 'Figure4_Saturation.png', 'Resolution', 300);


T_rl  = feedback(Cf*G, 1);
Tu_rl = feedback(Cf, G);
y_rl  = step(T_rl, t);
u_rl  = step(Tu_rl, t);
st_rl = stepinfo(y_rl, t);
ess_rl = abs(1 - y_rl(end)) * 100;

opts_pid = pidtuneOptions('PhaseMargin', 65);
[C_tune, ~] = pidtune(G, 'PIDF', opts_pid);
T_tn  = feedback(C_tune*G, 1);
Tu_tn = feedback(C_tune, G);
y_tn  = step(T_tn, t);
u_tn  = step(Tu_tn, t);
st_tn = stepinfo(y_tn, t);
ess_tn = abs(1 - y_tn(end)) * 100;

fprintf('--- TABLE 3: ROOT-LOCUS PID vs. MATLAB PID TUNER ---\n');
fprintf('Metric / Parameter  | Root-Locus PID | MATLAB pidtune\n');
fprintf('-----------------------------------------------------\n');
fprintf('Kp                  | %14.2f | %14.2f\n', Kp, C_tune.Kp);
fprintf('Ki                  | %14.2f | %14.2f\n', Ki, C_tune.Ki);
fprintf('Kd                  | %14.2f | %14.2f\n', Kd, C_tune.Kd);
fprintf('Rise Time tr (s)    | %14.4f | %14.4f\n', st_rl.RiseTime, st_tn.RiseTime);
fprintf('Settling Time ts(s) | %14.4f | %14.4f\n', st_rl.SettlingTime, st_tn.SettlingTime);
fprintf('Overshoot %%OS (%%)   | %14.2f | %14.2f\n', st_rl.Overshoot, st_tn.Overshoot);
fprintf('Steady-State Err(%%) | %14.2f | %14.2f\n', ess_rl, ess_tn);
fprintf('Peak Effort |u| (N) | %14.2f | %14.2f\n', max(abs(u_rl)), max(abs(u_tn)));


function dxdt = cl_ode(~, x, a0, Kp, Ki, Kd, Tf, u_lim)
    e = 1.0 - x(1);
    u_raw = Kp*e + Ki*x(3) + (Kd/Tf)*(e - x(4));
    u = max(-u_lim, min(u_lim, u_raw));
    dxdt = [x(2); a0*x(1) + u; e; (e - x(4))/Tf];
end

function u_vec = calc_u(X, Kp, Ki, Kd, Tf, u_lim)
    e = 1.0 - X(:,1);
    u_raw = Kp*e + Ki*X(:,3) + (Kd/Tf)*(e - X(:,4));
    u_vec = max(-u_lim, min(u_lim, u_raw));
end
