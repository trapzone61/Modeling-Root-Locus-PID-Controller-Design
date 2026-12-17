
clear; clc; close all;


M = 2.0; m = 0.1; l = 0.5; g = 9.81;
s = tf('s');
G = 1 / (M*l*s^2 - (M+m)*g);


Kp = 120; Ki = 225; Kd = 15; Tf = 0.01;
Cf = Kp + Ki/s + (Kd*s)/(Tf*s + 1);


T_ry = feedback(Cf*G, 1);    
T_ru = feedback(Cf, G);      
T_dy = feedback(G, Cf);      


t = 0:0.001:4;


y_step = step(T_ry, t);
u_step = step(T_ru, t);


info = stepinfo(y_step, t);
ess = abs(1 - y_step(end)) * 100;
u_max = max(abs(u_step));

fprintf('--- TABLE 2 ICIN METRIKLER ---\n');
fprintf('Rise Time (tr)       : %.4f s\n', info.RiseTime);
fprintf('Peak Time (tp)       : %.4f s\n', info.PeakTime);
fprintf('Settling Time (ts)   : %.4f s\n', info.SettlingTime);
fprintf('Max Overshoot (%%OS)  : %.2f %%\n', info.Overshoot);
fprintf('Steady-State Error   : %.2f %%\n', ess);
fprintf('Peak Control Effort  : %.2f N\n', u_max);


d = double(t >= 2.0) * 1.0;
y_dist = lsim(T_dy, d, t);
y_total = y_step + y_dist; 


figure('Color', 'w', 'Position', [100, 50, 750, 680]);

subplot(3,1,1);
plot(t, y_step, 'b', 'LineWidth', 1.8); hold on;
yline(1.0, 'k--', 'LineWidth', 1);
title('(a) Closed-Loop Unit-Step Response \theta(t)');
ylabel('Angle \theta (rad)'); grid on;
xlim([0 4]);

subplot(3,1,2);
plot(t, u_step, 'r', 'LineWidth', 1.8);
title('(b) Control Effort u(t) for Unit-Step Reference');
ylabel('Force u (N)'); grid on;
xlim([0 4]);

subplot(3,1,3);
plot(t, y_total, 'm', 'LineWidth', 1.8); hold on;
xline(2.0, 'k:', 'Disturbance d(t) = 1 N', 'LabelVerticalAlignment', 'bottom');
title('(c) Disturbance Rejection Response (Step Disturbance at Plant Input, t = 2 s)');
xlabel('Time (s)'); ylabel('Angle \theta (rad)'); grid on;
xlim([0 4]);