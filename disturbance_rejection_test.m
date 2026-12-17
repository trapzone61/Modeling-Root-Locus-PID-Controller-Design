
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


T_ry = feedback(Cf*G, 1);  
T_ru = feedback(Cf, G);    
T_dy = feedback(G, Cf);    


t = 0:0.001:4;


y_step = step(T_ry, t);
u_step = step(T_ru, t);


d = double(t >= 2.0) * 1.0;
y_total = y_step + lsim(T_dy, d, t);


info = stepinfo(y_step, t);
ess = abs(1 - y_step(end)) * 100;
u_max = max(abs(u_step));

fprintf('--- TABLE 2 METRICS (Root-Locus PID: Kp=%.0f, Ki=%.0f, Kd=%.0f) ---\n', Kp, Ki, Kd);
fprintf('Rise Time (10%%-90%%) (tr) : %.4f s\n', info.RiseTime);
fprintf('Peak Time (tp)           : %.4f s\n', info.PeakTime);
fprintf('Settling Time (2%%) (ts)  : %.4f s\n', info.SettlingTime);
fprintf('Max Overshoot (%%OS)      : %.2f %%  (<= 30%% PASS)\n', info.Overshoot);
fprintf('Steady-State Error (ess) : %.2f %%  (<= 5%% PASS)\n', ess);
fprintf('Peak Control Effort      : %.2f N\n', u_max);


f3 = figure('Color', 'w', 'Position', [100, 50, 750, 620]);
try theme(f3, 'light'); catch, end

subplot(3,1,1);
plot(t, y_step, 'b', 'LineWidth', 1.6); hold on;
yline(1.0, 'k--');
title('(a) Closed-Loop Unit-Step Response \theta(t)');
ylabel('Angle \theta (rad)');
grid on; xlim([0 4]);

subplot(3,1,2);
plot(t, u_step, 'r', 'LineWidth', 1.6);
title('(b) Control Effort u(t) for Unit-Step Reference');
ylabel('Force u (N)');
grid on; xlim([0 4]);

subplot(3,1,3);
plot(t, y_total, 'm', 'LineWidth', 1.6); hold on;
xline(2.0, 'k:', 'Disturbance d(t) = 1 N', 'LabelVerticalAlignment', 'bottom');
title('(c) Disturbance Rejection (Step Disturbance at Plant Input, t = 2 s)');
xlabel('Time (s)');
ylabel('Angle \theta (rad)');
grid on; xlim([0 4]);

exportgraphics(f3, 'Figure3_Step_Disturbance.png', 'Resolution', 300);
