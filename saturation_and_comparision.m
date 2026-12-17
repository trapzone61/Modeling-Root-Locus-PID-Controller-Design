
clear; clc; close all;


M = 2.0; m = 0.1; l = 0.5; g = 9.81;
a0 = (M + m)*g / (M*l); 
s = tf('s');
G = 1 / (s^2 - a0);


Kp = 120; Ki = 225; Kd = 15; Tf = 0.01;
u_lim = 150; 


tspan = 0:0.001:4;
x0 = [0; 0; 0; 0]; 
opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);

[t_u, x_u] = ode45(@(t,x) cl_ode(t, x, a0, Kp, Ki, Kd, Tf, inf), tspan, x0, opts);
[t_s, x_s] = ode45(@(t,x) cl_ode(t, x, a0, Kp, Ki, Kd, Tf, u_lim), tspan, x0, opts);


u_unsat = calc_u(x_u, Kp, Ki, Kd, Tf, inf);
u_sat   = calc_u(x_s, Kp, Ki, Kd, Tf, u_lim);


figure('Color', 'w', 'Position', [100, 80, 750, 560]);

subplot(2,1,1);
plot(t_u, x_u(:,1), 'b-', 'LineWidth', 1.8); hold on;
plot(t_s, x_s(:,1), 'r--', 'LineWidth', 1.8);
yline(1.0, 'k:', 'LineWidth', 1);
title('(a) Unsaturated vs. Saturated Unit-Step Response');
ylabel('Angle \theta (rad)');
legend('Unsaturated (Linear)', 'Saturated (\pm150 N)', 'Reference', 'Location', 'southeast');
grid on; xlim([0 4]);

subplot(2,1,2);
plot(t_u, u_unsat, 'b-', 'LineWidth', 1.5); hold on;
plot(t_s, u_sat, 'r--', 'LineWidth', 1.8);
yline(u_lim, 'k--', 'Upper Bound (+150 N)');
yline(-u_lim, 'k--', 'Lower Bound (-150 N)');
title('(b) Corresponding Plant Control Inputs with Actuator Bounds');
xlabel('Time (s)'); ylabel('Control Force u (N)');
legend('Unsaturated u(t)', 'Saturated u_{sat}(t)', 'Location', 'northeast');
ylim([-200 300]); grid on; xlim([0 4]);


opts_pid = pidtuneOptions('PhaseMargin', 65);
[C_tune, info_tune] = pidtune(G, 'PIDF', opts_pid);

Cf_rl = Kp + Ki/s + (Kd*s)/(Tf*s + 1);
T_rl   = feedback(Cf_rl*G, 1);
T_tune = feedback(C_tune*G, 1);
Tu_rl   = feedback(Cf_rl, G);
Tu_tune = feedback(C_tune, G);

[y_rl, t_c]   = step(T_rl, tspan);
[y_tn, ~]     = step(T_tune, tspan);
u_rl_c        = step(Tu_rl, tspan);
u_tn_c        = step(Tu_tune, tspan);

st_rl = stepinfo(y_rl, t_c);
st_tn = stepinfo(y_tn, t_c);

fprintf('--- TABLE 3: ROOT-LOCUS vs MATLAB PID TUNER ---\n');
fprintf('PID Tuner Gains -> Kp: %.2f, Ki: %.2f, Kd: %.2f, Tf: %.4f\n', ...
    C_tune.Kp, C_tune.Ki, C_tune.Kd, C_tune.Tf);
fprintf('Metric      | Root-Locus | PID Tuner\n');
fprintf('tr (s)      | %.4f     | %.4f\n', st_rl.RiseTime, st_tn.RiseTime);
fprintf('ts (s)      | %.4f     | %.4f\n', st_rl.SettlingTime, st_tn.SettlingTime);
fprintf('OS (%%)      | %.2f       | %.2f\n', st_rl.Overshoot, st_tn.Overshoot);
fprintf('max |u| (N) | %.2f     | %.2f\n', max(abs(u_rl_c)), max(abs(u_tn_c)));


function dxdt = cl_ode(~, x, a0, Kp, Ki, Kd, Tf, u_lim)
    r = 1.0;
    e = r - x(1);
    u_raw = Kp*e + Ki*x(3) + (Kd/Tf)*(e - x(4));
    u = max(-u_lim, min(u_lim, u_raw));
    dxdt = [x(2);
            a0*x(1) + u;
            e;
            (e - x(4))/Tf];
end

function u_vec = calc_u(X, Kp, Ki, Kd, Tf, u_lim)
    e = 1.0 - X(:,1);
    u_raw = Kp*e + Ki*X(:,3) + (Kd/Tf)*(e - X(:,4));
    u_vec = max(-u_lim, min(u_lim, u_raw));
end