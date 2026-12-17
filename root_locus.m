
clear; clc; close all;

M = 2.0; m = 0.1; l = 0.5; g = 9.81;
s = tf('s');

G = 1 / (M*l*s^2 - (M+m)*g);
L_base = ((s + 3)*(s + 5)/s) * G;

Kd = 15;
Kp = 8 * Kd;   
Ki = 15 * Kd;  

C = Kp + Ki/s + Kd*s;
T = feedback(C*G, 1);

disp('--- Kapali Cevrim Kutuplari, Sonum Orani (zeta) ve Dogal Frekans (wn) ---');
damp(T);

figure('Color', 'w', 'Position', [100, 100, 700, 500]);
rlocus(L_base);
hold on;
sgrid([0.6 0.8], []); 


cl_poles = pole(T);
plot(real(cl_poles), imag(cl_poles), 'rs', 'MarkerSize', 8, 'LineWidth', 2);

title('Root Locus of PID-Compensated Inverted Pendulum (K_d = 15)');
xlabel('Real Axis (seconds^{-1})');
ylabel('Imaginary Axis (seconds^{-1})');
xlim([-15 6]);
ylim([-10 10]);
legend('Root Locus', 'Closed-Loop Poles (K_d = 15)', 'Location', 'northwest');
grid on;