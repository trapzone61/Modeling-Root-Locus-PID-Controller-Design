
clear; clc; close all;


M = 2.0;    
m = 0.1;    
l = 0.5;   
g = 9.81;   

a0 = (M + m)*g / (M*l); % 20.601


A = [ 0,           1, 0, 0;
      a0,          0, 0, 0;
      0,           0, 0, 1;
     -(m/M)*g,     0, 0, 0 ];
B = [0; -1/(M*l); 0; 1/M];
C = [1, 0, 0, 0];
D = 0;

disp('--- Open-Loop Eigenvalues of Matrix A ---');
disp(eig(A));


s = tf('s');
G = 1 / (s^2 - a0);


z1 = 2;
z2 = 5;
Kd = 45;
Tf = 0.01;

Kp = Kd * (z1 + z2); % 315
Ki = Kd * z1 * z2;   % 450

Cf = Kp + Ki/s + (Kd*s)/(Tf*s + 1);
L_base = ((s + z1)*(s + z2)/s) * G;


T_ry = feedback(Cf*G, 1);

disp('--- Closed-Loop Poles, Damping Ratio (zeta), and Natural Frequency (wn) ---');
damp(T_ry);


f2 = figure('Color', 'w', 'Position', [100, 100, 700, 480]);
try theme(f2, 'light'); catch, end

rlocus(L_base); hold on;
sgrid([0.6 0.8], []);
cl_poles = pole(T_ry);
plot(real(cl_poles), imag(cl_poles), 'rs', 'MarkerSize', 8, 'LineWidth', 2);

title('Root Locus of PID-Compensated Inverted Pendulum (K_d = 45)');
xlabel('Real Axis (s^{-1})');
ylabel('Imaginary Axis (s^{-1})');
xlim([-60 10]);
ylim([-50 50]);
legend('Root Locus', 'Closed-Loop Poles (K_d = 45)', 'Location', 'northwest');
grid on;

exportgraphics(f2, 'Figure2_RootLocus.png', 'Resolution', 300);
