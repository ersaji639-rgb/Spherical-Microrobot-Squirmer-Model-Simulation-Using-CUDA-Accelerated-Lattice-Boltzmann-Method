clc;
clear all;
close all;

% Shear flow
B1 = 0.001*10; 
rad = 15;
Us = (2/3)*B1; 
ts = rad/Us;

% Analytical time and values
t_analy = 4:0.25:6;  % Time vector
beta_0_Analy = 1.0213382751005751 * ones(size(t_analy)); 
beta_3_Analy = 0.8597994211579146 * ones(size(t_analy));
beta_m3_Analy = 1.3092242473710765* ones(size(t_analy)); 




% Load numerical data
d1 = importdata('beta_0.txt');
d2 = importdata('beta_m3.txt');
d3 = importdata('beta_3.txt');


% Normalize velocity and time
Ux1 = d1(:,4)/Us; 
t1 = ((0:length(Ux1)-1))/ts;

Ux2 = d2(:,4)/Us; 
t2 = ((0:length(Ux2)-1))/ts;

Ux3 = d3(:,4)/Us; 
t3 = ((0:length(Ux3)-1))/ts;

% Plotting
figure('Units', 'inches', 'Position', [1 1 6 4]);

hold on;
% plot(t2, Ux2, '-r', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = -3.0 $');
% plot(t1, Ux1, '-g', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = 0.0 $');
% plot(t3, Ux3, '-b', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = 3.0 $'); 
% 
% % Analytical line
% plot(t_analy, beta_0_Analy, 'k--', 'LineWidth', 2, 'DisplayName', 'Analytical $\beta = 0.0$');
% plot(t_analy, beta_3_Analy, 'k--', 'LineWidth', 2, 'DisplayName', 'Analytical $\beta = 3.0$'); 
% plot(t_analy, beta_m3_Analy, 'k--', 'LineWidth', 2, 'DisplayName', 'Analytical $\beta = -3.0$');



plot(t2, Ux2, '-r', 'LineWidth', 2);
plot(t1, Ux1, '-g', 'LineWidth', 2);
plot(t3, Ux3, '-b', 'LineWidth', 2); 

% Analytical line
plot(t_analy, beta_0_Analy, 'k--', 'LineWidth', 2);
plot(t_analy, beta_3_Analy, 'k--', 'LineWidth', 2); 
plot(t_analy, beta_m3_Analy, 'k--', 'LineWidth',2);



legend({'$Re_{Sq} = 0.1, \beta = -3.0 $','$Re_{Sq} = 0.1, \beta = 0.0 $','$Re_{Sq} = 0.1, \beta = 3.0 $','$Analytical $'}, ...
    'Interpreter', 'latex', 'Location', 'best', 'FontSize', 12, 'Box', 'on');




xlabel('$t^{*}$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$U_{x}^{*}$', 'Interpreter', 'latex', 'FontSize', 14);
legend('Interpreter', 'latex', 'Location', 'best');
legend boxon;

box on;
grid on;  % optional
set(gca, 'FontSize', 12, 'LineWidth', 1.2, 'TickLabelInterpreter', 'latex');
xlim([0 5.6])
% Save figure
print(gcf, 'translation_velocity', '-djpeg', '-r600');
hold off;
