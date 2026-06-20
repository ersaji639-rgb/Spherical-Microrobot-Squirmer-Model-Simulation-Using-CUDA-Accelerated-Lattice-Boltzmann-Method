clc;
clear all;
close all;
% Shear flow
B1 = 0.001; 
rad = 15;
Us = (2/3)*B1; 
ts = rad/Us;
 

d1 = importdata('beta_0.txt');
d2 = importdata('beta_m3.txt'); 
d3 = importdata('beta_3.txt');


Ux1 = d1(:,4)/Us; 
t1 = ((0:length(Ux1)-1))/ts;  

Ux2 = d2(:,4)/Us; 
t2 = ((0:length(Ux2)-1))/ts;  

Ux3 = d3(:,4)/Us; 
t3 = ((0:length(Ux3)-1))/ts;  


figure('Units', 'inches', 'Position', [1 1 6 4]); % 6x4 inch figure

hold on;
plot(t1,Ux1, '-g', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = 0.0 $'); 
plot(t2,Ux2, '-r', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = -3.0 $'); 
plot(t3,Ux3, '-b', 'LineWidth', 2, 'DisplayName', '$Re_{Sq} = 0.1, \beta = 3.0 $'); 


xlabel('$t^{*}$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$U_{x}^{*}$', 'Interpreter', 'latex', 'FontSize', 14);
legend('Interpreter', 'latex', 'Location', 'best');
legend boxon;

% Title and formatting
% title('Translation Velocity of Particle', 'Interpreter', 'latex', 'FontSize', 16);
% grid on;
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2, 'TickLabelInterpreter', 'latex');
xlim([0 0.5])
% Export the figure as a high-resolution JPG
print(gcf, 'translation_velocity', '-djpeg', '-r600');  % Save as 600 DPI JPG

hold off;