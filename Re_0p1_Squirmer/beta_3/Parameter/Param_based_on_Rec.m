clc 
clear all 
close all 

r = 20; 
nu0 = 0.1; 


% Rec = [50 75 100 125 150 175 200]
% Rec = 50; 
% Rep = 0.5; 


Rec = 75; 
k = 0.1; % a/H 
H = r/k; 

Uwall = Rec*nu0/H 

Ma = Uwall/(1/sqrt(3))

Rep = Rec*k^2