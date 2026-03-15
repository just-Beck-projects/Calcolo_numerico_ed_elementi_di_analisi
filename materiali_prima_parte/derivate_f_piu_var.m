%% derivate di funzioni di più variabili

% NEWTON SISTEMI
% [alpha, k] = newton_sistemi(F, x0, nmax, toll)
%NEWTON SISTEMI [alpha, k] = newton_sistemig(F, x0, nmax, toll)
% es SU COME USARLO
% syms x1 x2
% % J=jacobian([x^2+y^2-2;exp(x-2)+y^3-2],[x,y]);
% x=[x1,x2];
% F=@(x) [x(1)^2+x(2)^2-2;exp(x(1)-2)+x(2)^3-2];
% %DF=@(x1,x2) [2*x1,2*x2;exp(x1-2),3*x2^2];
% x0=[1;1];
% nmax=1000;
% toll=10^(-6);

% jacobian è una funzione matlab

%% 
clear
clc

% funzione e  sue derivate calcolate a mano
Phi = @(y1,y2) 3*y1.^2 + y2.^2 -y1./4 -y2./6 +exp(-2*y1.*y2);
GradPhi = @(y1,y2) [6*y1-1/4-2*y2.*exp(-2*y1.*y2);...
                    2*y2-1/6-2*y1.*exp(-2*y1.*y2)];
HessPhi = @(y1,y2) [6+4*(y2.^2).*exp(-2*y1.*y2),...
                    -2.*exp(-2*y1.*y2)+4*y1.*y2.*exp(-2*y1.*y2);...
                    -2.*exp(-2*y1.*y2)+4*y1.*y2.*exp(-2*y1.*y2);...
                    2+4*(y1.^2).*exp(-2*y1.*y2)];

%% calcolo gradiente ed hessiana di f di due variabili

clear
clc
syms x y;
Phi_s = 3*x.^2 + y.^2 -x./4 -y./6 +exp(-2*x.*y);    %funzione
d_Phi_x = diff(Phi_s, x, 1);
d_Phi_x = matlabFunction(d_Phi_x);
d_Phi_y = diff(Phi_s, y, 1);
d_Phi_y = matlabFunction(d_Phi_y);
%derivate parziali del primo ordine, convertite in function handles

GradPhi_s = @(x,y) [d_Phi_x; d_Phi_y];  %funziona
% Phi_s = matlabFunction(Phi_s);
% GradPhi_s = matlabFunction(GradPhi_s); 
% non ha senso perchè ho già function handles

d2_Phi_x = diff(Phi_s, x, 2);
d2_Phi_x = matlabFunction(d2_Phi_x);
d2_Phi_y = diff(Phi_s, y, 2);
d2_Phi_y = matlabFunction(d2_Phi_y); 
% derivate parziali seconde, sempre come function handles

d_Phi_xy = diff(d_Phi_x, y, 1);
d_Phi_xy = matlabFunction(d_Phi_xy);
% d_Phi_yx = diff(d_Phi_y, x, 1);   %in alternativa
% d_Phi_yx = matlabFunction(d_Phi_yx);
% 
% derivate miste, uguali per teorema di Schwarz 

% costruisco hessiana
HessPhi_s = @(x,y) [d2_Phi_x, d_Phi_xy;
                    d_Phi_xy, d2_Phi_y];
