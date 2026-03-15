function [h_max] = heun_h_max(A)
% funzione che calcola il valore massimo di h
% che garantisce l'assoluta stabilità del metodo di Heun
% 
% INPUT
% A         matrice del sistema
% 
% OUTPUT
% 
% h_max     valore massimo calcolato
%
% vale sia per autovalori reali che complessi 

% definisco funzione di stabilità
fs = @(z) 1 + (z.^2)/2 + z;

% calcolo gli autovalori della matrice A 
lambda = eig(A);

% definisco la regione di assoluta stabilità
a = 0;
b = 2;
x_dis = linspace (a,b,100000); 

% calcolo h_v
% h_v = [];               %vettore in cui salvo valori di h 
h_m_v = [];

for i = 1:max(size(lambda))
    h_v = x_dis.*lambda(i);      %cerco h*lambda
    for j = 1: max(size(x_dis))
        if abs(fs(h_v(j))) -1 < 1e-10
            h_m_t = x_dis(j);       %salvo temporaneamente h
        end
    end
    h_m_v = [h_m_v h_m_t]; 
end
h_max = min(h_m_v);           %min perchè ho usato segni positivi

end