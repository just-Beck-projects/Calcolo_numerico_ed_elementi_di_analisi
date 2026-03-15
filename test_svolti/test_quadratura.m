%% test integrazione (quadratura)
% PARTE 1 - INTEGRALI SINGOLI

%% appello 1 2021 - stima errore commesso in base a p, M

clear
clc

p = 2;
e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = ((M1/M2)^p)*e1
% 1e-3 -> giusto

% non serve conoscere né estremi intervallo né formula
% so che p = 2 -> err proporzionale ad H^2
% so che H = b-a/M -> err proporzionale a 1/M^2
% scrivo le due espressioni, semplifico e resta la formula sopra


%% appello 2 2021 - stima errore da sottointervalli

clear
clc

p = 2;      %in questo caso dice pmedcomp (che ha p=2)
e1 = 0.1;
M1 = 20;
M2 = 40;
e2 = ((M1/M2)^p)*e1
% 0.0250 -> giusto

%% appello 3 2021 - applicazione trapcomp
clear
clc

a = -1;
b = 3;
N = 4;
f = @(x) sqrt(1+x);
I = trapcomp(a,b,N,f)      %trapezio
% 5.1463 -> giusto

%% appello 3 2021 - stima errore con M e p, simpson
clear
clc
p = 4;
e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = ((M1/M2)^p)*e1
% 1e-5 -> giusto

%% appello 4 2021 - stima errore con M e p, pmed
clear
clc
p = 2;
e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = ((M1/M2)^p)*e1
% 1e-3 -> giusto

%% itinere 2021 - stima p conoscendo M ed errori

clear
clc

e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = 1e-4;
base = M1/M2;
val = e1/e2;
% p = log_(M1/M2)[e1/e2]
% log_a(b) = log_c(b)/log_c(a)
p = abs(log(val)/log(base))
% p = 3 -> in realtà senza "abs" trovo -3, ma boh

%% PARTE 2 - INTEGRALI DOPPI

%% appello 1 2021 - integrale doppio su rettangolo, con pmedcomp

clear
clc

f = @(x,y) exp(2.*x+y);         %funzione 2 variabili
a = 0;                          %estremi vari
b = 1;
c = 0;
d = 1;
M = 4;                          %numero sottointervalli

N = M/2;                        
%4 rettangoli totali = metà degli intervalli per asse

hx = (b-a)/N;
xk = [ a + hx / 2 : hx : b - hx / 2 ]; %punti medi lungo x

hy = (d-c)/N;
yk = [ c + hy / 2 : hy : d - hy / 2 ]; %punti medi lungo y

sum_f = 0;          %somma valori di f nei punti medi
for i = 1:N
    for j = 1:N
        sum_f = sum_f + f(xk(i),yk(j));
    end
end

% I = (((b-a)*(d-c))/M)*(f(xk(1),yk(1)) + f(xk(1),yk(2)) +...
%     f(xk(2),yk(1)) + f(xk(2),yk(2)))
I2 = (((b-a)*(d-c))/M)*sum_f
% 5.2124 in entrambi i casi -> giusto

%% appello 2 2021 - integrale doppio su triangolo, pmedcomp

clear
clc

P1 = [0,0];
P2 = [1,0];
P3 = [0,1];
% P_bar = 1/3*sum(P(i))
f = @(x,y) exp(2.*x+y);             %funzione 2 variabili
P_i = [P1; P2; P3];                 %coordinate punti

P_bar_x = (1/3) * sum(P_i(:,1));    %coord. x baricentro
P_bar_y = (1/3) * sum(P_i(:,2));    %coord. y baricentro

T = 1/2;                            %area, calcolata a mano
f_bar = f(P_bar_x, P_bar_y);
I = abs(T)*f_bar
% 1.3591 -> giusto

%% appello 3 2021 - integrale doppio con gauss-legendre
% formule date per nodi e pesi di quadratura

clear
clc
a = 0;
b = 1;
c = 0;
d = 1;
f = @(x,y) exp(x+3.*y);                 %funzione 2 variabili
p_1 = -1/sqrt(3);                       %pesi di quadratura
p_2 = 1/sqrt(3);
xk = zeros(1,2);                       %nodi lungo x
xk(1,1) = ((a+b)/2) + (((b-a)/2)*p_1);
xk(1,2) = ((a+b)/2) + (((b-a)/2)*p_2);
yk = zeros(1,2);                       %nodi lungo y
yk(1,1) = ((c+d)/2) + (((d-c)/2)*p_1);
yk(1,2) = ((c+d)/2) + (((d-c)/2)*p_2);

sum_f = 0;                              %somma valori di f 
for i = 1:2
    for j = 1:2
        sum_f = sum_f + f(xk(i),yk(j));
    end
end

I = (((b-a)*(d-c))/4)*sum_f
% 10.7713 -> giusto

%% itinere 2021 - integrale doppio con trapezi

clear
clc

a = 0;
b = 1;
c = 0;
d = 1;
f = @(x,y) 2.^(x+3.*y);                     %funzione 2 variabili
sum_f = f(a,c) + f(a,d) + f(b,c) + f(b,d);  %conviene scrivere direttamente così

I = (((b-a)*(d-c))/4)*sum_f
% 6.7500 -> giusto