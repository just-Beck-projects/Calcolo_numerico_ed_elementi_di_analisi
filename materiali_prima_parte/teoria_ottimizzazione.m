%% teoria capitolo ottimizzazione non vincolata

% metodo della sezione aurea

%% numero minimo di iterazioni (kmin) per avere err<toll
% err_k <= err_stim_k
% con err_stim_k = (b-a)/2*phi^k
% a,b estremi intervallo; phi = (1 + sqrt(5))/2
% ricavo k invertendo la formula

clear
clc

phi = (1 + sqrt(5))/2;      %rapporto aureo
a = 1;
b = 2;
toll = 1e-5;                %toll = err_k [nella formula]
n = (b-a)/(2*toll);         %definito a parte per semplificare dopo
k = ceil(log(n)/log(phi))   %definito così per formula di cambio base log
% k = log_phi(n) -> uso formule log perché non è definito in matlab
% ceil per avere numero intero

%% ampiezza intervallo sezione aurea al passo k

clear
clc

phi = (1 + sqrt(5))/2;      %rapporto aureo
a = 1;
b = 2;                      %estremi intervallo
k = 4;                      %passo a cui voglii calcolare I
I_k = (b-a)/(phi^k);        %ampiezza intervallo

% -> toll = I_k/2 -> stimatore errore è metà intervallo al passo k
%% es da lab - sezione aurea

clear
clc

f = @(y) -((y.^4)/2) + 4*(y.^3) -7*(y.^2) -4*y + 10;
a = -1;
b = 3;

% rappresentazione grafica
x_dis = a:0.01:b;           %intervallo
plot(x_dis, f(x_dis))
figure(1)

% applicazione funzione
tol = 1e-6;
nmax = 100;
[xv,k,errv] = sezione_aurea(f,a,b,tol,nmax);

% valutazione errore reale vs stimato
% ciclo for per calcolare errore reale
err_r = ones(1,size(xv,2));     %vettore errori reali
x_ex = 2;                       %soluzione esatta
for i = 1:size(xv,2)
    err_r(i) = abs(xv(i)-x_ex);
end

kv = 1:(k+1);                   %vettore del numero di iterazioni

figure(2)
semilogy(kv,errv, 'b');         %errore stimato al passo k
hold on
semilogy(kv,err_r, 'r');        %errore reale al passo k

%% metodo interpolazione quadratica - da implementare (nei lab non c'è)

%% teoria metodo di backtracking

% CONDIZIONI DI WOLFE
% 1 - regola di Armijo [o di sufficiente decrescita]
% Phi(x_k + alpha_k*d_k) <= Phi(x_k) + c1*alpha_k*d_k'*GradPhi(x_k);
% con 0<c1<1;
% garantisce che alpha_k non sia troppo grande o piccolo
% 
% applicato nell'algoritmo:
% cond_wolfe = Phi(x_k(1) + alpha_k*d_k(1), x_k(2) + alpha_k*d_k(2)) ...
%         <= Phi(x_k(1),x_k(2)) + c1*alpha_k*d_k'*GradPhi(x_k(1), x_k(2));
% 
% 2 - condizione di curvatura forte
% abs(GradPhi(x_k+ alpha_k*d_k)'*d_k) <= c2*abs(d_k'*GradPhi(x_k))
% con 0<c1<c2<1;
% evita passi troppo piccoli, oscillazioni e convergenza lenta
% 
% non verificata esplicitamente nel backtracking perchè non serve

%% template applicazione backtracking

clear
clc

% c1 e rho a scelta -> c1 \in (0,1); rho \in [1/10, 1/2]
Phi = @(x) 
GradPhi = @(x) 
x_k = 
d_k = 
c1 =
rho = 
nmax =
[alpha_k,it] = backtracking(Phi,GradPhi,x_k,d_k,c1,rho,nmax);

%% template applicazione gradiente e gradiente coniugato
% beta_k calcolato con criterio di Fletcher-Reeves
% Phi funzione in due dimensioni

% Valori di default passati a backtracking:
% c1_bt   = 1e-4; rho_bt  = 0.3; nmax_bt = 10;
% [controllare all'interno della funzione gradiente_coniugato_opt]

% caso A - applico backtracking, scelgo se usare grad o conjgrad
clear
clc
Phi = @(x)
GradPhi = @(x)
x0 = 
toll =
nmax = 
% flag_metodo = 'G';            %metodo del gradiente
% flag_metodo = 'FR';           %metodo del gradiente coniugato
[xvect,it] = gradiente_coniugato_opt(Phi,GradPhi,flag_metodo,x0,toll,nmax);

% caso B - scelgo se usare grad o conjgrad & se applicare backtracking o
% sezione aurea per la scelta di alpha_k
clear
clc
Phi = @(x)
GradPhi = @(x)
x0 = 
toll =
nmax = 
% flag_metodo = 'G';            %metodo del gradiente
% flag_metodo = 'FR';           %metodo del gradiente coniugato

% flag_alpha = 'SA';              %sezione aurea
% flag_alpha = 'BT';              %backtracking
[xvect,it] = gradiente_coniugato_opt_BT_SA(Phi,GradPhi,flag_metodo,flag_alpha,x0,toll,nmax);

%% promemoria per sistemi - funzioni vettoriali 

% SCRIPT CHE FUNZIONA PER METODO GRADIENTE
clear
clc

cl0 = 0;
cl_alpha = 5;
cl_delta = 0.3;
cd0 = 0.02;
cd_alpha = 0.5;
cd_delta = 0.05;
Phi = @(y1, y2) -1*(cl0 + cl_alpha*y1+ cl_delta*y2)./(cd0 + cd_alpha*y1.^2+ cd_delta*y2.^2);
GradPhi = @(y1,y2) [(500*(50*(y1.^2)+6*y1.*y2-5*(y2.^2)-2))./...
                    ((50*(y1.^2)+5*(y2.^2)+2).^2); ...
                    (10*(-150*(y1.^2)+500*y1.*y2+15*(y2.^2)-6))./...
                    ((50*(y1.^2)+5*(y2.^2)+2).^2)];
% in pratica, chiamare le due variabili y1 e y2 + scrivere nell'ordine

% MEGLIO DI NO (ALMENO PER GRADIENTE - PERò IN TEORIA VA PER NEWTON)
% F = @(x) [x(1).^2+x(2).^2-2;  exp(x(1)-2)+(x(2).^3)-2];
% Jf = @(x) [2*x(1) 2*x(2); exp(x(1)-2) 3*(x(2).^2)];
% conviene definire x come un solo vettore
% e chiamare le componenti x(1), x(2), ecc
% [si può fare anche con y ma rischio errori]
%  [IN REALTà SERVE PER NEWTON PER SISTEMI DI FUNZIONI IN UNA VARIABILE]

%% template costruzione gradiente ed hessiana
% per f di due variabili, con syms, ottenendo function handles

clear
clc
syms x y;
Phi_s = 3*x.^2 + y.^2 -x./4 -y./6 +exp(-2*x.*y);    %funzione

d_Phi_x = diff(Phi_s, x, 1);
d_Phi_x = matlabFunction(d_Phi_x);
d_Phi_y = diff(Phi_s, y, 1);
d_Phi_y = matlabFunction(d_Phi_y);
GradPhi_s = @(x,y) [d_Phi_x; d_Phi_y];

d2_Phi_x = diff(Phi_s, x, 2);
d2_Phi_x = matlabFunction(d2_Phi_x);
d2_Phi_y = diff(Phi_s, y, 2);
d2_Phi_y = matlabFunction(d2_Phi_y); 
d_Phi_xy = diff(d_Phi_x, y, 1);
d_Phi_xy = matlabFunction(d_Phi_xy);
% d_Phi_yx = diff(d_Phi_y, x, 1);   %in alternativa
% d_Phi_yx = matlabFunction(d_Phi_yx);
HessPhi_s = @(x,y) [d2_Phi_x, d_Phi_xy;
                    d_Phi_xy, d2_Phi_y];

% eventualmente:
% Phi_s = matlabFunction(Phi_s);

% ATTENZIONE:
% non si possono costruire gradphi e hessphi come array di funzioni
% [nel senso che Matlab dà errore]
% quindi conviene scrivere esplicitamente le componenti di vettore e
% matrice

%% applicazione newton esatto, newton con backtracking, bfgs

% definire phi,  gradphi, hessphi come sopra -> applicare syms,
% ma scrivere grad + hess a mano (array di funzioni non funzionano)
% ATTENZIONE agli spazi in grad + hess: 
% o metterli tutti o non metterne nessuno
% [es. NON scrivere (6*y -1/4 -2) -> SI:  (6*y - 1/4 - 2)]

% funzioni e parametri
x0 = [-0.14; 0.14];
toll = 1e-8;
nmax = 200;
[xvect_n,it_n] = newton_opt(GradPhi,HessPhi,x0,toll,nmax);
[xvect_nbk,it_nbk] = newton_opt_bk(Phi,GradPhi,HessPhi,x0,toll,nmax);
[xvect_bfgs,it_bfgs] = bfgs(Phi,GradPhi,x0,toll,nmax);

% plot soluzioni
% a1 = [-0.15 : 0.01: 0.25];       %asse y1, come vettore
% a2 = [-0.05 : 0.01: 0.35];       %asse y2, come vettore
% meglio non definire così -> con plot_phi è indifferente,
% ma plot_soluzioni ha bisogno di vettore contenente solo estremi
a1 = -0.15;
b1 = 0.25;
a2 = -0.05;
b2 = 0.35;
y1 = linspace(a1,b1,100);
y2 = linspace(a2,b2,100);
x_ex = [0.099299729019640, 0.179161952163217]'; %sol esatta
figure()
plot_phi(y1, y2, Phi, 'Metodo di newton esatto');
plot_soluzioni(Phi, xvect_n, [a1 b1], [a2 b2], x_ex);
figure()
plot_phi(y1, y2, Phi, 'Metodo di newton con backtracking');
plot_soluzioni(Phi, xvect_nbk,[a1 b1], [a2 b2], x_ex);
figure()
plot_phi(y1, y2, Phi, 'Metodo BFGS');
plot_soluzioni(Phi, xvect_bfgs, [a1 b1], [a2 b2], x_ex);

% Verifica effettiva che x_ex sia un minimo locale 
% (tendenzialmente da fare prima di applicare i vari metodi)
GradPhi_x_ex = GradPhi(x_ex(1),x_ex(2));
HessPhi_x_ex = HessPhi(x_ex(1),x_ex(2));

fprintf('Prima componente Grad(Phi) in x_ex = %.10f\n', GradPhi_x_ex(1));
fprintf('Seconda componente Grad(Phi) in x_ex = %.10f\n', GradPhi_x_ex(2));
fprintf('Minimo autovalore Hess(Phi) in x_ex = %f\n', min(eig(HessPhi(x_ex(1),x_ex(2)))));

% confronto errori + plot semilogy
err_n = zeros(size(xvect_n,2),1);
err_nbk = zeros(size(xvect_nbk,2),1);
err_bfgs   = zeros(size(xvect_bfgs,2),1);

for i = 1:size(xvect_n,2)
    err_n(i) = norm(x_ex - xvect_n(:,i));
end

for i = 1:size(xvect_nbk,2)
    err_nbk(i) = norm(x_ex - xvect_nbk(:,i));
end

for i = 1:size(xvect_bfgs,2)
    err_bfgs(i) = norm(x_ex - xvect_bfgs(:,i));
end

figure()
semilogy(err_n,'*-','LineWidth',2.5);
hold on;
grid on;
semilogy(err_nbk,'*-','LineWidth',2.5);
hold on;
grid on;
semilogy(err_bfgs,'*-','LineWidth',2.5);
legend('Newton esatto', 'Newton con backtracking','BFGS');
title('Confronto riduzione errori');
xlabel('#iterazioni');
ylabel('Errori');