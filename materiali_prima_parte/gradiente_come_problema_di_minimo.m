%% gradiente come problema di minimo
% ovvero T.E. appello 1 2022

clear
clc

% definisco il sistema
n = 100;
A = pentadiag([ 1 -11 20 -11 1], n);
x_ex = 2*ones(n,1);
b = A*x_ex;

%% punto 1 - verifica SDP

if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
    else
        disp('A non è definita positiva');
    end
else
    disp ('A non è simmetrica');
end

%if esterno: verifica se A è simmetrica
% cioè se la trasposta di A coincide con A stessa
% if interno: verifica se A è definita positiva
% cioè se i suoi autovalori sono maggiori di 0

% DEFINIZIONE CONDIZIONAMENTO SPETTRALE
% Il numero di condizionamento spettrale è il
% prodotto tra il raggio spettrale della 
% matrice A e il raggio spettrale della sua inversa.
% Dato che il raggio spettrale di A è
% l'autovalore di modulo massimo (lambda_max)
% e il raggio spettrale dell'inversa di A è
% l'autovalore di modulo minimo (lambda_min),
% il numero di condizionamento spettrale coincide
% con il rapporto tra lambda_max e lambda_min.
% [ K_spettr = rho(A)*rho(A_inv) ], cioè
% [ K_spettr = (max(abs(eig(A))))/(min(abs(eig(A)))) ].
% Inoltre, se la matrice A è definita positiva,
% il numero di condizionamento spettrale coincide
% con il numero di condizionamento in norma 2.
% Quest'ultimo, per definizione, è la radice quadrata
% del rapporto tra autovalore massimo e 
% autovalore minimo del prodotto tra A trasposta e A.
% [ K2 = sqrt((max(abs(eig(A'*A))))/(min(abs(eig(A'*A))))) ].
% Dato che in una matrice SDP, applicando tale formula,
% si otterrebbe la radice quadrata del rapporto
% tra lambda_max e lambda_min al quadrato,
% la coincidenza tra K2 e Kspettrale è evidente.

% calcolo il numero di condizionamento spettrale di A, con la definizione
lambda_max = max(abs(eig(A)));      %autovalore massimo
lambda_min = min(abs(eig(A)));      %autovalore minimo
Kspettr = (lambda_max/lambda_min);  % condizionamento spettrale

%% punto 2 - problema di minimo e direzione di discesa

% funzione energia del sistema
phi_en = @(y) 1/2*(y'*A*y) - y'*b;

% gradiente
grad_phi_en = @(y) -(b - A*y);

% definisco il residuo
res_f = @(y) b - A*y;         %corrisponde al gradiente cambiato di segno

% la funzione energia del sistema assume valore minimo 
% esattamente nel punto x_ex.
% In tale punto, il gradiente di phi si annulla.
% Ciò si può dedurre anche dal fatto che il residuo diventa nullo.
% infatti, valutando grad_phi_en in x_ex e res_f in x_ex
% si ottiene il vettore nullo.

min_f = grad_phi_en(x_ex);          %vale 0
min_r = res_f(x_ex);                %vale 0

% a questo punto valuto la funzione phi_en nel punto esatto
min_sis = phi_en(x_ex);             %vale -36

%definisco il punto in cui calcolare la direzione di discesa 
y_p = ones(n,1);

% calcolo la norma della direzione di discesa in tale punto
% (basta valutare la norma del gradiente della funzione energia in y_p)
d = norm(grad_phi_en(y_p));

%% punto 3 - stima iterazioni kmin per il metodo del gradiente
% e stima errore al passo kmin

% Per il metodo del gradiente vale 
% che ||e(k)||[A] <= (d^k)*||e(0)||[A],
% dove ||e(k)||[A] è l'errore al passo k in norma energia,
% ||e(0)||[A] è l'errore al passo 0 in norma energia,
% k è il passo considerato
%  e d è il fattore di abbattimento dell'errore.
% La norma energia di un vettore x è definita come sqrt(x'*A*x).
% Il fattore di abbattimento d è definito
% come (K(A)-1)/(K(A) +1),
% dove K(A) è il numero di condizionamento spettrale
% della matrice A, ovvero il rapporto tra autovalore
% massimo e autovalore minimo di A.
% 
% Il rapporto tra l'errore al passo k e l'errore al passo 0
% è dunque minore o uguale al fattore di abbattimento d, elevato alla k.
% ( ||e(k)||[A]/||e(0)||[A] <= d^k ).
% Dal momento che tale valore deve essere minore di una certa 
% tolleranza, per stimare kmin si assume che ||e(k)||[A]/||e(0)||[A] 
% sia pari alla tolleranza. Poi si calcola il logaritmo in 
% base d di tale valore, ottenendo kmin.

% stimo il fattore di abbattimento
d = (Kspettr - 1)/(Kspettr +1);     %fattore di abbattimento al passo 0

% calcolo kmin
toll = 1e-3;                        %tolleranza
% per le proprietà dei logaritmi,
% log_d(x) = log(x)/log(d)
% (e tale valore corrisponde a kmin)
kmin = log(toll)/log(d)

% A questo punto stimo l'errore in norma A al passo kmin
% corrispondente al prodotto tar l'errore al passo 0 in norma A
% e il fattore di abbattimento elevato alla kmin
x0 = b;                             %x al passo 0                            
err_0 = x0 - x_ex;                  %errore al passo 0
err_0_A = sqrt(err_0'*A*err_0);     %norma A di tale errore
err_k_A = d^kmin * err_0_A          %errore al passo k

%% punto 4 - applicazione metodo del gradiente

P = eye(n);
% x0 = b;
% toll = 1e-3; 
nmax = 1e5;
[x, k] = richardson(A, b, P, x0, toll, nmax);

% mostro il numero di iterazioni
k

% mostro la componente 1 di x
%(x = vettore n*1)
x1 = x(1,1)

% calcolo e mostro il residuo normalizzato al passo k
r    = b - A * x;
% oppure
% r = res_f(x);
res_nor  = norm(r) / norm(b)

%% punto 5 - gradiente precondizionato con parametro

% trovo il precondizionatore migliore

kvett = [];

for beta = [1/2:0.01:1]
    P = tridiag([-beta 2 -beta],n);
    lambda_max_p = max(abs(eig(P\A)));          %autovalore massimo
    lambda_min_p = min(abs(eig(P\A)));          %autovalore minimo
    Kspettr_p = (lambda_max_p/lambda_min_p);    %condizionamento spettrale
    kvett = [kvett, Kspettr_p];                 %vettore dei valori ottenuti
    if Kspettr_p == min(kvett)                  %salvo i valori ottimali
        beta_opt = beta;                        
        cond_min_p = Kspettr_p;
    end
end

% mostro il valore migliore di beta 
% e il numero di condizionamento spettrale corrispondente
beta_opt                                %valore ottimale
cond_min_p                              %condizionamento spettrale ottimale

% Se le matrici A e P sono SDP, il metodo del gradiente 
% converge per ogni scelta dell'iterata iniziale x0.
% Tuttavia la velocità di convergenza dipende dal
% numero di condizionamento spettrale della matrice P_inversa*A
% (ovvero P\A), che si ottiene calcolato il rapporto tra
% autovalore massimo e minimo di tale matrice.
% Infatti, per il metodo del gradiente, vale che 
% ||e(k)||[A] <= (d_p^k)*||e(0)||[A],
% dove ||e(k)||[A] è l'errore al passo k in norma energia,
% ||e(0)||[A] è l'errore al passo 0 in norma energia,
% k è il passo considerato
%  e d_p è il fattore di abbattimento dell'errore.
% La norma energia di un vettore x è definita come sqrt(x'*A*x).
% Il fattore di abbattimento d_p è definito
% come (K(P\A)-1)/(K(P\A) +1),
% dove K(P\A) è il numero di condizionamento 
% spettrale prima menzionato.
% 
% Più il numero di condizionamento spettrale 
% si avvicina a 1, più il fattore di abbattimento d
% tende a zero. Ciò si traduce in un aumento della velocità 
% di convergenza del metodo.
% 
% Da qui si deduce che il precondizionatore migliore
% sia quello con il numero di condizionamento spettrale minimo.

% Scelgo P usando beta_opt e valuto il fattore di abbattimento
P = tridiag([-beta_opt 2 -beta_opt],n);

% conosco già il numero di condizionamento spettrale
% corrispondente al precondizionatore ottimale, dunque
% posso stimare direttamente il fattore di abbattimento dopo k iterazioni
d_p = (cond_min_p - 1)/(cond_min_p +1);   %fattore di abbattimento al passo 0
k = 10;                                   %numero di iterazioni considerate                       
d_p_k = d_p^k                             %fattore di abbattimento al passo k

%% punto 6 - gradiente coniugato e direzioni di discesa

% NON FARE CON PCG, per qualche motivo non va
maxit = n;              %riduco numero massimo di iterazioni
% perchè il gradiente coniugato converge in al massimo 
% n passi in aritmetica esatta
[x_conj,~,~,iter,resvec] = pcg(A,b,toll,maxit,eye(size(A)),eye(size(A)),x0);
% richiedo il vettore dei residui perchè
% le direzioni di discesa sono i residui con segni opposti

p_0 = norm(resvec)

%% punto 6 - se chiede solo p
% (direzioni di discesa del gradiente coniugato
% + angoli compresi tra le direzioni ed errore in norma A)

% applico il gradiente coniugato modificato
[xk,it, p_scal, p_m] = conjgrad_it_p(A,b,x0,nmax,toll);

% estraggo le norme delle direzioni richieste
p_0 = p_scal(1,1)
p_1 = p_scal(1,2)
p_2 = p_scal(1,3)
% scalare al passo 0 = componente 1 del vettore riga

% estraggo i vettori corrispondenti alle direzioni richieste
p_0_v = p_m(:,1);
p_1_v = p_m(:,2);
p_2_v = p_m(:,3);

% calcolo l'angolo sfruttando le proprietà del prodotto scalare:
% Per qualsiasi coppia di vettori x e y, vale che
% x'*y è uguale al prodotto scalare tra i due.
% Inoltre, per la definizione di prodotto scalare, 
% tale valore corrisponde anche al prodotto tra i moduli dei 
% due vettori e il coseno dell'angolo compreso tra essi
% [ x'*y = norm(x)*norm(y)*cos(theta) ]

prod_scal_1 = (p_0_v'*p_1_v);                  %prodotto scalare
prod_mod_1 = p_0*p_1;                          %prodotto dei moduli
theta_1_rad = acos(prod_scal_1/prod_mod_1);    %angolo in radianti
theta_1_grad = theta_1_rad * 180 / pi          %angolo in gradi

prod_scal_2 = (p_1_v'*p_2_v);                  %prodotto scalare
prod_mod_2 = p_1*p_2;                          %prodotto dei moduli
theta_2_rad = acos(prod_scal_2/prod_mod_2);    %angolo in radianti
theta_2_grad = theta_2_rad * 180 / pi          %angolo in gradi

% calcolo l'errore in norma A
e_abs_3 = xk(:,4) - x_ex;                      %errore al passo 3
e_abs_0 = xk(:,1) - x_ex;                      %errore al passo 0
norm_a_3 = sqrt(e_abs_3'*A*e_abs_3);           %norma A dell'errore al passo 3
norm_a_0 = sqrt(e_abs_0'*A*e_abs_0);           %norma A dell'errore al passo 0
e_rel_eff = norm_a_3 / norm_a_0                %errore relativo effettivo

%% punto 6 - se chiede anche residui

% [xk,it, p_m, p_scal, res_m, res_scal, alpha_l, beta_l] = conjgrad_gen(A,b,eye(size(A)),x0,nmax,toll);
% p_0 = p_scal(1,1)
% p_1 = p_scal(1,2)
% p_2 = p_scal(1,3)

%% punto 7 _ da fare

% probabilmente in file con newton sistemi


