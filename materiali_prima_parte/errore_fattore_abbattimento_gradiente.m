%% stima errore gradiente - fattore di abbattimento non precondizionato
%senza applicare esplicitamente l'algoritmo
% e senza precondizionatore

% definisco il sistema
n = 1000;
A = tridiag([-1 2 -1], n);

% verifico l'applicabilità del metodo del gradiente
% controllando che A sia simmetrica e definita positiva
if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
    else
        disp('A non è definita positiva');
    end
else
    disp ('A non è simmetrica');
end
% funzionamento della verifica:
%if esterno: verifica se A è simmetrica
% cioè se la trasposta di A coincide con A stessa
% if interno: verifica se A è definita positiva
% cioè se i suoi autovalori sono maggiori di 0


% A questo punto, so che il metodo del gradiente è applicabile.
% Tuttavia, l'errore può essere stimato anche senza 
% utilizzare direttamente l'algoritmo.
% Infatti vale che ||e(k)||[A] <= (d^k)*||e(0)||[A],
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

% calcolo il numero di condizionamento spettrale di A
lambda_max = max(abs(eig(A)));      %autovalore massimo
lambda_min = min(abs(eig(A)));      %autovalore minimo
Kspettr = (lambda_max/lambda_min);  % condizionamento spettrale

% stimo il fattore di abbattimento
d = (Kspettr - 1)/(Kspettr +1);     %fattore di abbattimento al passo 0
k = 2000;                           %numero di iterazioni considerate                       
d_k = d^k                           %fattore di abbattimento al passo k

% da tale risultato possiamo dedurre che 
% all'iterazione k, l'errore del metodo 
% si sarà ridotto di un fattore pari a d_k
% rispetto all'errore al passo 0.
% Più tale fattore si avvicina a 0, più
% la convergenza del metodo sarà rapida.
% Ciò può essere stimato anche prima del calcolo
% esplicito di d_k: basta osservare il 
% numero di condizionamento spettrale.
% Più Kspettr si avvicina a 1, minore sarà d_k.
% (In questo caso, Kspettr è dell'ordine di 10^5
% e d_k è molto vicino a 1, dunque ci aspettiamo
% una convergenza lenta del metodo).

%% stima errore gradiente - fattore di abbattimento precondizionato
%senza applicare esplicitamente l'algoritmo
% e con precondizionatore

% definisco il sistema
n = 1000;
A = tridiag([-1 2 -1], n);
P = pentadiag([1 -16 30 -16 1],n);

% verifico l'applicabilità del metodo del gradiente
% controllando che A sia simmetrica e definita positiva
if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
    else
        disp('A non è definita positiva');
    end
else
    disp ('A non è simmetrica');
end
% funzionamento della verifica:
%if esterno: verifica se A è simmetrica
% cioè se la trasposta di A coincide con A stessa
% if interno: verifica se A è definita positiva
% cioè se i suoi autovalori sono maggiori di 0

% (EVENTUALMENTE CONTROLLARE CHE ANCHE P SIA SDP)
% (farlo se non è specificato nel testo del problema)

% A questo punto, so che il metodo del gradiente è applicabile.
% Tuttavia, l'errore può essere stimato anche senza 
% utilizzare direttamente l'algoritmo.
% Infatti vale che ||e(k)||[A] <= (d^k)*||e(0)||[A],
% dove ||e(k)||[A] è l'errore al passo k in norma energia,
% ||e(0)||[A] è l'errore al passo 0 in norma energia,
% k è il passo considerato
%  e d è il fattore di abbattimento dell'errore.
% La norma energia di un vettore x è definita come sqrt(x'*A*x).
% Il fattore di abbattimento d è definito
% come (K(P\A)-1)/(K(P\A) +1),
% dove K(P\A) è il numero di condizionamento spettrale
% della matrice P_inversa*A, ovvero il rapporto tra autovalore
% massimo e autovalore minimo di P\A.

% calcolo il numero di condizionamento spettrale di P\A
lambda_max = max(abs(eig(P\A)));      %autovalore massimo
lambda_min = min(abs(eig(P\A)));      %autovalore minimo
Kspettr = (lambda_max/lambda_min);    %condizionamento spettrale

% stimo il fattore di abbattimento
d = (Kspettr - 1)/(Kspettr +1);     %fattore di abbattimento al passo 0
k = 200;                            %numero di iterazioni considerate                       
d_k = d^k                           %fattore di abbattimento al passo k

% da tale risultato possiamo dedurre che 
% all'iterazione k, l'errore del metodo 
% si sarà ridotto di un fattore pari a d_k
% rispetto all'errore al passo 0.
% Più tale fattore si avvicina a 0, più
% la convergenza del metodo sarà rapida.
% Ciò può essere stimato anche prima del calcolo
% esplicito di d_k: basta osservare il 
% numero di condizionamento spettrale.
% Più Kspettr si avvicina a 1, minore sarà d_k.
% (In questo caso, Kspettr è molto vicino a 1
% e d_k è molto vicino a 0, dunque ci aspettiamo
% una convergenza rapida del metodo).

%% scelta del miglior precondizionatore per il gradiente

% definisco il sistema
n = 1000;
A = tridiag([-1 2 -1], n);

K_vett = [];                                %vettore dei numeri kspettr
for beta = [30 45 60]                       %parametri beta
    P = pentadiag([1 -16 beta -16 1],n);    %definisco P
    lambda_max = max(abs(eig(P\A)));        %autovalore massimo
    lambda_min = min(abs(eig(P\A)));        %autovalore minimo 
    k = (lambda_max/lambda_min);            %k spettrale di ogni P
    K_vett = [K_vett, k];                   %vettore dei numeri k spettrali
    if k == min(K_vett)
        beta_opt = beta;
        k_min = k;
    end
end

% mostro il valore migliore di beta
% e il numero di condizionamento spettrale corrispondente
beta_opt                                %valore ottimale
k_min                                   %condizionamento spettrale ottimale

% Se le matrici A e P sono SDP, il metodo del gradiente 
% converge per ogni scelta dell'iterata iniziale x0.
% Tuttavia la velocità di convergenza dipende dal
% numero di condizionamento spettrale della matrice P_inversa*A
% (ovvero P\A), che si ottiene calcolato il rapporto tra
% autovalore massimo e minimo di tale matrice.
% Infatti, per il metodo del gradiente, vale che 
% ||e(k)||[A] <= (d^k)*||e(0)||[A],
% dove ||e(k)||[A] è l'errore al passo k in norma energia,
% ||e(0)||[A] è l'errore al passo 0 in norma energia,
% k è il passo considerato
%  e d è il fattore di abbattimento dell'errore.
% La norma energia di un vettore x è definita come sqrt(x'*A*x).
% Il fattore di abbattimento d è definito
% come (K(P\A)-1)/(K(P\A) +1),
% dove K(P\A) è il numero di condizionamento 
% spettrale prima menzionato.
% 
% Più il numero di condizionamento spettrale 
% si avvicina a 1, più il fattore di abbattimento d
% tende a zero. Ciò si traduce in un aumento della velocità 
% di convergenza del metodo.
% 
% Nel caso di questo esercizio, i raggi spettrali dei tre
% precondizonatori sono rispettivamente
% K = 1.33332814518041 per beta = 30,
% K = 77123.1964369922 per beta = 45
% e K = 129605.583226450 per beta = 60.
% Il numero di condizionamento spettrale minore
% è quello associato a P con beta = 30.
% Dunque tale precondizionatore è il migliore tra i proposti.

%% stima errore per test

clear
clc

Kspettr = 50;
e_0 = 1;
d = (Kspettr - 1)/(Kspettr +1);     %fattore di abbattimento al passo 0
k = 100;                            %numero di iterazioni considerate                       
d_k = d^k;                          %fattore di abbattimento al passo k
e_k = d_k * e_0

%% calcolo norma A - norma energia

x_A = sqrt(x'*A*x);

%% stima errore in norma A - norma energia - conjgrad
%  e fattore di abbattimento

vedi file "pcg_gradiente_coniugato"

 