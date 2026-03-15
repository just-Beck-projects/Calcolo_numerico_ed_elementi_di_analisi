clear
clc

% clear cancella variabili
% clc svuota command window

% MAGGIORI DETTAGLI J E GS: vedi file
% convergenza_jacobi_gs_teoria_buona

% [praticamente tutta la roba qui è sparsa in altri file]

%% creazione matrice diagonale

A = diag(ones(n,1)) + diag(ones(n-1,1), 1) + diag(ones(n-1,1), -1) ...
    + diag(ones(n-2,1), 2) + diag(ones(n-2,1), -2);

% A = tridiag(2.5, -2, -0.5); - non esiste su matlab
% però esiste funzione che ho fatto io
% ordine: sottodiag, diag, sopradiag

%% verifica sdp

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
%% parametro alpha opt richardson

alpha_opt =  2 / (max(eig(P\A))+min(eig(P\A)));
B = eye(n) - alpha_opt* (P\A);
rhoB = max(abs(eig(B)));

%% template domande richardson

n = 3;                                      %dimensione della matrice
A =[ 2 -1 0; -1 5 -1; 0 -1 8];              %definisco A
P = diag([4 5 6]);                          %precondizionatore
b = ones(n,1);                              %termine noto

%calcolo alpha_opt con la definizione
alpha_opt =  2 / (max(eig(P\A))+min(eig(P\A)));
B = eye(n) - alpha_opt* (P\A);              %ricavo matrice di iterazione
rhoB = max(abs(eig(B)));                    %calcolo il raggio spettrale

% chiede il vettore alla quarta iterazione - quindi nmax = 4
nmax = 4;                                   
x0 = zeros(n,1);                            %iterata iniziale
tol=1e-6;                                   %tolleranza standard

% applico richardson
[x, k] = richardson(A, b, P, x0, tol, nmax, alpha_opt);

% mostro i parametri richiesti
alpha_opt
x

%% raggio spettrale Jacobi

D_inv = diag(1./diag(A)); 
Bj = eye(n) - D_inv*A;
rho_j = max(abs(eig(Bj)));

%% raggio spettrale Gauss Seidel

T = tril(A);
Bgs = eye(n) - T\A; 
rho_gs = max(abs(eig(Bgs)));

%% controllo convergenza Jacobi e Gauss Seidel

% jacobi
D_inv = diag(1./diag(A));           %precondizionatore metodo Jacobi
Bj = eye(n) - D_inv*A;              %matrice di iterazione
rho_j = max(abs(eig(Bj)));          %raggio spettrale della matrice di iterazione
rho_j

% per avere convergenza, 
% il metodo deve avvicinarsi sempre di più alla soluzione.
% Quindi la matrice di iterazione deve contrarre i valori
% e ciò è possibile solo se ha raggio spettrale < 1.
% Tale principio vale sia per Jacobi che per Gauss Seidel

if rho_j < 1
    fprintf('jacobi converge')
else
    fprintf('jacobi non converge')
end

% gauss seidel
T = tril(A);                        %precondizionatore metodo gauss seidel
Bgs = eye(n) - T\A;                 %matrice di iterazione
rho_gs = max(abs(eig(Bgs)));        %raggio spettrale della matrice di iterazione
rho_gs

if rho_gs < 1
    fprintf('\ngs converge')
else
    fprintf('\ngs non converge')
end

%% verifico se A è a dominanza diagonale stretta per righe

% COND. SUFF. CONVERGENZA DI JACOBI (E GAUSS SEIDEL)
% per Gauss Seidel si può fare anche per colonne
% basta mettere 1 in sum al posto di 2
% (ROBA DELLE COLONNE : SBAGLIATA)

A_diag = diag(abs(A));       %estraggo valore assoluto diagonale di A
A_exdiag = sum(abs(A),2) - diag (abs(A));
% la prima parte somma gli elementi delle righe di A, la seconda sottrae la
% diagonale

if(A_diag > A_exdiag)
    disp('A è a dominanza diagonale stretta per righe')
else
    disp ('A non è a dominanza diagonale stretta per righe');
end

%% verifico se A è a dominanza diagonale stretta per colonne

da = diag(A);
na = size(A,1);
for j = 1:na
   r(j) = abs(da(j)) - sum(abs(A([1:j-1,j+1:na], j)));
end
if (r > 0)
    disp('A è a dominanza diagonale per colonne')
end

%% svd
[U,S,V] = svd(A);
k = 5;                          %rango ridotto della matrice
Ak = U(:, 1:k)*S(1:k,1:k)*V(:,1:k)';
%ottengo la matrice ridotta

% rapporto di compressione
size_uncomp = m*n;                      %dimensioni originali
size_comp = m*k + k + n*k;              %dimensioni file compresso

comp_ratio = size_uncomp / size_comp;   %rapporto di compressione

% errore commesso

rel_err = sqrt(sum(diag(S(k+1:end, k+1:end)).^2)) / ...
    sqrt(sum(diag(S).^2));
% sommo gli ultimi k valori di S al quadrato e divido per stessa cosa ma
% considerando diag di S intera


%% 

nnz(A)                  %numero di elementi non nulli

%% 

% con il comando ceil, si approssima a numero intero
% CTRL + C = interrompi esecuzione (se ad esempio parte ciclo lunghissimo)

%% confronto jacobi e gs
% + calcolo kmin per entrambi

D_inv = diag(1./diag(A));
Bj = eye(n) - D_inv*A;

T = tril(A);
Bgs = eye(n) - T\A;

rho_j = max(abs(eig(Bj)));
rho_gs = max(abs(eig(Bgs)));

% ci aspettiamo che rho gs << rho j
% quindi l'errore al passo k è più piccolo
% in simboli: ||e_k|| <= (rho(B))^k ||e_0||
% di conseguenza, GS converge più velocemente di Jacobi
% infatti posso stimare anche numero di iterazioni
% k_min ~= log(toll)/log(rho(B))

k_min_j = ceil(log(toll)/log(rho_j));
k_min_gs = ceil(log(toll)/log(rho_gs));
