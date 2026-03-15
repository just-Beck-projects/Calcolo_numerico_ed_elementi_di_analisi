% fattorizzazioni varie

%NB : per le descrizioni teoriche, vedi script
% metodi_diretti_descrizione

%e anche
% vantaggi_thomas
%% sintassi backslash

% se il sistema è 
A*x = b
% allora il comando è
x = A\b
%% costruzione del sistema

%vedi anche file
% scrivi_sistema_esercizio_esame

% definisco matrice A
x_ex = ones (n, 1);
b = A * x_ex;

% poi calcolo x 
x = A \ b;
% oppure trovo x con altro metodo numerico

%% LU senza pivoting
% 
% RIASSUNTO CONDIZIONI
% 1- A è SDP [CS]
% 2 - A è a dominanza diagonale stretta per righe [CS]
% 3 - A è a dominanza diagonale stretta per colonne [CS]
% 4 - i determinanti di tutte le sottomatrici di A sono non nulli [CNS]

% eventualmente, prima:
% sol = ones(3,1);
% b = A * sol;

[L,U] = lu(A);          %fattorizzazione senza pivoting
y = fwsub(L, b);        %sostituzione in avanti
x = bksub(U, y);        %sostituzione all'indietro

% ESISTE ED è UNICA SE
% VERSIONE 1 : A SDP
if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
    else
        disp('A non è definita positiva');
    end
else
    disp ('A non è simmetrica');
end

% VERSIONE 2: A è a dominanza diagonale stretta per righe
A_diag = diag(abs(A));       %estraggo valore assoluto diagonale di A
A_exdiag = sum(abs(A),2) - diag (abs(A));
% la prima parte somma gli elementi delle righe di A, la seconda sottrae la
% diagonale

if(A_diag > A_exdiag)
    disp('A è a dominanza diagonale stretta per righe')
else
    disp ('A non è a dominanza diagonale stretta per righe');
end

% VERSIONE 3 : A è a dominanza diagonale stretta per colonne
A_diag = diag(abs(A));       %estraggo valore assoluto diagonale di A
A_exdiag = sum(abs(A),1) - diag (abs(A));
% la prima parte somma gli elementi delle righe di A, la seconda sottrae la
% diagonale

if(A_diag > A_exdiag)
    disp('A è a dominanza diagonale stretta per colonne')
else
    disp ('A non è a dominanza diagonale stretta per colonne');
end

% VERSIONE 4 : i determinanti di tutte le sottomatrici di A sono non nulli
D = [];         %creo vettore in cui salvo i determinanti
for i = 1:n
    d = det(A(1:i,1:i));
    D = [D, d];
    if d == 0
        disp('errore: uno dei determinanti è nullo')
    end
end

%% fattorizzazione LU con pivoting per righe

[L,U, P] = lu(A);          %fattorizzazione senza pivoting
y = fwsub(L, P*b);         %sostituzione in avanti
x = bksub(U, y);           %sostituzione all'indietro

% controllo che sia stato effettuato pivoting
if (P == eye(n))
    disp('non e'' stato effettuato pivoting')
else
    disp('e'' stato effettuato pivoting')
end

% in generale conviene effettuare fattorizzazione con pivoting
% (anche nel caso in cui P sia la matrice identità)
% perchè migliora la stabilità del problema
% (diminuisce la propagazione degli errori di arrotondamento)
% (e quindi la perturbazione che si propaga è più piccola)
% (e così il problema al calcolatore è più simile
% a quello di partenza)

% TROVARE RIGA SCAMBIATA

%METODO SEMPLICE
% aprire P e guardare in che colonne c'è 1
% ad es, se 1 è nella riga 2, colonna 9
% vuol dire che la seconda riga è stata
% scambiata con quella n. 9

% METODO COMPLICATO
n = 10;

L = eye (n);
for k = 1:n-1
    if (A (k,k) == 0)
        error ('Un elemento pivot si e'' annullato'); 
    end
    for i = k+1:n % fissa l'indice di riga               
        L (i, k) = A (i, k) / A (k, k);       
        for j = k+1:n % a partire dall'elemento fissato scorre la riga
            A (i, j) = A (i, j) - L (i, k) * A (k, j);            
        end
    end
end
k

% spiegazione: faccio partire l'algoritmo lu senza pivoting
% che si interrompe al primo pivot nullo
% corrispondente alla riga che deve essere scambiata.
% A quel punto, faccio restituire k
% cioè l'indice della riga annullata

% PROBLEMA: non è detto che funzioni
% se la matrice presenta pivot non nulli

%% fattorizzazione LU con pivoting totale

[L,U, P, Q] = lu(A);           %fattorizzazione senza pivoting
y = fwsub(L, P*b);             %sostituzione in avanti
xstar = bksub(U, y);           %sostituzione all'indietro
x = Q * xstar;                 %soluzione esatta

% anche qui, non c'è stato pivoting se Q == eye(n)

%% fattorizzazione di Cholesky

R = chol(A);             %fattorizzazione di Cholesky - ottengo triu
y = fwsub(R', b);        %sostituzione in avanti
x = bksub(R, y);         %sostituzione all'indietro

% verifica sdp
if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
    else
        disp('A non è definita positiva');
    end
else
    disp ('A non è simmetrica');
end

%% algoritmo di Thomas

[L, U, x] = thomas(A, b);
% passo in ingresso
% matrice A e vettore termini noti b

% ricevo in uscita
% matrici della fattorizzazione LU
% e vettore delle soluzioni

%% stima fattore di crescita 
% (serve per stimare perturbazione sulla matrice A)
% (teorema di Wilkinson-Higham)

% rho_n = 2^(n-1);                        %fattore di crescita LU pivoting righe
% rho_n = sqrt(n)*(n^((log(n)/4)));       %fattore di crescita LU pivoting totale

delta_A_nor = (n^3)*rho_n*eps;          %stima perturbazione su A, senza contare C
res = b - A*x;                          %residuo     
res_nor = norm(res)/norm(b);            %residuo normalizzato 
K2_A = cond(A);                         %numero di condizionamento in norma 2

e_rel_stim = (K2_A/(1-(K2_A*delta_A_nor)))*(delta_A_nor+res_nor) %prop 2.2.5
