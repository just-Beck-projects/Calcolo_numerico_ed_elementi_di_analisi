% se serve altro, vedere file
% roba_utile_primo_parziale

%% condizioni di applicabilità - riassunto teoria
% [Jacobi, Gauss Seidel]:A quadrata, non singolare, elementi diagonali non nulli
% [grad e conjgrad] : A (e P se precondizionato) SDP

%% convergenza - riassunto teoria

% [jacobi, gauss seidel]:
% rho_b (raggio spettrale matrice di iterazione) < 1 [CNS]
% A a dominanza diagonale stretta per riga [CS]
% A SDP [CS, SOLO GAUSS SEIDEL]
% velocità di convergenza -> GS più veloce -> rho_gs = rho_j^2 (A tridiag) 

% [grad e conjgrad]
% % rho_b (raggio spettrale matrice di iterazione) < 1 [CNS]
% velocità di convergenza -> calcolo fattore di abbattimento
% grad -> d = (Kspettr - 1)/(Kspettr +1); -> Kspettr di P\A
% conjgrad -> c = (sqrt(Kspettr)-1)/(sqrt(Kspettr)+1) -> Kspettr di P\A
% converge in al più n operazioni in aritmetica esatta

%% convergenza jacobi e Gauss seidel
% con teoria, a confronto, dettagliata

% I metodi di Jacobi e Gauss Seidel sono metodi iterativi
% basati sulla decomposizione additiva. Ciò significa che
% essi risolvono il sistema A*x = b
% scrivendo A come P - P + A, dove 
% P è un precondizionatore, ovvero una matrice
% diversa da A e generalmente più semplice. 
% La soluzione x(k+1) viene costruita 
% iterazione dopo iterazione, sfruttando il principio
% per cui x(k+1) = B*x(k) + g, dove
% x(k+1) è la soluzione all'iterazione considerata,
% x(k) è la soluzione all'iterazione precedente,
% B è la matrice di iterazione [B = eye(n) - P\A]
% e g è il vettore di iterazione [g = P\b].
% Nel metodo di Jacobi, il precondizionatore P
% coincide con la diagonale di A, mentre in quello
% di Gauss Seidel si usa la matrice triangolare
% inferiore estratta da A.
% 
% Per applicare i due metodi occorre che A sia 
% una matrice quadrata di dimensione n, non singolare
% e dagli elementi diagonali non nulli.
% Inoltre bisogna stabilire un criterio d'arresto
% (numero massimo di iterazioni, tolleranza su residuo 
% o incremento) e scegliere una soluzione di partenza x(0).
% La convergenza non è garantita per ogni x(0), a
% meno che non si verifichino particolari condizioni
% sulla matrice di iterazione B o sulla matrice A.

%% Le condizioni sulla matrice A sono solo sufficienti.
% Per i metodi di Jacobi e Gauss Seidel, occorre verificare
% che A sia a dominanza diagonale stretta per righe.

% verifico dominanza diagonale stretta per righe
A_diag = diag(abs(A));       %estraggo valore assoluto diagonale di A
A_exdiag = sum(abs(A),2) - diag (abs(A));
% la prima parte somma gli elementi delle righe di A, la seconda sottrae la
% diagonale

if(A_diag > A_exdiag)
    disp('A è a dominanza diagonale stretta per righe')
else
    disp ('A non è a dominanza diagonale stretta per righe');
end

%% se ciò non avviene, si può valutare un'ulteriore
% condizione sufficiente di convergenza per il metodo
% di Gauss Seidel, ovvero che A sia SDP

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

%if esterno: verifica se A è simmetrica
% cioè se la trasposta di A coincide con A stessa
% if interno: verifica se A è definita positiva
% cioè se i suoi autovalori sono maggiori di 0

%% se dalle condizioni sufficienti non si ricava nulla,
% è necessario valutare la condizione necessaria e
% sufficiente di convergenza dei metodi.
% Tale condizione stabilisce che i metodi convergano
% se e solo se il raggio spettrale (autovalore di modulo 
% massimo) della matrice di iterazione B sia <1.
% In pratica, dal momento che l'errore al passo k dipende
% dalla matrice di iterazione B elevata a k, occorre
% fare in modo che la matrice riduca l'errore ad ogni passo.
% Se rho_B<1, allora l'errore tende a 0 per k tendente a infinito.
% Quindi il metodo converge.

% Calcolo il raggio spettrale per il metodo di jacobi
D_inv = diag(1./diag(A));           %precondizionatore metodo Jacobi
Bj = eye(n) - D_inv*A;              %matrice di iterazione
rho_j = max(abs(eig(Bj)));          %raggio spettrale della matrice di iterazione
rho_j

if rho_j < 1
    fprintf('jacobi converge')
else
    fprintf('jacobi non converge')
end

% Calcolo il raggio spettrale per il metodo di gauss seidel
T = tril(A);                        %precondizionatore metodo gauss seidel
Bgs = eye(n) - T\A;                 %matrice di iterazione
rho_gs = max(abs(eig(Bgs)));        %raggio spettrale della matrice di iterazione
rho_gs

if rho_gs < 1
    fprintf('\ngs converge')
else
    fprintf('\ngs non converge')
end

%% scelta del metodo

% Il metodo migliore tra i due è quello che presenta
% raggio spettrale minore, perchè ciò implica una
% maggiore riduzione dell'errore ad ogni passo
% (e, di conseguenza, un numero di iterazioni minore
% per arrivare alla convergenza).
% 
% In questo caso, il metodo migliore è
% quello di ....


% BONUS - SISTEMA TRIDIAGONALE
% 
% Il sistema considerato in questo esercizio
% è composto da una matrice A tridiagonale,
% quadrata di dimensione n, non singolare
% e dagli elementi diagonali non nulli.
% In queste particolari condizioni, i metodi
% di Jacobi e Gauss Seidel sono entrambi
% convergenti o entrambi divergenti.
% Nel caso di convergenza, vale la seguente relazione:
%  rho_gs = (rho_j)^2.
% Dal momento che i raggi spettrali sono minori di 1,
% il raggio di Gauss Seidel è molto minore rispetto
% a quello di Jacobi. Dunque conviene sempre
% utilizzare il metodo di Gauss Seidel.

%% numero iterazioni, errore, residuo

x0 = b;
toll= 1e-6;
nmax= 1000;
[x,k] = gs(A,b,x0,toll,nmax);           %applico gs
k                                       %numero iterazioni effettuate

e_rel = norm(x_ex - x)/norm(x_ex)       %errore relativo
res_nor = norm(b - A*x)/norm(b)         %residuo normalizzato

err_stim = cond(A)*res_nor              %errore stimato
                                        %(per def, sempre K2 per res_nor)
%% stima errore relativo e affidabilità del criterio d'arresto
% vale sia per Jacobi che per Gauss Seidel

res_nor = norm(b - A*x)/norm(b);        %calcolo il residuo normalizzato
K2 = cond(A);                           %calcolo il numero di condizionamento di A
err_stim = K2 * res_nor;                %stimo l'errore

% NB: l'assunzione della perturbazione su A nulla
% è vera se si usa MEG con pivoting,
% perchè in quel caso la norma infinito della 
% perturbazione su A non aumenta troppo,
% dal momento che il fattore di crescita rho_n si tiene limitato
% (teorema di Wilkinson-Higham).

% commento sul risultato ottenuto:
% la stima dell'errore relativo dipende fortemente dal
% numero di condizionamento (in norma 2) della matrice del sistema.
% In questo caso, tale numero è dell'ordine di 10^5. 
% Ciò vuol dire che l'errore relativo può essere
% amplificato di qualche ordine di grandezza.
% Dal momento che l'errore stimato risulta
% più grande di quello reale di circa 
% 2 ordini di grandezza, la stima non è
% particolarmente accurata.
