%% comandi cond e condest

% cond = K2 (cond. spettrale)
% coincide con quello in norma 2 solo se la matrice è sdp

% condest = K in norma 1  (k1)
% (trasformato da vettore a scalare sommando le componenti)
% NON è il condizionamento spettrale

%% CONDIZIONAMENTO SPETTRALE

% condizionamento spettrale 
lambda_max = max(abs(eig(A)));      %autovalore massimo
lambda_min = min(abs(eig(A)));      %autovalore minimo
K_2_sdp = (lambda_max/lambda_min);

% vale sia per A SDP che per A generica

%% calcolo condizionamento spettrale in base a struttura di A

if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
        K_sdp = cond(A);  %K_spettrale = K2
    else
        disp('A non è definita positiva');
        lambda_max = max(abs(eig(A)));      %autovalore massimo
        lambda_min = min(abs(eig(A)));      %autovalore minimo
        K_non_dp = (lambda_max/lambda_min);
    end
else
    lambda_max = max(abs(eig(A)));      %autovalore massimo
    lambda_min = min(abs(eig(A)));      %autovalore minimo
    K_non_sdp = (lambda_max/lambda_min);
end

%% CONDIZIONAMENTO IN NORMA 2

%condizionamento in norma 2 (k2) per A non sdp
B = A' * A;
l_max_b = max(abs(eig(B)));
l_min_b = min(abs(eig(B)));
K_2_non_sdp = sqrt(l_max_b/l_min_b);

%se A è sdp, k_spettrale coincide con k_2
% altrimenti sono diversi

%% comando cond

% si usa per calcolare il condizionamento in norma 2
% quindi va bene in tutti i casi in cui serve quello
% e non il condizionamento spettrale
% (a meno che la matrice non sia SDP, in tal caso è uguale)

K1 = condest(A);                %condizionamento in norma 1
K2 = cond(A);                   %condizionamento in norma 2
Kn = cond(A,n);                 %condizionamento in norma n

K2_sparse = cond(full(A));      %cond2 se A è sparsa



%% calcolo numero di condizionamento in norma 2
% senza usare il comando cond
% applicando solo la definizione

if isequal (A, A')
    if(eig(A)>0)
        disp ('A è SDP');
        lambda_max = max(abs(eig(A)));
        lambda_min = min(abs(eig(A)));
        K_2_sdp = (lambda_max/lambda_min);  %K_spettrale = K2
    else
        disp('A non è definita positiva');
        B = A' * A;
        l_max_b = max(abs(eig(B)));
        l_min_b = min(abs(eig(B)));
        K_2_non_dp = sqrt(l_max_b/l_min_b);
    end
else
    disp ('A non è simmetrica');
    B = A' * A;
    l_max_b = max(abs(eig(B)));
    l_min_b = min(abs(eig(B)));
    K_2_non_sdp = sqrt(l_max_b/l_min_b);
end


%% residuo - residuo normalizzato - errore relativo

res = b - A*x;                  %residuo 
res_nor = norm(res)/norm(b)     %residuo normalizzato
% NB : x è un vettore, altrimenti non ottengo res scalare

% relazione tra errore relativo e residuo (normalizzato)
err_rel <= K2_A * res_nor;
% K2 è il numero di condizionamento di A

%% stima dell'errore relativo dal residuo

e_rel_max = K2_A * res_nor;


%% fattore di abbattimento

% ci vuole il CONDIZIONAMENTO SPETTRALE
% non quello normale

% RICHARDSON STAZIONARIO - GRADIENTE
% k = numero di iterazioni a cui è richiesto il calcolo di d
% k_s = condizionamento spettrale di P\A
% con P\A = precondizionatore inverso * A
d_pg = ((k_s - 1) / (k_s + 1))^k;

%GRADIENTE CONIUGATO
% si usa la RADICE del condizionamento spettrale di P\A
d_pcg = 2*(((sqrt(k_p2) - 1) / (sqrt(k_p2) + 1))^k);
% NB : MOLTIPLICARE PER 2 (è la formula)

%% stima errore relativo e verifica
% + affidabilità del residuo come criterio d'arresto
%  (per metodi diretti)

clear
clc

% costruisco il sistema e stimo l'errore relativo
n = 1000;
A = tridiag([-1 2 -1], n);          %matrice del sistema
xstar = 2*ones(n,1);                %soluzione approssimata
b = A*xstar;                        %termine noto
res = -1e-6;                        %residuo = - perturbazione su b          
K2 = cond(A);                       %condizionamento in norma 2
r_rel = norm(res)/norm(b);          %residuo normalizzato
e_rel_stim = K2* r_rel              %errore relativo stimato (con delta su A nullo)

%verifico che la stima sia corretta, risolvendo il sistema

c = rand(size(b));                  %da traccia                
c = c./norm(c);
b = b - res*c;                      %perturbo b, sapendo che residuo = - perturbazione su b
x = A\b;                            %trovo soluzione esatta risolvendo il sistema
delta_x = xstar - x;                %calcolo perturbazione dalla soluzione esatta
e_rel_v = norm(delta_x)/norm(x)     %calcolo l'errore relativo vero

% NB: l'assunzione della perturbazione su A nulla
% è vera se si usa MEG con pivoting,
% perchè in quel caso la norma infinito della 
% perturbazione su A non aumenta troppo,
% dal momento che il fattore di crescita rho_n si tiene limitato
% (teorema di Wilkinson-Higham).

% commento sul risultato ottenuto:
% la stima dell'errore relativo dipende fortemente dal
% numero di condizionamento (in norma 2) della matrice del sistema
% [perchè tale errore si stima con il prodotto tra
% il residuo relativo e il numero di condizionamento].
% In questo caso, tale numero è dell'ordine di 10^5. 
% Ciò vuol dire che l'errore relativo può essere
% amplificato di qualche ordine di grandezza.
% Dal momento che l'errore stimato risulta
% più grande di quello reale di circa 
% 2 ordini di grandezza, la stima non è
% particolarmente accurata.
% Infatti, nonostante il residuo sia dell'ordine
% di 1e-7 (dunque piuttosto piccolo),
% l'errore stimato risulta dell'ordine
% di 1e-1 (dunque piuttosto grande).

%% affidabilità del residuo e dell'incremento come criterio d'arresto
% (versione per metodi iterativi)

% RESIDUO - ESEMPIO
% la stima dell'errore relativo dipende fortemente dal
% numero di condizionamento (in norma 2) della matrice del sistema
% [perchè tale errore si stima con il prodotto tra
% il residuo relativo e il numero di condizionamento].
% In questo caso, tale numero è dell'ordine di 10^3. 
% Dal momento che K2 è abbastanza grande,
% la stima dell'errore non risulta particolarmente accurata
% perchè si rischia di sottostimare l'errore.

% INCREMENTO
% La validità dell'incremento come stimatore d'errore
% dipende dalla matrice di iterazione B,
% dal momento che l'errore al passo k corrisponde
% al prodotto tra B^k e l'errore al passo 0.
% Una matrice B con raggio spettrale vicino a 1,
% pur garantendo la convergenza del metodo,
% facilita la propagazione degli errori passo dopo passo.
% Di conseguenza, l'incremento è un buono stimatore
% d'errore solo nel caso in cui il raggio spettrale
% della matrice B sia molto minore di 1.
% In questo caso, 
% rho_b è molto vicino a 1, dunque il criterio non
% è particolarmente affidabile.

% In questa situazione, lo stimatore migliore
% è ...