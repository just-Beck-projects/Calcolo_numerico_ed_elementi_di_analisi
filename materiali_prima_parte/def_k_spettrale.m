clear
clc

A = pentadiag([1 -11 20 -11 1], 100);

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

% In questo caso, il condizionamento spettrale
% si può calcolare in entrambi i seguenti modi:

% 1 - definizione di K spettrale
lambda_max = max(abs(eig(A)));      %autovalore massimo
lambda_min = min(abs(eig(A)));      %autovalore minimo
K_spettr = (lambda_max/lambda_min);

% 2 - K spettrale coincidente con K2
Kspettr = cond(A);

% spy(K_spettr - Kspettr)
% 
% % verifica per mostrare la validità delle affermazioni
% if (K_spettr == Kspettr)
%     disp('K2 e Kspettrale coincidono. A è SDP')
% end
% if (K_spettr ~= Kspettr)
%     disp('K2 e Kspettrale non coincidono. A non è SDP')
% end
% 
% NON sono esattamente coincidenti per problemi
% di approssimazione, non usare l'algoritmo
