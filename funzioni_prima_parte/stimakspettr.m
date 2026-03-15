function [K] = stimakspettr(x0, A, P, nmax)
% stima numero di condizionamento spettrale di P-1*A
% per matrici generiche sdp
% 
% input
% 
% x0 = valore iniziale
% A = matrice del sistema
% P = precondizionatore
% toll = tolleranza sull'errore
% nmax = numero massimo di iterazioni
% 
% output
% 
% K = vettore con numeri di condizionamento calcolati
% (ultima componente = soluzione)
% 

% il numero massimo di iterazioni dipende dalle dimensioni del sistema

if norm(x0) == 0
    disp('errore: vettore iniziale nullo')
else
    y0_max = x0 / norm(x0);
    y0_min = y0_max;
    K = zeros(nmax,1);      %inizializzo vettore soluzione
    K(1,1) = 1;             %assegno primo valore
    y_max = zeros(nmax);    %matrice, perchè devo aggiornare i vettori ad ogni it
    y_min = zeros(nmax);    %come sopra
    y_max(:,1) = y0_max;    %primo vettore
    y_min(:,1)= y0_min;     %come sopra
    

    for it = 2:nmax         %perchè nel while non posso scorrere indici
        % y massimo
        a_max = A*y_max(:,it-1);
        P_it = chol(P);                 %uso chol perchè le matrici sono sdp
        yp = fwsub(P_it', a_max);
        x_max_it = bksub(P_it, yp);
        y_max_it = x_max_it/norm(x_max_it);
        y_max(:,it) = y_max_it;

        % y minimo
        p_min = P*y_min(:,it-1);
        A_it = chol(A);
        ya = fwsub(A_it', p_min);
        x_min_it = bksub(A_it, ya);
        y_min_it = x_min_it/norm(x_min_it);
        y_min(:,it) = y_min_it;

        % condizionamento
        K_it = ((y_max(:,it)'*A*y_max(:,it))/(y_max(:,it)'*P*y_max(:,it)))...
            *((y_min(:,it)'*P*y_min(:,it))/(y_min(:,it)'*A*y_min(:,it)));
        K(it,1) = K_it;

    end
end
end