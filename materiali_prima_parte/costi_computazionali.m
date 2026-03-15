%% costi computazionali

% metodi diretti
flops_lu = 2*(n^3/3);           %fattorizzazione lu (aggiungere 2*n^2)
flops_chol = (n^3/3);           %fattorizzazione cholesky (aggiungere 2*n^2)
flops_fwsub = n^2;              %sostituzione in avanti
flops_bksub = n^2;              %sostituzione all'indietro
flops_thomas = 8*n - 7;         %algoritmo di Thomas (non aggiungere nulla)
flops_bidiag = (1 +3*(n-1))     %sostituzione avanti o indietro per bidiagonali
flops_qr = m*n;                 %fattorizzazione qr per matrice A(mxn)
flops_qr_ridotta = m*(n^2);     %fattorizzazione qr ridotta per matrice A(mxn) 

%versioni varie fattorizzazioni lu
flops_lu_piv_righe = (3*n^3)/3; %lu con P, in teoria  (aggiungere 2*n^2)
flops_lu_piv_tot = (4*n^3)/3;   %lu con P e Q (sicuro) (aggiungere 2*n^2)

% flops thomas divisi per passaggi
flops_th_fatt = 3*(n-1);        %solo fattorizzazione
flops_th_fws = 2*(n-1);         %solo sotituzione in avanti
flops_th_bks = 3*(n-1)+1;       %solo sostituzione all'indietro
flops_th_fw_bk = 5*(n-1)+1;     %sost. avanti + indietro (utile per più sist lin)

%matrici strane da risolvere a mano
flops_tril = 2 + 4*(n-2);       %matrice tril, con 1 sulla diag e solo due sottodiag non nulle

% operazioni
flops_det = factorial(n);       %determinante
flops_Ay = n^2;                 %prodotto matrice vettore
flops_AA = n^3;                 %prodotto tra matrici quadrate di dim n

% iterazione singola di metodi di ottimizzazione
flops_newton = n^3;             %metodo di newton per problemi di minimo
flops_bfgs = n^2;               %metodo di broyden per problemi di minimo