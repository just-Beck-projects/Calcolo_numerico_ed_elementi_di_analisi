%% teoria potenze e autovalori

%% applicabilità metodo iterazioni qr

% è necessario che gli autovalori siano distinti in modulo
% cioè che |lamba1|>|lamba2|>....>|lamban|

% per i test di teoria: controllare eig(A) 
% se ce ne sono due uguali, il metodo non si può applicare

% velocità di convergenza proporzionale al rapporto massimo
% tra due autovalori consecutivi
% cioè a max(i=1:n-1) di (lambda_i+1/lambda_i)

%% applicabilità metodo delle potenze (eigpower)

% |lamba1|>|lamba2|>=....>=|lamban|
% 
% il primo autovalore dev'essere distinto dal secondo
% (con hp autovalori ordinati per modulo)

% velocità di convergenza proporzionale al rapporto tra l2 e l1
% e_k = c* abs(lambda2/lambda1)^k;

%% applicabilità invpower

% |lamba1|>=|lamba2|>=....>|lamban|
% 
% l'ultimo autovalore dev'essere distinto dal penultimo
% (con hp autovalori ordinati per modulo)

% velocità di convergenza proporzionale al rapporto tra ln e ln-1
% e_k = c* abs(lambdan/lambdan-1)^k;

%% invpowershift & cerchi di Gershgorin

% COSTRUZIONE DEI CERCHI
% centro cerchio per riga = elemento sulla diagonale di A
% raggio cerchio per riga = somma dei valori sulla riga di A
% centro cerchio per colonna = elemento sulla diagonale di A
% raggio cerchio per colonna = somma dei valori sulla colonna di A
% [si costruisce un cerchio per ogni riga e uno per ogni colonna]

% NUMERO DI AUTOVALORI PER CERCHIO
% tutti gli autovalori di A appartengono all'intersezione tra cerchi per
% riga e cerchi per colonna.
% 
% se m cerchi per riga e (n-m) cerchi per riga sono disgiunti,
% allora i primi m cerchi contengono esattamente m autovalori di A
% e i restanti (n-m) cerchi contengono i restanti (n-m) autovalori di A.
% 
% questo vale anche per i cerchi per colonna.
% 
%  quindi un cerchio isolato contiene esattamente un autovalore di A

% dai cerchi di gershgorin si può dedurre lo shift
% [in realtà meglio shiftfinder]

%% template applicazione potenze (eigpower)

x0 = ones(3,1);         %vettore colonna
tol = 1e-6;
nmax = 100;
[lambda,x,iter] = eigpower(A,tol,nmax,x0);
lambda 
% lambda = autovalore max - solo scalare
% x = autovettore corrispondente - solo ultima iterazione
% [non normalizzato]
% iter = numero di iterazioni effettuate

%% template applicazione cerchi di Gershgorin
gershcircles(A)

%% template applicazione potenze inverse (invpower)

x0 = ones(3,1);             %vettore colonna
tol = 1e-6;
nmax = 100;
[lambda,x,iter]=invpower(A,tol,nmax,x0);
% lambda = autovalore min - solo scalare
% x = autovettore corrispondente - solo ultima iterazione
% [non normalizzato]
% iter = numero di iterazioni effettuate

%% template applicazione potenze inverse con shift (invpowershift)

l = 3;                  %autovalore da approssimare
s = shiftfinder(A,l);
% mu = s;               %mu è il nome di default di invpowershift
x0 = ones(3,1);         %vettore colonna
tol = 1e-6;
nmax = 100;
[lambda,x,iter] = invpowershift(A,s,tol,nmax,x0);
% lambda = autovalore più vicino a l - solo scalare
% x = autovettore corrispondente - solo ultima iterazione
% [non normalizzato]
% iter = numero di iterazioni effettuate

%% template applicazione metodo delle iterazioni qr

tol = 1e-6;
nmax = 1000;
D = qrbasic(A,tol,nmax);
% D -> Vettore colonna(nx1) contenente gli n autovalori approssimati

%% template svd (copia e incolla)

% IM = imread("peppers.png"); % Carica l'immagine ngc6543a.jpg, contenuta nel dataset di Matlab
% IM = rgb2gray(IM); % Converte l'immagine da colorata a scala di grigi
% figure(1)
% imshow(IM); % Mostra l'immagine
% A = double(IM); % Converte l'immagine nel formato a virgola mobile
% 
% [m, n] = size(A);
% p = min(m, n);
% [U, S, V] = svd(A); % Decomposizione svd sulla matrice A, contenente i pixel di IM
% 
% % k = 100:
% k = 100;
% Ak = U(:, 1:k) * S(1:k, 1:k) * (V(:, 1:k))'; % A = U*S*V' per k3 = 80
% IM = uint8(Ak);
% figure
% imshow(IM);
% 
% % Rapporto di compressione:
% size_A = n*m; % Uncompressed matrix
% size_Ak = m*k + k*k + k*n; % Compressed matrix
% comp_ratio = size_A/size_Ak;

%% stima di K spettrale con metodi potenze inverse e dirette

% A sdp
tol = 1e-6;
nmax = 100;
K = sdpcond( A, tol, nmax );
% (la funzione fornisce anche numero di flops
% per ogni iterazione del while)