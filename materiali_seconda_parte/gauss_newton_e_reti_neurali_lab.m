%% lab su gauss-newton e reti neurali

%% riassunto teoria reti neurali

% FUNZIONI FORNITE / IMPLEMENTATE
y = act_fn(x, type);            %funzione con cui scegliere funzione di attivazione
% casi possibili: 'Sigmoid' ~ 'Tanh' ~ 'ReLU'

y = dact_fn(x, type);           %funzione che deriva la funzione di attivazione
% casi possibili: 'Sigmoid' ~ 'Tanh' ~ 'ReLU'

[y_hat, h, z] = nn_forward(x,params,activation_fn);     %rete neurale con feed-forward
% INPUT -> X [vettore input rete] 
% + parametri [pesi e bias, ordine: w1-b1-w2-b2]
% + stringa [scelta tra 'Sigmoid' ~ 'Tanh' ~ 'ReLU'] - poi richiama act_fn
% OUTPUT -> y_hat [vettore output rete, cioè approssimazione di f]
% + h e z (hidden states e pre-attivazioni)

% praticamente funzione di back-propagation
[loss, grads] = nn_backward(y, y_hat, x, h, z, params, activation_fn);
% INPUT -> y [funzione di partenza esatta] + y_hat [output rete, f approx]
% + x[input rete] + h e z [hidden states e pre-attivazioni]
% + parametri [pesi e bias, ordine: w1-b1-w2-b2]
% + stringa [scelta tra 'Sigmoid' ~ 'Tanh' ~ 'ReLU'] - poi richiama act_fn
% OUTPUT: loss [funzione di perdita o errore]
%  + grads [gradienti di back-propagation, calcolati ricorsivamente]

% metodo del gradiente stocastico
[params] = sgd_step(params, grads, lr);
% INPUT -> parametri della rete (inizializzati casualmente) 
% + gradienti (ottenuti con nn_backward) + learning rate
% OUTPUT -> parametri ottimizzati, che minimizzano la loss function
% [tramite sgd - cioè calcolando gradienti
% di singoli elementi del training set ad ogni passo]

% funzione per selezionare minibatch (sottoinsieme dati training set)
[x_minibatch, y_minibatch] = get_minibatch(x_data,y_data,minibatch_size);
% passo dati in input, output e dimensione del batch che voglio
% ottengo in e out del minibatch

% adam_step (da capire durante esercizio)
[params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, it);


%% COSE CHE CREDO DI AVER CAPITO 
% ESERCIZIO SU GAUSS NEWTON FUNZIONA E QUELLO SU RETI NEURALI ANCHE

% minimi quadrati non lineari = interpolo i dati con funzione nl

% gauss_newton: 
% come metodo di newton per ottimizzazione, ma approssimando hessiana
% (cioè trascurando termine quadratico in Hess e
% scrivendo tutto in funziona della Jacobiana).
% 
% Dato che però stiamo interpolando ai minimi quadrati,
% la funzione da minimizzare è il residuo. [F(x)]
% 
% Inoltre, a noi interessa avere l'espressione della 
% funzione non lineare che approssima il modello.
% Quindi non ci serve calcolare x
% ma ci serve stimare i parametri del modello.

%% prova esercizio fatta da me

clear
clc

d = 1;              %diametro
a = 0.8;            %distanza assiale
U = 1;              %valore vero di U (cioè w(1))
A = 20;             %valore vero di A (cioè w(2))
f = @(x,w) (d*w(1)./a).*exp((-w(2).*((x./a).^2)));    %funzione da def. (u)
r = @(x,y,w) y - f(x,w);                                    %residuo, da def
% jr1 = diff(r,w(1));
% jr1 = matlabFunction(jr1);
% jr2 = diff(r,w(2));
% jr2 = matlabFunction(jr2); 
% Jr = @(x,y,w) [jr1, jr2];                                   %jacobiana del residuo
Jr =  @(x,y,w) [-(d./a).*exp(-w(2).*(x./a).^2), ...
                (d*w(1)./a).*exp(-w(2).*(x./a).^2).*(x./a).^2];
% ATTENZIONE ALLE PARENTESI NELLA JACOBIANA!

% f = @(x,w) (d*w(1) ./ a) .* exp(- w(2).*(x./a).^2);
% r = @(x,y,w) y - f(x,w);
% Jr = @(x,y,w) [-(d ./ a) .* exp(- w(2).*(x./a).^2),...
%     (d*w(1) ./ a) .* exp(- w(2).*(x./a).^2) .*(x./a).^2];

% dati da passare:
w_true = [U,A]';
x_nod = nodes(-0.5,0.5,49,1);                               %49 perchè qui n = n+1
x_nod = x_nod';
y_nod = f(x_nod,w_true);

% applicazione gauss-newton
w0 = [2,2]';
toll = 1e-6;
maxit = 1000;
[w_vect, it] = gauss_newton(x_nod, y_nod, r, Jr, w0, toll, maxit);
it

%% versione con syms per testare jacobian - NON FUNZIONA
% 
% clear
% clc
% 
% d = 1;
% a = 0.8;
% sym x
% sym y
% sym p
% sym v
% f = ((p.*d)./a).*exp((-v.*(x.^2))./(a.^2));    %funzione da def. (u)
% r =  y - f;                                    %residuo, da def
% jacobian (r, [x y p v])

%% versione con rumore gaussiano

sigma = 3e-2;
% rumore casuale, quindi genero con comando rand
y_noisy = f(x_nod,w_true) + sigma*randn(size(x_nod));
[w_vect, it] = gauss_newton(x_nod, y_noisy, r, Jr, w0, toll, maxit);
it

%% esercizio reti neurali - punto 2a esercizio 9 - alleno rete con sgd (gradiente stocastico)

clear
clc

activation_fn = 'Sigmoid';                  %stringa f di attivazione rete neurale
f = @(x) x.*(sin(4.*pi.*x))+(x.^2);         %f da approssimare
maxit = 5e4;                                %numero massimo di iterazioni training

%inizializzo input x 
% (devo sceglierne 100 casuali da distibuzione uniforme in [0,1]
n_train = 100;
x_train = rand(1,n_train);
y_train = f(x_train);

% dimensioni input, output e hidden
d_in = 1;               %rete neurale a singolo strato
d_out = 1;
d_hidden = 20;          %dimensione hidden layer

% inizializzazione weights matrices e bias vectors 
% [sampling da distribuzione uniforme in 
% [-sqrt(k),sqrt(k)], con k = d_in]
W1 = 2*sqrt(d_in)*rand(d_hidden, d_in)-sqrt(d_in);
b1 = 2*sqrt(d_in)*rand(d_hidden, 1)-sqrt(d_in);
W2 = 2*sqrt(d_hidden)*rand(d_out, d_hidden)-sqrt(d_hidden);
b2 = 2*sqrt(d_hidden)*rand(d_out, 1)-sqrt(d_hidden);
params = {W1, b1, W2, b2};      %vettore parametri inizializzato

minibatch_size = 32;            %dim minibatch da estrarre

% CICLO FOR PER ALLENARE LA RETE - VERSIONE CON MINIBATCH
for i = 1:maxit

    % estraggo minibatch (meno dati da elaborare)
    [x_minibatch, y_minibatch] = get_minibatch(x_train,y_train,minibatch_size);

    % calcolo output rete, hidden layer e preattivazioni
    [y_hat, h, z] = nn_forward(x_minibatch,params,activation_fn);

    % calcolo i gradienti da passare a sgd
    [~, grads] = nn_backward(y_minibatch, y_hat, x_minibatch, h, z, params, activation_fn);

    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia

    % aggiorno parametri con gradiente stocastico
    [params] = sgd_step(params, grads, lr);
end
% params
% per qualche motivo non va (segna randsize come inesistente, ma c'è)

% CICLO FOR PER ALLENARE LA RETE - VERSIONE SENZA MINIBATCH
for i = 1:maxit

    % estraggo minibatch (meno dati da elaborare)
    % [x_minibatch, y_minibatch] = get_minibatch(x_train,y_train,minibatch_size);

    % calcolo output rete, hidden layer e preattivazioni
    [y_hat, h, z] = nn_forward(x_train,params,activation_fn);

    % calcolo i gradienti da passare a sgd
    [~, grads] = nn_backward(y_train, y_hat, x_train, h, z, params, activation_fn);

    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia

    % aggiorno parametri con gradiente stocastico
    [params] = sgd_step(params, grads, lr);
end
% params

%% punto 2b esercizio 9 - alleno rete con adam

% praticamente come sopra, ma si devono inizializzare anche decay_rate 
% perchè richiesti dal metodo adam_step

clear
clc

activation_fn = 'Sigmoid';                  %stringa f di attivazione rete neurale
f = @(x) x.*(sin(4.*pi.*x))+(x.^2);         %f da approssimare
maxit = 5e4;                                %numero massimo di iterazioni training

%inizializzo input x 
% (devo sceglierne 100 casuali da distibuzione uniforme in [0,1]
n_train = 100;
x_train = rand(1,n_train);
y_train = f(x_train);

% dimensioni input, output e hidden
d_in = 1;               %rete neurale a singolo strato
d_out = 1;
d_hidden = 20;          %dimensione hidden layer

% inizializzazione weights matrices e bias vectors 
% [sampling da distribuzione uniforme in 
% [-sqrt(k),sqrt(k)], con k = d_in]
W1 = 2*sqrt(d_in)*rand(d_hidden, d_in)-sqrt(d_in);
b1 = 2*sqrt(d_in)*rand(d_hidden, 1)-sqrt(d_in);
W2 = 2*sqrt(d_hidden)*rand(d_out, d_hidden)-sqrt(d_hidden);
b2 = 2*sqrt(d_hidden)*rand(d_out, 1)-sqrt(d_hidden);
params = {W1, b1, W2, b2};      %vettore parametri inizializzato

minibatch_size = 32;            %dim minibatch da estrarre

% inizializzo parametri specifici per Adam
lr = 2e-2;
beta1 = .8;
beta2 = .8;
% inizializzazione a zero dei momenti per Adam
m = {0*W1, 0*b1, 0*W2, 0*b2};
v = {0*W1, 0*b1, 0*W2, 0*b2};

% CICLO FOR PER ALLENARE LA RETE - VERSIONE CON MINIBATCH
for i = 1:maxit

    % estraggo minibatch (meno dati da elaborare)
    [x_minibatch, y_minibatch] = get_minibatch(x_train,y_train,minibatch_size);

    % calcolo output rete, hidden layer e preattivazioni
    [y_hat, h, z] = nn_forward(x_minibatch,params,activation_fn);

    % calcolo i gradienti da passare ad adam
    [~, grads] = nn_backward(y_minibatch, y_hat, x_minibatch, h, z, params, activation_fn);

    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia
    
    % aggiorno parametri con adam
    [params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, i);
end
% params
% per qualche motivo non va (segna randsize come inesistente, ma c'è)

% CICLO FOR PER ALLENARE LA RETE - VERSIONE SENZA MINIBATCH
for i = 1:maxit

    % estraggo minibatch (meno dati da elaborare)
    % [x_minibatch, y_minibatch] = get_minibatch(x_train,y_train,minibatch_size);

    % calcolo output rete, hidden layer e preattivazioni
    [y_hat, h, z] = nn_forward(x_train,params,activation_fn);

    % calcolo i gradienti da passare ad adam
    [~, grads] = nn_backward(y_train, y_hat, x_train, h, z, params, activation_fn);

    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia

    % aggiorno parametri con adam
    [params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, i);
end
params