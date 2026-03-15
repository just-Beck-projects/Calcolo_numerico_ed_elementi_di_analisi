% condizioni e ordini di convergenza

%% potenze

% k se A generica, 2k se A hermitiana? o fare stimap?

%% bisez

% converge ma non si può dire con quale ordine

%% newton

% EQUAZIONI NON LINEARI
% quadratica per zero semplice
% o zero multiplo SOLO SE newton modificato.
% lineare se zero multiplo E newton NON modificato

% OTTIMIZZAZIONE (NEWTON ESATTO -> alpha_k =1)
% quadratica se det(HessPhi) =/= 0
% lineare se det(HessPhi) = 0
% 
% in generale converge a punti stazionari, non necessariamente di minimo

%% ptofis

%VERSIONE SCALARE E GLOBALE 
% o si deve trovare la costante L
% [abs(phi(a)-phi(b))<= L*abs(a-b)
% con L tra 0 e 1, che dovrebbe essere max(abs(dphi(x)))]
% 
% o si deve dimostrare che abs(phi'(x))<1
% per ogni valore di x appartenente all'intervallo [a,b]

%VERSIONE SCALARE & LOCALE
% LINEARE -> |dphi(alpha)|<1
% QUADRATICA -> dhpi(alpha)=0; d2phi(alpha) =\=0

%VERSIONE SISTEMI
%phi di classe C1 + x abbastanza vicino al punto fisso alpha
% e raggio spettrale della jacobiana, valutata in alpha, <1
% (praticamente calcolare Jacobiana in generale, poi calcolarla per alpha
% e dopo imporre raggio spettrale <1).
% in tal caso, la convergenza del metodo è ALMENO LINEARE

%% sezione aurea

% converge, ma non si può dire con quale ordine
% -> err_stim tende a 0 linearmente
% ma err_reale fluttua

%% interpolazione quadratica (derivative-free)

% convergenza super-lineare -> p = 1.3247

%% gradiente 

% SISTEMI LINEARI - FUNZIONE ENERGIA
% convergenza lineare -> tanto più veloce quanto più d<1
% (e d ha valori piccoli se A è ben condizionata)

% OTTIMIZZAZIONE - FUNZIONE OBIETTIVO GENERICA
% ordine di convergenza <= 1 (al più lineare)

%% gradiente coniugato (conjgrad) 

% SISTEMI LINEARI - FUNZIONE ENERGIA
% convergenza superlineare (più che lineare, ma non quadratica)
% dipende dal fatto che il fattore di abbattimento c è minore di d
% converge in al più n iterazioni in aritmetica esatta

% OTTIMIZZAZIONE - FUNZIONE OBIETTIVO GENERICA
% ordine di convergenza >= 1 (almeno lineare, in genere super-lineare)

%% quasi newton per ottimizzazione (bfgs /broyden)

%convergenza superlineare (p>1 ma p<2)