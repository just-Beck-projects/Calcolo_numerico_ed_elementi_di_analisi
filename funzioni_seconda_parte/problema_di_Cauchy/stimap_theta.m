function [p] = stimap_theta(Eh, hv)

% Per qualche motivo NON FUNZIONA come file a parte
% ma funziona mettendo l'algoritmo da solo nello script
% 
% 
% stima algebrica ordine di convergenza del theta metodo
% (applico direttamente la formula)
% 
% INPUT
% Eh      vettore contenente l'errore
%         calcolato con passi di discretizzazione variabili
% hv      vettore dei passi di discretizzazione
% 
% OUTPUT
% p       ordine di convergenza stimato
p=0;
n = size(hv,1);
for i = 2:n
    p = (log(Eh(i-1)/Eh(i))/log(hv(i-1)/hv(i)));
end

% p = p_f(end)

end