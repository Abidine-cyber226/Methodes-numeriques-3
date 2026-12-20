function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    // A est le stencil sans facteur 1/h^2 : A_h=A/h^2.
    A=diag(2*ones(n,1))-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    fx=f(x(2:N));
    if or(size(fx)<>[n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then
        error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs");
    end
    b=h^2*fx;
    b(1)=b(1)+alpha;
    b($)=b($)+beta;
    Uint=A\b;
    U=[alpha;Uint;beta];
    rho=norm((A*Uint-b)/h^2,%inf);
endfunction
