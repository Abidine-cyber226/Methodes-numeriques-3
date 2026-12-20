function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    // Q11-Q14 : c=1, vitesse initiale nulle, bords fixes.
    if size(N,"*")<>1 | ~isreal(N) | isnan(N) | isinf(N) | N<3 | N<>floor(N) then
        error("N doit etre un entier fini >=3");
    end
    if size(T,"*")<>1 | ~isreal(T) | isnan(T) | isinf(T) | T<=0 then
        error("T doit etre reel fini et strictement positif");
    end
    if size(nucible,"*")<>1 | ~isreal(nucible) | isnan(nucible) | isinf(nucible) | nucible<=0 then
        error("nucible doit etre reel fini et strictement positif");
    end

    h=1/N; x=(0:N)'*h;
    m=ceil(T/(nucible*h));
    dt=T/m; nu=dt/h;

    U0=g(x);
    if or(size(U0)<>[N+1 1]) | ~isreal(U0) | or(isnan(U0)) | or(isinf(U0)) then
        error("g doit renvoyer N+1 valeurs reelles finies en colonne");
    end
    if max(abs(U0([1,$])))>1d-12 then
        error("g doit respecter les deux bords fixes nuls");
    end
    U0(1)=0; U0($)=0;

    W=zeros(N+1,m+1);
    W(:,1)=U0;
    H=zeros(m+1,2);
    H(1,:)=[0,norm(U0,%inf)];

    // Premier pas de Taylor avec vitesse initiale nulle.
    U=U0;
    U(2:N)=U0(2:N)+0.5*nu^2*(U0(1:N-1)-2*U0(2:N)+U0(3:N+1));
    U(1)=0; U($)=0;
    W(:,2)=U;
    H(2,:)=[dt,norm(U,%inf)];
    ancien=U0;

    // Recurrence centree : U^{n+1}=2U^n-U^{n-1}+nu^2 Delta_x U^n.
    for j=2:m
        suivant=2*U-ancien;
        suivant(2:N)=suivant(2:N)+nu^2*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        suivant(1)=0; suivant($)=0;
        ancien=U;
        U=suivant;
        W(:,j+1)=U;
        H(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction
