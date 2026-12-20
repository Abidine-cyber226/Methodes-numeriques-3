deff("y=fzero_tp(x)","y=zeros(x)");
deff("y=fdeux_tp(x)","y=2*ones(x)");
deff("y=fsin_tp(x)","y=%pi^2*sin(%pi*x)");
deff("y=ftransfert_tp(x)","y=4*%pi^2*sin(2*%pi*x)");
deff("y=utransfert_tp(x)","y=1+2*x+sin(2*%pi*x)");
// Poisson: tests des bords, transfert et convergence.
// Controle Q2 sur les trois maillages demandes dans le sujet.
for Ntest=[4 10 20]
    [xb,Ub,rb]=poisson1d(Ntest,fzero_tp,1,3);
    eaff=norm(Ub-(1+2*xb),%inf);
    [xb,Ub,rb]=poisson1d(Ntest,fdeux_tp,0,1);
    equad=norm(Ub-(2*xb-xb.^2),%inf);
    if eaff>1d-10 | equad>1d-10 then error("Echec du controle Q2"); end
end
Ns=[20 40 80]; testsP=zeros(3,3);
[xq1,Uq1,rq1]=poisson1d(4,fdeux_tp,0,1);
errQ1=norm(Uq1-(2*xq1-xq1.^2),%inf);
if errQ1>1d-12 then error("Echec du controle manuel de Poisson N=4"); end
for j=1:3
    N=Ns(j);
    [xp,Up,rp]=poisson1d(N,fzero_tp,1,3);
    ea=norm(Up-(1+2*xp),%inf);
    [xp,Uq,rq]=poisson1d(N,fdeux_tp,0,1);
    eq=norm(Uq-(2*xp-xp.^2),%inf);
    testsP(j,:)=[N,ea,eq];
    if ea>1d-10 | eq>1d-10 then error("Echec d un test affine ou quadratique de Poisson"); end
end
csvWrite(testsP,sortie+"poisson_tests_affine_quadratique.csv");
[xp,Up,rp]=poisson1d(20,ftransfert_tp,1,3);
erTransfert=norm(Up-utransfert_tp(xp),%inf);
rhoTransfert=rp;
csvWrite([xp,Up,utransfert_tp(xp),Up-utransfert_tp(xp)],sortie+"poisson_transfert.csv");
tabP=zeros(3,6);
for j=1:3
    N=Ns(j); [xp,Up,rp]=poisson1d(N,fsin_tp,0,0);
    ep=Up-sin(%pi*xp);
    tabP(j,1:4)=[N,1/N,norm(ep,%inf),sqrt(sum(ep(2:N).^2)/N)];
    tabP(j,6)=rp;
end
tabP(1:2,5)=log(tabP(1:2,3)./tabP(2:3,3))/log(2); tabP(3,5)=%nan;
csvWrite(tabP,sortie+"poisson_convergence.csv");
scf(1); clf();
plot2d("ll",tabP(:,2),[tabP(:,3),tabP(1,3)*(tabP(:,2)/tabP(1,2)).^2]);
xtitle("Convergence de Poisson","h","Erreur maximale");
legend("Erreur calculee","Pente 2"); xgrid();
xs2png(1,sortie+"01_poisson_convergence.png");
