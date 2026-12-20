// Chaleur: profils, convergence stable et contre-exemple instable.
Tch=.1; xh=(0:20)'/20; profilsH=[xh,sin(%pi*xh)];
for Tprofil=[.025 .05 .1]
    [xh,Uh,rh,Hh,dth]=chaleurFTCS(20,Tprofil,.4,0);
    profilsH=[profilsH,Uh];
end
refH=exp(-%pi^2*Tch)*sin(%pi*xh);
profilsH=[profilsH,refH];
csvWrite(profilsH,sortie+"chaleur_profils.csv");
scf(2); clf(); plot(profilsH(:,1),profilsH(:,2:6));
xtitle("Diffusion de la chaleur par FTCS","x","u(x,t)");
legend("t=0","t=0.025","t=0.05","t=0.1","Exact a t=0.1"); xgrid();
xs2png(2,sortie+"02_chaleur_profils.png");

tabH=zeros(3,5);
for j=1:3
    N=Ns(j); [xh,Uh,rh,Hh,dth]=chaleurFTCS(N,Tch,.4,0);
    eh=norm(Uh-exp(-%pi^2*Tch)*sin(%pi*xh),%inf);
    tabH(j,1:4)=[N,rh,dth,eh];
end
tabH(1:2,5)=log(tabH(1:2,4)./tabH(2:3,4))/log(2); tabH(3,5)=%nan;
csvWrite(tabH,sortie+"chaleur_convergence.csv");
// Valeur du premier pas Q5 et verification de la mise a jour simultanee Q6.
[xq5,Uq5,rq5,Hq5,dtq5]=chaleurFTCS(4,.4/16,.4,0);
V=[0;0;1;0;0]; V1=V;
V1(2:4)=V(2:4)+.4*(V(1:3)-2*V(2:4)+V(3:5));
V2=V1; V2(2:4)=V1(2:4)+.4*(V1(1:3)-2*V1(2:4)+V1(3:5));
validationH=[Uq5(3),V1(3),V2(3)];
csvWrite(validationH,sortie+"chaleur_controles_pas.csv");
[xs,Us,rs,Hstable,ds]=chaleurFTCS(20,.1,.4,1d-6);
[xi,Ui,ri,Hunstable,di]=chaleurFTCS(20,.1,.6,1d-6);
G19=1-4*ri*sin(19*%pi/40)^2;
csvWrite(Hstable,sortie+"FTCS_norme_stable.csv");
csvWrite(Hunstable,sortie+"FTCS_norme_instable.csv");
csvWrite([rs,ds;ri,di],sortie+"FTCS_pas_de_temps.csv");
scf(3); clf();
plot2d("nl",Hstable(:,1),Hstable(:,2),2);
plot2d("nl",Hunstable(:,1),Hunstable(:,2),5);
xtitle("Stabilite de FTCS","Temps","Norme maximale");
legend("Stable, r cible=0.4","Instable, r cible=0.6"); xgrid();
xs2png(3,sortie+"03_chaleur_stabilite.png");

deff("y=gmode_tp(x)","y=sin(%pi*x)");
// Ondes: convergence et profils du mode propre.
// Initialisation Q11, y compris la taille demandee pour W.
[xq11,Uq11,nuq11,Hq11,dtq11,Wq11]=ondes1d(4,.2,.8,gmode_tp);
erreurQ11=abs(Uq11(3)-(1+.32*(sqrt(2)-2)));
if erreurQ11>1d-12 then error("Echec du controle du premier pas des ondes"); end
csvWrite([nuq11,dtq11,Uq11(3),erreurQ11,size(Wq11,1),size(Wq11,2)],sortie+"ondes_controle_initialisation.csv");
tabW=zeros(3,6);
for j=1:3
    N=Ns(j); [xw,Uw,nuw,Hw,dtw,Ww]=ondes1d(N,.4,.8,gmode_tp);
    ew=norm(Uw-cos(%pi*.4)*sin(%pi*xw),%inf);
    tabW(j,1:5)=[N,1/N,dtw,nuw,ew];
end
tabW(1:2,6)=log(tabW(1:2,5)./tabW(2:3,5))/log(2); tabW(3,6)=%nan;
csvWrite(tabW,sortie+"ondes_convergence.csv");
xw=(0:80)'/80; profilsW=[xw,gmode_tp(xw)]; tempsW=[.25 .5 .75];
for j=1:3
    [xw,Uw,nuw,Hw,dtw,Ww]=ondes1d(80,tempsW(j),.8,gmode_tp);
    profilsW=[profilsW,Uw];
end
csvWrite(profilsW,sortie+"ondes_mode_profils.csv");
scf(4); clf(); subplot(1,2,1);
plot2d("ll",tabW(:,2),[tabW(:,5),tabW(1,5)*(tabW(:,2)/tabW(1,2)).^2]);
xtitle("Convergence des ondes","h","Erreur maximale");
legend("Erreur calculee","Pente 2"); xgrid();
subplot(1,2,2); plot(profilsW(:,1),profilsW(:,2:5));
xtitle("Mode propre","x","u(x,t)"); legend("t=0","t=0.25","t=0.5","t=0.75"); xgrid();
xs2png(4,sortie+"04_ondes_convergence_et_mode.png");

deff("y=gpulse_tp(x)","y=max(1-((x-.5)/.12).^2,0).^3");
deff("y=gpulse40_tp(x)","y=max(1-((x-.4)/.12).^2,0).^3");
deff("y=gpert_tp(x)","y=sin(%pi*x)+1d-6*sin(39*%pi*x)");
// Impulsion: d'Alembert tant que les fronts restent dans [0,1].
xpulse=(0:200)'/200; profPulse=[xpulse,gpulse_tp(xpulse)];
tempsPulse=[.05 .1 .15 .2]; errPulse=zeros(4,2);
for j=1:4
    Tp=tempsPulse(j); [xx,Up,nup,Hp,dtp,Wp]=ondes1d(200,Tp,.8,gpulse_tp);
    exactP=.5*(gpulse_tp(xpulse-Tp)+gpulse_tp(xpulse+Tp));
    errPulse(j,:)=[Tp,norm(Up-exactP,%inf)];
    profPulse=[profPulse,Up];
    if j==4 then profPulse=[profPulse,exactP]; end
end
csvWrite(errPulse,sortie+"ondes_impulsion_erreur.csv");
csvWrite(profPulse,sortie+"ondes_impulsion_profils.csv");
scf(5); clf(); plot(profPulse(:,1),profPulse(:,2:7));
xtitle("Propagation de l impulsion","x","u(x,t)");
legend("t=0","t=0.05","t=0.1","t=0.15","t=0.2","Reference a t=0.2"); xgrid();
xs2png(5,sortie+"05_ondes_impulsion.png");

// Centre deplace: le premier front atteint x=0 a t=0.4-0.12=0.28.
Tshift=.25; [xshift,Ushift,nushift,Hshift,dtshift,Wshift]=ondes1d(200,Tshift,.8,gpulse40_tp);
exactShift=.5*(gpulse40_tp(xshift-Tshift)+gpulse40_tp(xshift+Tshift));
errShift=norm(Ushift-exactShift,%inf);
csvWrite([.4,.12,.28,Tshift,errShift],sortie+"ondes_impulsion_decalee.csv");

// CFL: comparaison stable/instable et amplification du mode 39.
[xw,Uw,nus,HstableW,dtus,Wus]=ondes1d(40,1,.8,gpert_tp);
[xw,Ui,nui,HunstableW,dtui,Wui]=ondes1d(40,1,1.1,gpert_tp);
q=2-4*nui^2*sin(39*%pi/80)^2;
facteur=(-q+sqrt(q^2-4))/2;
csvWrite(HstableW,sortie+"ondes_norme_stable.csv");
csvWrite(HunstableW,sortie+"ondes_norme_instable.csv");
csvWrite([nus,dtus;nui,dtui],sortie+"ondes_courant.csv");
csvWrite([nui,facteur,HunstableW($,2)],sortie+"ondes_cfl_instable_diagnostic.csv");
scf(6); clf();
plot2d("nl",HstableW(:,1),HstableW(:,2),2);
plot2d("nl",HunstableW(:,1),HunstableW(:,2),5);
xtitle("Stabilite CFL des ondes","Temps","Norme maximale");
legend("Stable, nu cible=0.8","Instable, nu cible=1.1"); xgrid();
xs2png(6,sortie+"06_ondes_stabilite_CFL.png");
