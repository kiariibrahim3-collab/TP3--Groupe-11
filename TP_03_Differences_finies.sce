// =====================================================================
// TP03 S4 -- Differences finies (Poisson, chaleur FTCS, ondes)
// Institut 2iE - MN2 - Dr Babacar LEYE - Scilab 6.1.1 / 2025

// =====================================================================
clear; clc;
GRAPHIQUES = %t; 

function [x,U,rho]=poisson1d(N,f,alpha,beta)
    
    // Convention : N intervalles, h=1/N, N-1 inconnues interieures.
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    // Assemblage ligne par ligne du stencil -U(i-1)+2U(i)-U(i+1)=h^2 f(xi)
    A=zeros(n,n);
    for i=1:n
        A(i,i)=2;
        if i>1 then A(i,i-1)=-1; end
        if i<n then A(i,i+1)=-1; end
    end
    fx=f(x(2:N));
    if or(size(fx)<>[n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then
        error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs");
    end
    b=h^2*fx;
    b(1)=b(1)+alpha;      // terme connu alpha ajoute a la 1ere equation, non remultiplie par h^2
    b($)=b($)+beta;       // terme connu beta ajoute a la derniere equation
    Uint=A\b;              // resolution directe, pas d'inverse explicite
    U=[alpha;Uint;beta];
    rho=norm((A*Uint-b)/h^2,%inf); // residu du systeme non redimensionne A_h U - F
endfunction

function [x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,epsilon)
    // Resout ut=uxx sur [0,1], bords nuls, u(x,0)=sin(pi x)+epsilon sin((N-1)pi x).
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier >=3"); end
    if size(T,"*")<>1 | ~isreal(T) | T<=0 | isnan(T) | isinf(T) then error("T doit etre fini et strictement positif"); end
    if size(rcible,"*")<>1 | ~isreal(rcible) | rcible<=0 | isnan(rcible) | isinf(rcible) then error("rcible doit etre fini et strictement positif"); end
    if size(epsilon,"*")<>1 | ~isreal(epsilon) | isnan(epsilon) | isinf(epsilon) then error("epsilon doit etre un scalaire fini"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(rcible*h^2)); dt=T/m; r=dt/h^2;
    U=sin(%pi*x)+epsilon*sin((N-1)*%pi*x); U(1)=0; U($)=0;
    histoire=zeros(m+1,2); histoire(1,:)=[0,norm(U,%inf)];
    for j=1:m
        Unouveau=U; // tableau distinct : la mise a jour ne doit pas utiliser des voisins deja modifies
        Unouveau(2:N)=U(2:N)+r*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        Unouveau(1)=0; Unouveau($)=0;
        U=Unouveau;
        histoire(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction

function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    // c=1, vitesse initiale nulle, bords fixes ; schema centre a deux niveaux.
    if size(N,"*")<>1 | ~isreal(N) | isnan(N) | isinf(N) | N<3 | N<>floor(N) then error("N entier fini >=3 requis"); end
    if size(T,"*")<>1 | ~isreal(T) | isnan(T) | isinf(T) | T<=0 then error("T reel fini positif requis"); end
    if size(nucible,"*")<>1 | ~isreal(nucible) | isnan(nucible) | isinf(nucible) | nucible<=0 then error("Courant cible reel fini positif requis"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(nucible*h)); dt=T/m; nu=dt/h;
    U0=g(x);
    if or(size(U0)<>[N+1,1]) | ~isreal(U0) | or(isnan(U0)) | or(isinf(U0)) then
        error("g doit renvoyer N+1 valeurs reelles finies en colonne");
    end
    if max(abs(U0([1,$])))>1d-12 then error("g doit respecter les deux bords nuls (donnee incompatible refusee)"); end
    U0(1)=0; U0($)=0;
    W=zeros(N+1,m+1); W(:,1)=U0;
    H=zeros(m+1,2); H(1,:)=[0,norm(U0,%inf)];
    // Premier pas : developpement de Taylor avec vitesse initiale nulle -> facteur 1/2
    U=U0;
    U(2:N)=U0(2:N)+0.5*nu^2*(U0(1:N-1)-2*U0(2:N)+U0(3:N+1));
    U(1)=0; U($)=0;
    W(:,2)=U; H(2,:)=[dt,norm(U,%inf)];
    ancien=U0; // deux niveaux anciens distincts conserves explicitement
    for j=2:m
        suivant=2*U-ancien;
        suivant(2:N)=suivant(2:N)+nu^2*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        suivant(1)=0; suivant($)=0;
        ancien=U; U=suivant;
        W(:,j+1)=U; H(j+1,:)=[j*dt,norm(U,%inf)];
    endfor
endfunction

// =====================================================================
// Q1 : verification manuelle N=4, f=2, alpha=0, beta=1
// =====================================================================
deff("y=f_const2(x)","y=2*ones(x)");
[x,U,rho]=poisson1d(4,f_const2,0,1);
printf("Q1  U interieur = %f %f %f (attendu 7/16,3/4,15/16)\n",U(2),U(3),U(4));

// =====================================================================
// Q2 : tests affine et quadratique (N=4,10,20) puis transfert
// =====================================================================
deff("y=f_zero(x)","y=0*x");
for N=[4 10 20]
    [x,U,rho]=poisson1d(N,f_zero,1,3);
    err_aff=max(abs(U-(1+2*x)));
    [x,U,rho]=poisson1d(N,f_const2,0,1);
    err_quad=max(abs(U-(2*x-x.^2)));
    printf("N=%d  err_affine=%e  err_quadratique=%e\n",N,err_aff,err_quad);
end

// Transfert : u*(x)=1+2x+sin(2 pi x) -> f=-u*''=4 pi^2 sin(2 pi x), bords u*(0),u*(1)
deff("y=ustar(x)","y=1+2*x+sin(2*%pi*x)");
deff("y=fstar(x)","y=4*%pi^2*sin(2*%pi*x)");
alpha_s=1+2*0+sin(0); beta_s=1+2*1+sin(2*%pi);
[x,U,rho]=poisson1d(20,fstar,alpha_s,beta_s);
err_transfert=max(abs(U-ustar(x)));
printf("Q2 transfert: alpha=%f beta=%f erreur=%e (non nulle : terme de troncature O(h^2), f non affine)\n",alpha_s,beta_s,err_transfert);

// =====================================================================
// Q3/Q4 : convergence Poisson, N=20,40,80, f=pi^2 sin(pi x)
// =====================================================================
deff("y=f_sin(x)","y=%pi^2*sin(%pi*x)");
Ns=[20 40 80]; Einf=zeros(3,1); E2h=zeros(3,1); rho_v=zeros(3,1); hvec=1 ./Ns';
for k=1:3
    [x,U,rho]=poisson1d(Ns(k),f_sin,0,0);
    uex=sin(%pi*x);
    Einf(k)=max(abs(U-uex));
    E2h(k)=sqrt(hvec(k)*sum((U(2:$-1)-uex(2:$-1)).^2));
    rho_v(k)=rho;
end
pN=[log(Einf(1)/Einf(2))/log(2); log(Einf(2)/Einf(3))/log(2); %nan];
printf("Tableau convergence Poisson (N,h,Einf,E2h,pN,rho):\n");
for k=1:3
    printf(" %d  %f  %e  %e  %f  %e\n",Ns(k),hvec(k),Einf(k),E2h(k),pN(k),rho_v(k));
end
csvWrite([Ns' hvec Einf E2h pN rho_v],"csv/Q3_convergence_poisson.csv",",",[],["N","h","Einf","E2h","pN","rho_inf"]);

if GRAPHIQUES then
    scf(1); clf();
    plot2d("ll",hvec,Einf,style=-9);
    ref=Einf(1)*(hvec/hvec(1)).^2;
    plot2d("ll",hvec,ref,style=2);
    xtitle("Figure 1 -- Erreur de Poisson en fonction de h (log-log), pente 2 de reference","h","E_inf");
    legend(["E_inf mesure","pente 2 (reference)"]);
    xs2png(1,"figures/fig1_poisson_convergence.png");
end

// =====================================================================
// Q5/Q6 : controles manuels de chaleurFTCS
// =====================================================================
// Q5 : N=4, r=0.4, un seul pas, valeur centrale attendue 0.7656854249
h=1/4; xx=(0:4)'*h; U0=sin(%pi*xx); U0(1)=0; U0($)=0;
U1=U0; U1(2:4)=U0(2:4)+0.4*(U0(1:3)-2*U0(2:4)+U0(3:5));
printf("Q5  noeud central apres 1 pas = %.10f (attendu 0.7656854249)\n",U1(3));

// Q6 : donnee (0,0,1,0,0), r=0.4, valeur centrale au 2e pas attendue 0.36
U0b=[0;0;1;0;0];
U1b=U0b; U1b(2:4)=U0b(2:4)+0.4*(U0b(1:3)-2*U0b(2:4)+U0b(3:5));
U2b=U1b; U2b(2:4)=U1b(2:4)+0.4*(U1b(1:3)-2*U1b(2:4)+U1b(3:5));
printf("Q6  centre au 2e pas = %.10f (attendu 0.36)\n",U2b(3));

// =====================================================================
// Q7 : diffusion FTCS, N=20, T=0.1, rcible=0.4, profils a 0,0.025,0.05,0.1
// =====================================================================
N=20; T=0.1; rcible=0.4;
[x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,0);
ref_final=exp(-%pi^2*T)*sin(%pi*x);
printf("Q7 diffusion : dt=%e r=%f ; temps final histoire=%f (attendu %f)\n",dt,r,histoire($,1),T);
printf("Q7 erreur vs reference exacte au temps final = %e\n",max(abs(U-ref_final)));
printf("Q7 bornes 0<=U<=1 respectees : %s\n",string(min(U)>=-1d-10 & max(U)<=1+1d-10));

// profils intermediaires : on relance chaleurFTCS jusqu'a chaque temps voulu
temps_voulus=[0 0.025 0.05 0.1];
profils=zeros(N+1,4); profils(:,1)=sin(%pi*x);
for k=2:4
    if temps_voulus(k)>0 then
        [xk,Uk,rk,hk,dtk]=chaleurFTCS(N,temps_voulus(k),rcible,0);
        profils(:,k)=Uk;
    end
end

if GRAPHIQUES then
    scf(3); clf();
    plot2d(x,profils,style=[1 2 3 4]);
    plot2d(x,ref_final,style=9);
    xtitle("Figure 3 -- Profils de diffusion FTCS a plusieurs temps (N=20, r=0.4)","x","U(x,t)");
    legend(["t=0","t=0.025","t=0.05","t=0.1","reference exacte t=0.1"]);
    xs2png(3,"figures/fig3_diffusion_profils.png");
end

// =====================================================================
// Q8/Q9 : instabilite FTCS, rcible=0.4 vs 0.6, perturbation haute frequence
// =====================================================================
N=20;
[x,U4,r4,hist4,dt4]=chaleurFTCS(N,0.1,0.4,1e-6);
[x,U6,r6,hist6,dt6]=chaleurFTCS(N,0.1,0.6,1e-6);
kmode=19;
G19_04=1-4*r4*sin(kmode*%pi/(2*N))^2;
G19_06=1-4*r6*sin(kmode*%pi/(2*N))^2;
printf("Q8 r reel(0.4)=%f G19=%f |G19|=%f ; r reel(0.6)=%f G19=%f |G19|=%f (>1 instable)\n",...
       r4,G19_04,abs(G19_04),r6,G19_06,abs(G19_06));

if GRAPHIQUES then
    scf(2); clf();
    plot2d("nl",hist4(:,1),hist4(:,2),style=1);
    plot2d("nl",hist6(:,1),hist6(:,2),style=5);
    xtitle("Figure 2 -- Normes maximales FTCS stable/instable vs temps","t","||U||_inf (log)");
    legend(["rcible=0.4 (stable)","rcible=0.6 (instable, contre-exemple)"]);
    xs2png(2,"figures/fig2_ftcs_stabilite.png");
end

// Q9 (suite) : convergence stable, N=20,40,80, rcible=0.4, donnee lisse, a T=0.1
Einf9=zeros(3,1); rows9=zeros(3,4);
for k=1:3
    [x,U,r,hist,dt]=chaleurFTCS(Ns(k),0.1,0.4,0);
    ref=exp(-%pi^2*0.1)*sin(%pi*x);
    Einf9(k)=max(abs(U-ref));
    rows9(k,:)=[Ns(k) hvec(k) dt r];
end
pN9=[log(Einf9(1)/Einf9(2))/log(2); log(Einf9(2)/Einf9(3))/log(2); %nan];
printf("Q9 convergence chaleur (rcible=0.4, T=0.1) : ordres %f puis %f (attendu proche de 2)\n",pN9(1),pN9(2));

// =====================================================================
// Q11 : ondes, controle N=4, T=0.2, nucible=0.8, g=sin(pi x)
// =====================================================================
deff("y=g_sin(x)","y=sin(%pi*x)");
[x,U,nu,H,dt,W]=ondes1d(4,0.2,0.8,g_sin);
printf("Q11 centre final = %.8f (attendu 0.81254834)\n",U(3));

// =====================================================================
// Q12 : convergence ondes, N=20,40,80, T=0.4, nucible=0.8
// =====================================================================
Einf12=zeros(3,1); rows12=zeros(3,4);
for k=1:3
    [x,U,nu,H,dt,W]=ondes1d(Ns(k),0.4,0.8,g_sin);
    ref=cos(%pi*0.4)*sin(%pi*x);
    Einf12(k)=max(abs(U-ref));
    rows12(k,:)=[Ns(k) hvec(k) dt nu];
end
pN12=[log(Einf12(1)/Einf12(2))/log(2); log(Einf12(2)/Einf12(3))/log(2); %nan];
csvWrite([rows12 Einf12 pN12],"csv/Q12_convergence_ondes.csv",",",[],["N","h","dt","nu","Einf","pN"]);
printf("Q12 ordres observes : %f puis %f (attendu proche de 2)\n",pN12(1),pN12(2));

// Figure 4 : convergence + profils du mode (N=40, T=0.75, nucible=0.8)
[x,U,nu,H,dt,W]=ondes1d(40,0.75,0.8,g_sin);
temps_q=[0 0.25 0.5 0.75];
if GRAPHIQUES then
    scf(4); clf();
    subplot(1,2,1);
    plot2d("ll",hvec,Einf12,style=-9);
    ref4=Einf12(1)*(hvec/hvec(1)).^2;
    plot2d("ll",hvec,ref4,style=2);
    xtitle("Convergence ondes (T=0.4)","h","E_inf");
    subplot(1,2,2);
    for k=1:4
        j=round(temps_q(k)/dt)+1;
        plot2d(x,W(:,j),style=k);
    end
    xtitle("Profils du mode (N=40)","x","U(x,t)");
    xs2png(4,"figures/fig4_ondes_convergence_profils.png");
end

// =====================================================================
// Q13 : deux fronts, impulsion compacte, N=200, nucible=0.8
// =====================================================================
function y=impulsion(x,centre)
    largeur=0.1;
    y=zeros(x);
    m=abs(x-centre)<largeur;
    y(m)=1-abs(x(m)-centre)/largeur;
    y(1)=0; y($)=0;
endfunction
function y=dalembert(x,t,centre)
    y=0.5*(impulsion(x-t,centre)+impulsion(x+t,centre));
endfunction

centre0=0.5;
deff("y=g_imp0(x)","y=impulsion(x,0.5)");
[x,U,nu,H,dt,W]=ondes1d(200,0.2,0.8,g_imp0);
date_contact0=min(centre0,1-centre0)-0.1;
printf("Q13 (centre=0.5) date de premier contact front/bord = %f (reference valide jusqu'a T=0.2)\n",date_contact0);
err_dalembert=max(abs(W(:,round(0.2/dt)+1)-dalembert(x,0.2,centre0)));
printf("Q13 erreur vs d'Alembert a t=0.2 = %e\n",err_dalembert);

centre1=0.4;
t_atteinte=min(centre1,1-centre1)-0.1;
printf("Q13 transfert (centre=0.4): le front le plus proche touche un bord vers t=%f ; reference valide seulement jusque-la\n",t_atteinte);

// Transfert demande par l'enonce : deplacer le centre a 0.4 et adapter la derniere

Tmax13=min(0.2,t_atteinte);
deff("y=g_imp1(x)","y=impulsion(x,0.4)");
[x,U1,nu1,H1,dt1,W1]=ondes1d(200,Tmax13,0.8,g_imp1);
err_hist13=zeros(size(H1,1),1);
for k=1:size(H1,1)
    err_hist13(k)=max(abs(W1(:,k)-dalembert(x,H1(k,1),centre1)));
end
csvWrite([H1(:,1) err_hist13],"csv/Q13_transfert_centre04.csv",",",[],["t","erreur_vs_dalembert"]);
printf("Q13 transfert : comparaison faite jusqu'a T=%f (derniere date utilisable), erreur max sur cet intervalle = %e\n",Tmax13,max(err_hist13));

if GRAPHIQUES then
    scf(5); clf();
    temps_q13=[0 0.05 0.1 0.15 0.2];
    for k=1:5
        j=round(temps_q13(k)/dt)+1;
        plot2d(x,W(:,j),style=k);
    end
    plot2d(x,dalembert(x,0.2,centre0),style=9);
    xtitle("Figure 5 -- Deux fronts (impulsion compacte, N=200) vs d''Alembert","x","U(x,t)");
    xs2png(5,"figures/fig5_ondes_impulsion.png");
end

// =====================================================================
// Q14 : contre-exemple controle, N=40, T=1, g=sin(pi x)+1e-6 sin(39 pi x)
// =====================================================================
deff("y=g14(x)","y=sin(%pi*x)+1e-6*sin(39*%pi*x)");
[x,U8,nu8,H8,dt8,W8]=ondes1d(40,1,0.8,g14);
[x,U11,nu11,H11,dt11,W11]=ondes1d(40,1,1.1,g14);
printf("Q14 Courant reel : cible 0.8 -> %f ; cible 1.1 -> %f\n",nu8,nu11);

if GRAPHIQUES then
    scf(6); clf();
    plot2d(H8(:,1),H8(:,2),style=1);
    plot2d(H11(:,1),H11(:,2),style=5);
    xtitle("Figure 6 -- Normes maximales ondes : stable (0.8) vs instable (1.1, CFL violee)","t","||U||_inf");
    xs2png(6,"figures/fig6_ondes_stabilite.png");
end

printf("\n=== TP03 termine : controles, tableaux, CSV et figures generes ===\n");
