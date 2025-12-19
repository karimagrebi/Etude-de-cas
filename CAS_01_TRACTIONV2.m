clear all
close all

%--------------------------------------------------------------------------
%Module paramètres géometrique 
%--------------------------------------------------------------------------
'Module paramètres géometrique' 
dx=0.2;%input('entré la première dimension de la plaque dx='); 
l=dx;
%--------------------------------------------------------------------------

ndt=500%input('entrer le nombre de pas de temps pour pas de temps = 0.00005s et v donnée et une distance parcourue de 50 mm : ndt = ')

%--------------------------------------------------------------------------
%Module paramètres thermo-mécanique
%--------------------------------------------------------------------------
'Module paramètres thermo-mécanique'
%ro=7500000; %g/m^3;
ro=7500%Kg/m^3;
%chaleur latente massique 
Cp=602;%j/c.Kg;
%temperature initial
Ti=20;
%temperature de chauffe 
Ta=20;
Tf=170;
%condictivité thermique 
Ks=24;%w/c.m;
%coeffitient de convection 
hc=11.3 ;%(w/c.m^2);
%delatation thermique
del=2.5*10^(-5);



%Module de young
E=2*10^11; % Pa
%module de poisson
mu=0.3333333;
Xci=E/(1-2*mu);
lmd=mu*E/[(1-2*mu)*(1+mu)];
nu=E/[2*(1+mu)];
del=2.5*10^(-5);
%limite elastique
segmayeld=2*10^8; %en Pa
%amodecruiscine=2;
%Cmodecruiscine=2*10^10;
bmodecruisisot=900;
Qmodecruisisot=exp(25.65);

bmodecruisisot=550;%1200;
Qmodecruisisot=500*10^8;%exp(26.0);
Q=Qmodecruisisot;
b=bmodecruisisot;
C=0;%Qmodecruisisot;
a=0;%bmodecruisisot;
kd=0

ul=10^(-5);
Vtract=ul/5

%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%Module paramètres soudage
%--------------------------------------------------------------------------
 %--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%Module maillage
%--------------------------------------------------------------------------
'Module maillage'

nx =11;%input('nombre de noeud suivant x nx =')
px = dx/(nx-1);
%pas de temps 
dt=0.5;
%nombre de pas de temps 
%ndt=5/dt

    for i=1:nx
        g = i;
        c{g}=[(i-1)*px ] ;%matrice qui contient les coordonnées de noeud (en mm) en fonction du numérode noeud globale 
        ne(i)=g;                      % matrice qui contient le numéro de noeud global en fonction des numéro i suivant x ; j suivant y 
        nei{g}=[i];                   % matrice inverse de ne contient le numéro i suivant x et le numéro j suivant y de noeud numéro global k
   X(g)=(i-1)*px ;
    end                
    
compt1=1;

    for i=1:nx-1
      g = ne(i); 
      e(g)=compt1;
      nombelem=compt1;
      compt1=compt1+1;  
    end

     for i=1:nx-1
        g=ne(i);
        h{e(g),1} = c{ne(i)};                         
        h{e(g),2} = c{ne(i+1)};
        con(e(g),1) = ne(i);
        con(e(g),2) = ne(i+1);
     end
 con
    %--------------------------------------------------------------------------
            x1 = h{1,1}(1);
            x2 = h{1,2}(1);
            
%--------------------------------------------------------------------------
%Module fonction d'interpolation
%--------------------------------------------------------------------------
           
            Fi1 =@(x)(1/(x1-x2))*[(x-x2)];
            Fi2 =@(x)(1/(x2-x1))*[(x-x1)];
            dFix1=(1/(x1-x2));
            dFix2=(1/(x2-x1));
            
                    
            Cc={Fi1, Fi2};
            dCc=[dFix1, dFix2];
           
            
            
 %--------------------------------------------------------------------------
 %module calcul des integrale 
 %------------------------------------------------------------------------

 
  
  
for i=1:2
     for j=1:2
         pr=dCc(j)*dCc(i);
         IKint(i,j)=pr*(x2-x1);
     end 
 end 
   
 
 
for i=1:2
    vectnul(i)=0;
    for j=1:2
        Matnul(i,j)=0;
    end
end
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%module constructon des matrice elementaire
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%module condition au limite 
%--------------------------------------------------------------------------
%Kpext=(Irpext1+Irpext2)
%--------------------------------------------------------------------------
%puissance interieur 
 Kmec=-E*IKint
 %puissance exterieur

  Kemec=Kmec  ;
 %-------------------------------------------------------------------------
 %-------------------------------------------------------------------------
 %Module assemblage
 %-------------------------------------------------------------------------
  
        Kmecg(nx,nx)=0;
    
    
    for g=1:nombelem
        for i=1:2
            for j=1:2
                 Kmecg(con(g,i),con(g,j))=Kmecg(con(g,i),con(g,j))+Kemec(i,j);
                
            end
        end
    end
Kg=Kmecg

    
           maxK=abs(max(max(Kmecg)));
           Kmecg(1,1)=Kmecg(1,1)+10^10*[0.8*maxK];
           Kmecg(nx,nx)=Kmecg(nx,nx)+10^10*[0.8*maxK];
           
           
           det(Kmecg)
           [L,U] = lu(Kmecg);
   
    n=1;
    %----------------------------------------------------------------------
    %----------------------------------------------------------------------
    %Module initialisation
    %----------------------------------------------------------------------
    
  
    for i=1:nx
        Uxoldg(i)=0;
        Uxdemoldg(i)=0;
        vectnulg(i)=0;;
    end
    
    
    for g=1:nombelem
        Epsoldg(g)=0;
        Segold(g)=0;
    end 
    %----------------------------------------------------------------------
     
%--------------------------------------------------------------------------
%Modul resolution du système
%--------------------------------------------------------------------------

Vtract=0.01
%'Fg(nx)=0;
ndt=1
%dt=0.001


    t=1;
    Fmecg=vectnulg';
  
    Fmecg(nx)=Fmecg(nx)+ (Vtract*(dt*t)^2)*10^10*[0.8*maxK];
   
    
    Uxnewg = U\(L\Fmecg);
   
    Uxoldg(:)=Uxdemoldg(:);
    Uxdemoldg(:) =0.5*[Uxnewg(:) + Uxoldg(:)];
    
    
    for g=1:nombelem
       Epsnewg(g)=0;
       for i=1:2
           Epsnewg(g)=Epsnewg(g) + Uxnewg(con(g,i))*dCc(i);
       end  
    
       D(g)=(Epsnewg(g)-Epsoldg(g))/dt;
       Segnew(g)=[(2*nu)*D(g)]*dt + Segold(g);
       
      
    end  
    
        dep(t)=Uxnewg(nx);
        epselon(t)=Epsnewg(4);
        segma(t)= Segnew(4);
        
        T(t)=t*dt;
  
 
    
    


Udx=(Vtract*(dt*ndt)^2);

Usa=@(x)Udx/dx*x;


for i=1:nx
    x(i)=(i-1)*px;
    Uanal(i)=Usa(x(i));
end



  plot(x,Uxnewg,'- bo','LineWidt',2,'MarkerSize',5,'MarkerFaceColor','b'),hold on ,plot(x,Uanal,'o r','LineWidt',2,'MarkerSize',12)%,'MarkerFaceColor','k'
  grid on
  
  
 xlabel('Abscisse en mm','Fontsize',20);
 ylabel('Déplacement en mm','Fontsize',20);

h = legend({'Sol. numérique ','Sol. analytique'},'Location','NorthEast','FontSize',20);

%axis([0 700 0  110])
grid on

grid minor
ax = gca;
ax.GridAlpha = 0.5;
ax.FontSize = 20;

F=Fmecg'

X
