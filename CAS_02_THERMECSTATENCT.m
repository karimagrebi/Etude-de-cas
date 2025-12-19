clear all
close all

%--------------------------------------------------------------------------
%Module paramètres géometrique 
%--------------------------------------------------------------------------
'Module paramètres géometrique' 
dx=0.1;%input('entré la première dimension de la plaque dx='); 
l=dx;
%--------------------------------------------------------------------------

ndt=10;%input('entrer le nombre de pas de temps pour pas de temps = 0.00005s et v donnée et une distance parcourue de 50 mm : ndt = ')

%--------------------------------------------------------------------------
%Module paramètres thermo-mécanique
%--------------------------------------------------------------------------
% Température maximale
 Tm=100


%Delatation thermique
del=2.5*10^(-5);

%Module de young
E=2*10^8; % Pa


%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%Module paramètres soudage
Temp=@(x)(4*Tm/l)*(x-x.^2/l); 
dTemp=@(x)(4*Tm/l)*(1-2*x/l); 
%--------------------------------------------------------------------------
 
for i=1:2
    vnul(i)=0;
    for j=1:2
        Matnul(i,j)=0;
    end
end
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%Module maillage
%--------------------------------------------------------------------------
'Module maillage'

nx =21;%input('nombre de noeud suivant x nx =')
px = dx/(nx-1);
%pas de temps 
dt=0.1;
%nombre de pas de temps 
%ndt=5/dt

for i=1:nx
    g = i;
    c{g}=[(i-1)*px ] ;%matrice qui contient les coordonnées de noeud (en mm) en fonction du numérode noeud globale 
    ng(i)=g;                      % matrice qui contient le numéro de noeud global en fonction des numéro i suivant x ; j suivant y 
    ngi{g}=[i];                   % matrice inverse de ne contient le numéro i suivant x et le numéro j suivant y de noeud numéro global k
    X(g)=[(i-1)*px ] ;
end                
    
    compt1=1;

    for i=1:nx-1
      g = ng(i); 
      e(g)=compt1;
      nombelem=compt1;
      compt1=compt1+1;  
    end

    for i=1:nx-1
        g=ng(i);
        h{e(g),1} = c{ng(i)};                         
        h{e(g),2} = c{ng(i+1)};
        con(e(g),1) = ng(i);
        con(e(g),2) = ng(i+1);
    end 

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
 %CALCUL DES MATRICES ELEMENTAIRES
 %------------------------------------------------------------------------

 
 for i=1:2
     for j=1:2
         pr=dCc(j)*dCc(i);
         Iint(i,j)=pr*(x2-x1);
     end 
 end 
         
 for i=1:2
     for j=1:2
         pr=@(x)dCc(j)*Cc{i}(x);
         Ifluxsx1(i,j)=pr(x1);
         Ifluxsx2(i,j)=pr(x2);
     end 
 end
 
 
  for i=2:nx-2
      g=ng(i);
      Kmecext{g}=E*( Ifluxsx2 - Ifluxsx1);
      Fmecthext{g}=vnul;
  end
  
  g=ng(1);
  Kmecext{g}=E*( Ifluxsx2 - Ifluxsx1);
  for u=1:2
      x1 = h{g,1}(1);
      Fmecthext{g}(u)=-E*del*Temp(x1)*Cc{u}(x1);
  end
   
  g=ng(nx-1);
  Kmecext{g}=E*( Ifluxsx2 - Ifluxsx1);
  for u=1:2
      x2 = h{g,2}(1);
      Fmecthext{g}(u)=E*del*Temp(x2)*Cc{u}(x2);
  end

  Kmecint=E*Iint;
   
   for g=1:nombelem
       for u=1:2
           x1 = h{g,1}(1);
           x2 = h{g,2}(1);
           Fi1 =@(x)(1/(x1-x2))*[(x-x2)];
           Fi2 =@(x)(1/(x2-x1))*[(x-x1)];
              
           Fi={Fi1, Fi2};
           pr=@(x)dTemp(x).*Fi{u}(x);
           Fgrth{g}(u)=E*del*quad(pr,x1,x2);
       end  
   end 
   
   for g=1:nombelem
       Kmec{g} = - Kmecint;
   end


%--------------------------------------------------------------------------
%ASSEMBLAGE
%--------------------------------------------------------------------------

   Kmecg(nx,nx)=0;
   Fmecthextg(nx)=0;
   Fgrthg(nx)=0;
  
   for g=1:nombelem
       for i=1:2
           for j=1:2
               Kmecg(con(g,i),con(g,j))=Kmecg(con(g,i),con(g,j)) + Kmec{g}(i,j);
           end    
           Fmecthextg(con(g,i))=Fmecthextg(con(g,i))+Fmecthext{g}(i);
           Fgrthg(con(g,i))=Fgrthg(con(g,i))+Fgrth{g}(i);
       end  
   end 
  
   
   Fg=Fgrthg 
   
%--------------------------------------------------------------------------
%DEPLACEMENT IMPOSEE
%--------------------------------------------------------------------------

   
   Kmecg(1,1)=Kmecg(1,1)+10^15*abs(max(max(Kmecg)));
   Kmecg(nx,nx)=Kmecg(nx,nx)+10^15*abs(max(max(Kmecg)));
  % Fg(nx)=Fg(nx)+10^15*abs(max(max(Kmecg)))*0.00001
   Matresol=inv(Kmecg);
   
 %--------------------------------------------------------------------------
%RESOLUTION ET AFFICHAGE
%--------------------------------------------------------------------------

    U = Fg*inv(Kmecg)

    for i=1:nx
        Unewg(i)=U(i);
    end  

    Us=@(x)-(4*Tm*del/dx)*(dx*x/6 -  x.^2/2 + x.^3/(3*dx));

 
   
   
   
    for i=1:nx
        x(i)=px*(i-1);
        Usol(i)=Us(x(i));
        Tch(i)=Temp(x(i));
    end



    fig2=figure

    plot(x,Tch,'- r','LineWidth',2)
    xlabel('Abscisse en mm','Fontsize',20);
    ylabel('Température en °C','Fontsize',20);
    h = legend({'Champs de température '},'Location','NorthEast','FontSize',20);
    axis([0 0.10 0  150])
    grid on
    grid minor
    ax = gca;
    ax.GridAlpha = 0.5;
    ax.FontSize = 20;
    
    fig1=figure
    plot(x,Unewg,'- bo','LineWidt',2,'MarkerSize',5,'MarkerFaceColor','b'),hold on ,plot(x,Usol,'o r','LineWidt',2,'MarkerSize',12)%,'MarkerFaceColor','k'
    grid on
    xlabel('Abscisse en mm','Fontsize',20);
    ylabel('Déplacement en mm','Fontsize',20);
    h = legend({'Sol. numérique ','Sol. analytique'},'Location','NorthEast','FontSize',20);
    %axis([0 700 0  110])
    grid minor
    ax = gca;
    ax.GridAlpha = 0.5;
    ax.FontSize = 20;

   
   
   
   
   
   
   
   
   
   
   
   
   
   
   
   
   
   
   
   