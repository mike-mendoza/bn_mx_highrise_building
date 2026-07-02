clear,clc
tic;    % Inicia el contador


% 1.- DATOS GENERALES DEL EDIFICIO
Entrepisos=37;
N1=Entrepisos; % Número total de nodos de la viga de flexión
N2=Entrepisos; % Número total de nodos de la viga de corte
rz=zeros(Entrepisos,1); % Alturas de entrepiso en m
Lj=3.9; % Altura de entrepisos (m)
   for i=1:Entrepisos
       rz(i)=Lj;
   end
z=zeros(Entrepisos,1); % Vector de alturas en m
z(1)=rz(1);                       
for i=2:Entrepisos
    z(i)=z(i-1)+rz(i);
end
Z=zeros(Entrepisos+1,1); % Vector de alturas en m contando el nodo del suelo
Z(2:Entrepisos+1)=z;

H=z(Entrepisos); % Altura total del edificio

fprintf('\n');
m_u=235664; % Masa por unidad de longitud del edificio (kg/m)
Ff=5/6; % Factor de forma de la seccion transversal del edificio


% 2.- COMPORTAMIENTO MODAL DEL EDIFICIO

c_modal=2; % 1 (flexión pura), 2 (intermedio entre flexión y cortante), 3 (cortante puro)

if c_modal==1
   gamma_1=1.8750;
   fprintf('\n\n');
   T_f=input('Ingrese el periodo fundamental de vibrar del edificio con base fija en s: ');
   f_f=1/T_f;
   w_f=2*pi*f_f;
   fprintf('\n\n');
   disp('La rigidez lateral a flexión del edificio en N*m^2 es:');
   EI=((w_f^2)*m_u*(H^4))/(gamma_1^4)
   
elseif c_modal==2
    alfa=3.5; % Coeficiente adimensional de rigidez lateral del edificio
    p11 = 8.0564e-10;
    p12 = -1.3677e-07;
    p13 = 8.4444e-06;
    p14 = -0.00025511;
    p15 = 0.0040722;
    p16 = -0.032706;
    p17 = 0.090619;
    p18 = 1.8603;
    gamma_1=p11*(alfa^7)+p12*(alfa^6)+p13*(alfa^5)+p14*(alfa^4)+p15*(alfa^3)+p16*(alfa^2)+p17*(alfa^1)+p18;
    
    T_f=3.44; % Periodo de vibrar fundamental (s) del edificio sobre roca
    f_f=1/T_f;
    w_f=2*pi*f_f;
    EI=(4*(pi^2)*m_u*(H^4))/((T_f^2)*(gamma_1^2)*((gamma_1^2)+(alfa^2))); % Rigdez lateral a flexión (N*m^2)
    GAc=EI*((alfa^2)/(H^2)); % Rigidez lateral a cortante (N)
        
elseif c_modal==3
    gamma_1=pi/2;
    T_f=3.65; % Periodo de vibrar fundamental (s) del edificio sobre roca
    f_f=1/T_f;
    w_f=2*pi*f_f;
    GAc=((w_f^2)*m_u*(H^2))/(gamma_1^2); % Rigidez lateral efectiva a cortante del edificio (N)
    
end


% 3.- DATOS GENERALES DE LA VIGA DE FLEXIÓN

Barras=N1; % Número de barras o elementos finitos en que se discretiza la viga de flexión
Nodos=Barras; % Número total de nodos de la viga de flexión
GDL=3*Nodos; % Numero total de grados de libertad de la viga de flexión

if c_modal==1
    for i=1:Barras
        E(i)=EI/2;
    end
    for i=1:Barras
        I(i)=1;
    end
    for i=1:Barras
        A(i)=0;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       s(i)=0; 
    end
 
elseif c_modal==2
    for i=1:Barras
        E(i)=EI;
    end
    for i=1:Barras
        I(i)=1;
    end
    for i=1:Barras
        A(i)=0;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       s(i)=0; 
    end
    
elseif c_modal==3
    for i=1:Barras
        E(i)=1;
    end
    for i=1:Barras
        I(i)=1e+100;
    end
    for i=1:Barras
        G(i)=(GAc/Ff)/2;
    end
    for i=1:Barras
        A(i)=1;
    end
    for i=1:Barras
        Ac(i)=Ff;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       Poisson(i)=(E(i)/(2*G(i)))-1;
    end
    for i=1:Barras
       s(i)=((6*I(i))*(1+Poisson(i)))/(Ac(i)*(L(i)^2)); 
    end
end


% 4.- MATRIZ DE RIGIDEZ LATERAL DE LA VIGA DE FLEXIÓN

k=zeros(6,6);
K=zeros(GDL,GDL); % Matriz de rigidez global de la viga de flexión
for i=1:1
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    g1=[1 2 3];
    g2=[4 5 6];
    deltaK(g1,g1)=k(g2,g2);
    K=K+deltaK;
end

for i=2:2
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    deltaK([g1,g2],[g1,g2])=k;
    K=K+deltaK;
end

if Nodos>2
    for i=3:Barras
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    g1=g1+3;
    g2=g2+3;
    deltaK([g1,g2],[g1,g2])=k;
    K=K+deltaK;
    end
end


Ka=K; % Matriz de rigidez de la viga de flexión sin el grado de libertad axial
for i=1:2:(2*Nodos) % Bucle para eliminar el grado de libertad axial
    Ka(i,:)=[ ];
    Ka(:,i)=[ ];
end


KTT=Ka; % Bucle para extraer la submatriz KTT
for i=2:1:(Nodos+1) 
     KTT(i,:)=[ ];
     KTT(:,i)=[ ];
end

KTO=Ka; % Bucle para extraer la submatriz KTO
for i=2:1:(Nodos+1) 
     KTO(i,:)=[ ];
end
for i=1:1:Nodos
     KTO(:,i)=[ ];
end

KOT=Ka; % Bucle para extraer la submatriz KOT
for i=2:1:(Nodos+1) 
     KOT(:,i)=[ ];
end
for i=1:1:Nodos
     KOT(i,:)=[ ];
end

KOO=Ka; % Bucle para extraer la submatriz KOO
for i=1:1:Nodos
     KOO(i,:)=[ ];
     KOO(:,i)=[ ];
end

KD1=KTT-(KTO*(inv(KOO))*KOT); % Matriz de rigideces laterales de la viga de flexión en N/m 


% 5.- MATRIZ DE MASAS LATERALES DE LA VIGA DE FLEXIÓN

M=zeros(6,6);
MM=zeros(GDL,GDL); % Matriz global de masas de la viga de flexión
for i=1:1
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    g1=[1 2 3];
    g2=[4 5 6];
    deltaM(g1,g1)=M(g2,g2);
    MM=MM+deltaM;
end

for i=2:2
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    deltaM([g1,g2],[g1,g2])=M;
    MM=MM+deltaM;
end

if Nodos>2
    for i=3:Barras
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    g1=g1+3;
    g2=g2+3;
    deltaM([g1,g2],[g1,g2])=M;
    MM=MM+deltaM;
    end
end

MMa=MM; % Matriz de masas de la viga de flexión sin el grado de libertad axial
for i=1:2:(2*Nodos) %Bucle para eliminar el grado de libertad axial
    MMa(i,:)=[ ];
    MMa(:,i)=[ ];
end

MTT=MMa; %Bucle para extraer la submatriz MTT
for i=2:1:(Nodos+1) 
     MTT(i,:)=[ ];
     MTT(:,i)=[ ];
end

MTO=MMa; %Bucle para extraer la submatriz MTO
for i=2:1:(Nodos+1) 
     MTO(i,:)=[ ];
end
for i=1:1:Nodos
     MTO(:,i)=[ ];
end

MOT=MMa; %Bucle para extraer la submatriz MOT
for i=2:1:(Nodos+1) 
     MOT(:,i)=[ ];
end
for i=1:1:Nodos
     MOT(i,:)=[ ];
end

MOO=MMa; %Bucle para extraer la submatriz MOO
for i=1:1:Nodos
     MOO(i,:)=[ ];
     MOO(:,i)=[ ];
end

MD1=MTT-(MTO*(inv(KOO))*KOT)+(KTO*((inv(KOO))')*MOO*(inv(KOO))*KOT)-(KTO*((inv(KOO))')*MOT); % Matriz de masas laterales en kg de la viga de flexión


% 6.- DATOS GENERALES DE LA VIGA DE CORTE

Barras=N2; % Número de barras o elementos finitos en que se discretiza la viga de corte
Nodos=Barras; % Número total de nodos de la viga de corte
GDL=3*Nodos; % Numero total de grados de libertad de la viga de corte

if c_modal==1
    for i=1:Barras
        E(i)=EI/2;
    end
    for i=1:Barras
        I(i)=1;
    end
    for i=1:Barras
        A(i)=0;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       s(i)=0; 
    end
 
elseif c_modal==2
    for i=1:Barras
        E(i)=1;
    end
    for i=1:Barras
        I(i)=1e+100;
    end
    for i=1:Barras
        G(i)=GAc/Ff;
    end
    for i=1:Barras
        A(i)=1;
    end
    for i=1:Barras
        Ac(i)=Ff;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       Poisson(i)=(E(i)/(2*G(i)))-1;
    end
    for i=1:Barras
       s(i)=((6*I(i))*(1+Poisson(i)))/(Ac(i)*(L(i)^2)); 
    end
    
elseif c_modal==3
    for i=1:Barras
        E(i)=1;
    end
    for i=1:Barras
        I(i)=1e+100;
    end
    for i=1:Barras
        G(i)=(GAc/Ff)/2;
    end
    for i=1:Barras
        A(i)=1;
    end
    for i=1:Barras
        Ac(i)=Ff;
    end
    for i=1:Barras
        m(i)=m_u/2; 
    end
    L=rz;
    for i=1:Barras
       Poisson(i)=(E(i)/(2*G(i)))-1;
    end
    for i=1:Barras
       s(i)=((6*I(i))*(1+Poisson(i)))/(Ac(i)*(L(i)^2)); 
    end
end


% 7.- MATRIZ DE RIGIDEZ LATERAL DE LA VIGA DE CORTE

k=zeros(6,6);
K=zeros(GDL,GDL); % Matriz de rigidez global de la viga de corte
for i=1:1
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    g1=[1 2 3];
    g2=[4 5 6];
    deltaK(g1,g1)=k(g2,g2);
    K=K+deltaK;
end

for i=2:2
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    deltaK([g1,g2],[g1,g2])=k;
    K=K+deltaK;
end

if Nodos>2
    for i=3:Barras
    k=[(E(i)*A(i))/L(i),0,0,-(E(i)*A(i))/L(i),0,0;0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i))));-(E(i)*A(i))/L(i),0,0,(E(i)*A(i))/L(i),0,0;0,-(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),0,(12*E(i)*I(i))/((L(i)^3)*(1+(4*s(i)))),-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i))));0,(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(2*(1-(2*s(i)))*E(i)*I(i))/(L(i)*(1+(4*s(i)))),0,-(6*E(i)*I(i))/((L(i)^2)*(1+(4*s(i)))),(4*(1+s(i))*E(i)*I(i))/(L(i)*(1+(4*s(i))))];
    deltaK=zeros(GDL,GDL);
    g1=g1+3;
    g2=g2+3;
    deltaK([g1,g2],[g1,g2])=k;
    K=K+deltaK;
    end
end


Ka=K; % Matriz de rigidez de la viga de corte sin el grado de libertad axial
for i=1:2:(2*Nodos) % Bucle para eliminar el grado de libertad axial
    Ka(i,:)=[ ];
    Ka(:,i)=[ ];
end


KTT=Ka; % Bucle para extraer la submatriz KTT
for i=2:1:(Nodos+1) 
     KTT(i,:)=[ ];
     KTT(:,i)=[ ];
end

KTO=Ka; % Bucle para extraer la submatriz KTO
for i=2:1:(Nodos+1) 
     KTO(i,:)=[ ];
end
for i=1:1:Nodos
     KTO(:,i)=[ ];
end

KOT=Ka; % Bucle para extraer la submatriz KOT
for i=2:1:(Nodos+1) 
     KOT(:,i)=[ ];
end
for i=1:1:Nodos
     KOT(i,:)=[ ];
end

KOO=Ka; % Bucle para extraer la submatriz KOO
for i=1:1:Nodos
     KOO(i,:)=[ ];
     KOO(:,i)=[ ];
end

KD2=KTT-(KTO*(inv(KOO))*KOT); % Matriz de rigideces laterales de la viga de corte en N/m 


% 8.- MATRIZ DE MASAS LATERALES DE LA VIGA DE CORTE

M=zeros(6,6);
MM=zeros(GDL,GDL); % Matriz global de masas de la viga de corte
for i=1:1
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    g1=[1 2 3];
    g2=[4 5 6];
    deltaM(g1,g1)=M(g2,g2);
    MM=MM+deltaM;
end

for i=2:2
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    deltaM([g1,g2],[g1,g2])=M;
    MM=MM+deltaM;
end

if Nodos>2
    for i=3:Barras
    M(1,:)=[0.5,0,0,0,0,0];
    M(2,:)=[0,0.5,0,0,0,0];
    M(3,:)=[0,0,0,0,0,0];
    M(4,:)=[0,0,0,0.5,0,0];
    M(5,:)=[0,0,0,0,0.5,0];
    M(6,:)=[0,0,0,0,0,0];
    M=(m(i)*L(i))*M;
    deltaM=zeros(GDL,GDL);
    g1=g1+3;
    g2=g2+3;
    deltaM([g1,g2],[g1,g2])=M;
    MM=MM+deltaM;
    end
end

MMa=MM; % Matriz de masas de la viga de corte sin el grado de libertad axial
for i=1:2:(2*Nodos) %Bucle para eliminar el grado de libertad axial
    MMa(i,:)=[ ];
    MMa(:,i)=[ ];
end

MTT=MMa; %Bucle para extraer la submatriz MTT
for i=2:1:(Nodos+1) 
     MTT(i,:)=[ ];
     MTT(:,i)=[ ];
end

MTO=MMa; %Bucle para extraer la submatriz MTO
for i=2:1:(Nodos+1) 
     MTO(i,:)=[ ];
end
for i=1:1:Nodos
     MTO(:,i)=[ ];
end

MOT=MMa; %Bucle para extraer la submatriz MOT
for i=2:1:(Nodos+1) 
     MOT(:,i)=[ ];
end
for i=1:1:Nodos
     MOT(i,:)=[ ];
end

MOO=MMa; %Bucle para extraer la submatriz MOO
for i=1:1:Nodos
     MOO(i,:)=[ ];
     MOO(:,i)=[ ];
end

MD2=MTT-(MTO*(inv(KOO))*KOT)+(KTO*((inv(KOO))')*MOO*(inv(KOO))*KOT)-(KTO*((inv(KOO))')*MOT); % Matriz de masas laterales en kg de la viga de corte


% 9.- PERIODOS Y MODOS DE VIBRAR DE LA VIGA DE FLEXIÓN DESACOPLADA

[VC1,lam]=eig(KD1,MD1);
[w1,k]=sort(sqrt(diag(lam)));
VC1=VC1(:,k); % Modos de vibrar de la viga de flexión desacoplada con base fija
T1=(2*pi)./(w1); % Periodos de vibrar (s) de la viga de flexión desacoplada con base fija
f1=1./T1; % Frecuencias cíclicas (Hz) de la viga de flexión desacoplada con base fija


% 10.- PERIODOS Y MODOS DE VIBRAR DE LA VIGA DE CORTE DESACOPLADA

[VC2,lam]=eig(KD2,MD2);
[w2,k]=sort(sqrt(diag(lam)));
VC2=VC2(:,k); % Modos de vibrar de la viga de corte desacoplada con base fija
T2=(2*pi)./(w2); % Periodos de vibrar (s) de la viga de corte desacoplada con base fija
f2=1./T2; % Frecuencias cíclicas (Hz) de la viga de corte desacoplada con base fija


% 11.- MATRIZ DE MASAS LATERALES DEL EDIFICIO CON BASE FIJA 

NM=N1+N2; % Número total de masas laterales entre ambas vigas
MD3=zeros(NM,NM); % Matriz de masas laterales del sistema acoplado en kg
MD3(1:N1,1:N1)=MD1;
MD3((N1+1):NM,(N1+1):NM)=MD2;


% 12.- MATRIZ DE RIGIDEZ LATERAL DEL EDIFICIO CON BASE FIJA  

K1=zeros(NM,NM); % Matriz que contiene las matrices de rigideces laterales de ambas vigas en N/m
K1(1:N1,1:N1)=KD1;
K1((N1+1):NM,(N1+1):NM)=KD2;

K2=zeros(NM,NM); % Matriz con las rigideces de los elementos que acoplan a las dos vigas en N/m
resortes=zeros(Entrepisos,1); % Rigideces laterales de los elementos de acoplamiento entre las vigas en N/m
for i=1:Entrepisos
    resortes(i)=1e+15;
end
K2_11=zeros(N1,N1); % Matriz diagonal con las rigideces laterales de los elementos de acoplamiento para la viga de flexión
for i=1:N1
    K2_11(i,i)=resortes(i);
end
K2_22=zeros(N2,N2); % Matriz diagonal con las rigideces laterales de los elementos de acoplamiento para la viga de corte
for i=1:N2
    K2_22(i,i)=resortes(i);
end
K2_21=zeros(N2,N1); % Submatriz de la fila 2 y columna 1 de la matriz K2
for i=1:N2
    K2_21(i,i)=resortes(i);
end
K2_12=K2_21'; % Submatriz de la fila 1 y columna 2 de la matriz K2
K2(1:N1,1:N1)=K2_11;
K2(1:N1,(N1+1):NM)=-K2_12;
K2((N1+1):NM,1:N1)=-K2_21;
K2((N1+1):NM,(N1+1):NM)=K2_22;

KD3=K1+K2; % Matriz de rigideces laterales del sistema acoplado en N/m 


% 13.- PERIODOS Y MODOS DE VIBRAR DEL EDIFICIO CON BASE FIJA

[VC3,lam]=eig(KD3,MD3);
[w3,k]=sort(sqrt(diag(lam)));
VC3=VC3(:,k); % Modos de vibrar del sistema acoplada con base fija
T3=(2*pi)./(w3); % Periodos de vibrar (s) del sistema acoplada con base fija
f3=1./T3; % Frecuencias cíclicas (Hz) del sistema acoplada con base fija

Kg3=diag(VC3'*KD3*VC3); % Rigideces generalizadas del sistema acoplado con base fija
Mg3=diag(VC3'*MD3*VC3); % Masas generalizadas del sistema acoplado con base fija
for i=1:NM
    VC3(:,i)=VC3(:,i)./(Mg3(i)^(1/2)); % Modos de vibrar ortonormales del sistema acoplado con base fija
end
Kg3=diag(VC3'*KD3*VC3); % Rigideces generalizadas del sistema acoplado con base fija
Mg3=diag(VC3'*MD3*VC3); % Masas generalizadas del sistema acoplado con base fija

Modos1_1=zeros(N1+1,NM); % Modos de vibrar de la viga de flexión del sistema acoplado con base fija
Modos1_1(2:(N1+1),1:NM)=VC3(1:N1,:);
Modos1_2=zeros(N2+1,NM); % Modos de vibrar de la viga de corte del sistema acoplado con base fija
Modos1_2(2:(N2+1),1:NM)=VC3((N1+1):NM,:);


% 14.- MATRIZ DE AMORTIGUAMIENTO LATERAL DEL EDIFICIO CON BASE FIJA

amort1=0.01; % Fracción de amortiguamiento crítico estructural del primer modo de vibrar
Nmodo1=1;
amort2=0.01; % Fracción de amortiguamiento crítico estructural del segundo modo de vibrar
Nmodo2=2;

A=(1/2).*[1/w1(Nmodo1),w1(Nmodo1);1/w1(Nmodo2),w1(Nmodo2)];
B=[amort1;amort2];
coeficientesdeamortiguacion=(inv(A))*B;
amortiguamiento_1=zeros(N1,1); % fracción de amortiguamiento crítico para cada modo de vibrar de la viga de flexión desacoplada
for i=1:N1
    amortiguamiento_1(i)=((coeficientesdeamortiguacion(1)/2)*(1/w1(i)))+((coeficientesdeamortiguacion(2)/2)*w1(i));
end
CD1=coeficientesdeamortiguacion(1)*MD1+coeficientesdeamortiguacion(2)*KD1; % Matriz de amortiguamiento crítico tipo Rayleigh para la viga de flexión desacoplada en kg/s

A=(1/2).*[1/w2(Nmodo1),w2(Nmodo1);1/w2(Nmodo2),w2(Nmodo2)];
B=[amort1;amort2];
coeficientesdeamortiguacion=(inv(A))*B;
amortiguamiento_2=zeros(N2,1); % fracción de amortiguamiento crítico para cada modo de vibrar de la viga de flexión desacoplada
for i=1:N2
    amortiguamiento_2(i)=((coeficientesdeamortiguacion(1)/2)*(1/w2(i)))+((coeficientesdeamortiguacion(2)/2)*w2(i));
end
CD2=coeficientesdeamortiguacion(1)*MD2+coeficientesdeamortiguacion(2)*KD2; % Matriz de amortiguamiento crítico tipo Rayleigh para la viga de flexión desacoplada en kg/s

C1=zeros(NM,NM); % Matriz que contiene las matrices de amortiguamiento laterales de ambas vigas en kg/s
C1(1:N1,1:N1)=CD1;
C1((N1+1):NM,(N1+1):NM)=CD2;

C2=zeros(NM,NM); % Matriz con los coeficientes de amortiguamiento de los elementos que acoplan a las dos vigas en kg/s
coef=zeros(Entrepisos,1); % Coeficientes de amortiguamiento laterales de los elementos de acoplamiento entre ambas vigas en kg/s
C2_11=zeros(N1,N1); % Matriz diagonal con los coeficientes de amortiguamiento laterales de los elementos de acoplamiento para la viga de flexión
for i=1:N1
    C2_11(i,i)=coef(i);
end
C2_22=zeros(N2,N2); % Matriz diagonal con los coeficientes de amortiguamiento laterales de los elementos de acoplamiento para la viga de corte
for i=1:N2
    C2_22(i,i)=coef(i);
end
C2_21=zeros(N2,N1); % Submatriz de la fila 2 y columna 1 de la matriz C2
for i=1:N2
    C2_21(i,i)=coef(i);
end
C2_12=C2_21'; % Submatriz de la fila 1 y columna 2 de la matriz C2
C2(1:N1,1:N1)=C2_11;
C2(1:N1,(N1+1):NM)=-C2_12;
C2((N1+1):NM,1:N1)=-C2_21;
C2((N1+1):NM,(N1+1):NM)=C2_22;

CD3=C1+C2; % Matriz de amortiguamiento lateral del sistema acoplado en kg/s 


% 15.- MATRIZ DE MASAS LATERALES DEL EDIFICIO CON BASE FLEXIBLE

Entrepiso=zeros(Entrepisos,1);
for i=1:Entrepisos
    Entrepiso(i)=i;
end
Masa=(diag(MD1))+(diag(MD2)); % Masas concentradas en cada nodo de las vigas

Im=zeros(Entrepisos,1); % Momento de inercia de masa de cada entrepiso del edificio en kg*m^2
Im1=Im./2;
Im2=Im./2;

m0=1.84e+06; % Masa de la cimentación del edificio (kg)
m01=m0/2;
m02=m0/2;
I0=1.41e+08; % Momento de inercia de masa de la cimentación del edificio (kg*m^2)
I01=I0/2;
I02=I0/2;

ms1=zeros(2,2);
ms1_11=zeros(N1,1);
ms1_12=zeros(N1,1);
for i=1:N1
    ms1_11(i)=Im1(i)+(MD1(i,i)*(z(i)^2));
    ms1_12(i)=MD1(i,i)*z(i);
end
ms1(1,1)=I01+(sum(ms1_11));
ms1(1,2)=sum(ms1_12);
ms1(2,1)=sum(ms1_12);
ms1(2,2)=m01+(sum(diag(MD1)));

ms2=zeros(2,2);
ms2_11=zeros(N2,1);
ms2_12=zeros(N2,1);
for i=1:N2
    ms2_11(i)=Im2(i)+(MD2(i,i)*(z(i)^2));
    ms2_12(i)=MD2(i,i)*z(i);
end
ms2(1,1)=I02+(sum(ms2_11));
ms2(1,2)=sum(ms2_12);
ms2(2,1)=sum(ms2_12);
ms2(2,2)=m02+(sum(diag(MD2)));

mse1=zeros(2,N1);
for i=1:N1
    mse1(1,i)=z(i)*MD1(i,i);
    mse1(2,i)=MD1(i,i);
end
mes1=mse1';

mse2=zeros(2,N2);
for i=1:N2
    mse2(1,i)=z(i)*MD2(i,i);
    mse2(2,i)=MD2(i,i);
end
mes2=mse2';

NM=N1+N2; % Número total de nodos entre ambas vigas
MD4=zeros(NM+4,NM+4); % Matriz de masas del sistema acoplado con base flexible
MD4(1:2,1:2)=ms1;
MD4(1:2,3:(N1+2))=mse1;
MD4(3:(N1+2),1:2)=mes1;
MD4(3:(N1+2),3:(N1+2))=MD1;
MD4((N1+3):(N1+4),(N1+3):(N1+4))=ms2;
MD4((N1+3):(N1+4),(N1+5):(NM+4))=mse2;
MD4((N1+5):(NM+4),(N1+3):(N1+4))=mes2;
MD4((N1+5):(NM+4),(N1+5):(NM+4))=MD2;


% 16.- MATRIZ DE RIGIDEZ LATERAL DEL EDIFICIO CON BASE FLEXIBLE

kt=1.6e+12; % Rigidez del resorte traslacional de la cimentación del edificio (N/m)
kt1=kt/2;
kt2=kt/2;

kr=3.84e+14; % Rigidez del resorte rotacional de la cimentación del edificio (N*m)
kr1=kr/2;
kr2=kr/2;

ct=5.95e+09; % Coeficiente de amortiguamiento traslacional de la cimentación del edificio (N*s/m)
ct1=ct/2; 
ct2=ct/2; 

cr=3.72e+11; % Coeficiente de amortiguamiento rotacional de la cimentación del edificio (N*s*m)
cr1=cr/2; 
cr2=cr/2; 

ks1=zeros(2,2);
ks1(1,1)=kr1;
ks1(2,2)=kt1;

ks2=zeros(2,2);
ks2(1,1)=kr2;
ks2(2,2)=kt2;

K1=zeros(NM+4,NM+4); % Matriz que contiene las matrices de rigideces de ambas vigas con las rigideces del suelo
K1(1:2,1:2)=ks1;
K1(3:(N1+2),3:(N1+2))=KD1;
K1((N1+3):(N1+4),(N1+3):(N1+4))=ks2;
K1((N1+5):(NM+4),(N1+5):(NM+4))=KD2;

K2=zeros(NM+4,NM+4); 
K2(3:(N1+2),3:(N1+2))=K2_11;
K2(3:(N1+2),(N1+5):(NM+4))=-K2_12;
K2((N1+5):(NM+4),3:(N1+2))=-K2_21;
K2((N1+5):(NM+4),(N1+5):(NM+4))=K2_22;

KD4=K1+K2; % Matriz de rigideces sistema acoplado con base flexible


% 17.- PERIODOS Y MODOS DE VIBRAR DEL EDIFICIO CON BASE FLEXIBLE

[VC4,lam]=eig(KD4,MD4);
[w4,k]=sort(sqrt(diag(lam)));
VC4=VC4(:,k); % Modos de vibrar del sistema acoplado con base fija
T4=(2*pi)./(w4); % Periodos de vibrar del sistema acoplado con base fija en segundos
f4=1./T4; % Frecuencias cíclicas del sistema acoplado con base fija en Hz

Kg4=diag(VC4'*KD4*VC4); % Rigideces generalizadas del sistema acoplado con base flexible
Mg4=diag(VC4'*MD4*VC4); % Masas generalizadas del sistema acoplado con base flexible
for i=1:(NM+4)
    VC4(:,i)=VC4(:,i)./(Mg4(i)^(1/2)); % Modos de vibrar ortonormales del sistema acoplado con base flexible
end
Kg4=diag(VC4'*KD4*VC4); % Rigideces generalizadas del sistema acoplado con base flexible
Mg4=diag(VC4'*MD4*VC4); % Masas generalizadas del sistema acoplado con base flexible

Modos2_1=zeros(N1+1,NM+4); % Modos de vibrar de la viga 1 del sistema acoplado con base flexible
Modos2_1(2:(N1+1),1:(NM+4))=VC4(3:(N1+2),:);
Modos2_2=zeros(N2+1,NM+4); % Modos de vibrar de la viga 2 del sistema acoplado con base flexible
Modos2_2(2:(N2+1),1:(NM+4))=VC4((N1+5):(NM+4),:);
for i=1:(NM+4)
    Modos2_1(1,i)=VC4(2,i);
    Modos2_2(1,i)=VC4(N1+4,i);
end
for i=1:(N1+1)
    if i==1
        Modos2_1(i,:)=Modos2_1(i,:)+Z(i).*VC4(1,:);
    else
        Modos2_1(i,:)=Modos2_1(1,:)+Z(i).*VC4(1,:)+Modos2_1(i,:);
    end
end
for i=1:(N2+1)
    if i==1
        Modos2_2(i,:)=Modos2_2(i,:)+Z(i).*VC4(N1+3,:);
    else
        Modos2_2(i,:)=Modos2_2(1,:)+Z(i).*VC4(N1+3,:)+Modos2_2(i,:);
    end
end

N_modos=length(VC4(1,:));
vv1=ones(length(Z),N_modos);
vv2=ones(length(Z),N_modos);
num1=ones(N_modos,1);
num2=ones(N_modos,1);
den1=ones(N_modos,1);
den2=ones(N_modos,1);
pmme4=ones(N_modos,2); % Porcentaje de masa participante en cada modo de vibrar de ambas vigas
for j=1:N_modos
             for i=1:length(Z)
                 vv1(i,j)=Modos2_1(i,j)*Modos2_1(i,j);
             end
    num1(j)=trapz(Z,Modos2_1(:,j));
    den1(j)=trapz(Z,vv1(:,j));
    pmme4(j,1)=((num1(j)*num1(j))/(den1(j)*Z(length(Z))))*100;
end
for j=1:N_modos
             for i=1:length(Z)
                 vv2(i,j)=Modos2_2(i,j)*Modos2_2(i,j);
             end
    num2(j)=trapz(Z,Modos2_2(:,j));
    den2(j)=trapz(Z,vv2(:,j));
    pmme4(j,2)=((num2(j)*num2(j))/(den2(j)*Z(length(Z))))*100;
end
Modo=zeros(NM+4,1);
for i=1:(NM+4)
    Modo(i)=i;
end
Periodo=T4;
Masa_participativa=pmme4(:,1);


% 18.- MATRIZ DIAGONAL CON LOS COEFICIENTES DE AMORTIGUAMIENTO DE LOS FVDs

a1_cmd=0.15; % Fracción de amortiguamiento crítico aportada por los FVDs

F_a=zeros(Entrepisos,1); % Factores de amplificación de los FVDs de cada entrepiso
Fj=1; 
for i=1:Entrepisos
    F_a(i)=Fj;
end

R=zeros(Entrepisos,Entrepisos); % Matriz de transformación para los FVDs de cada entrepiso
for i=1:Entrepisos
    R(i,i)=F_a(i);
end
for i=1:(Entrepisos-1)
    R(i+1,i)=-(F_a(i+1));
end

cmd=zeros(Entrepisos,1); % Coeficientes de los FVDs de cada entrepiso (N s/m)
ve1=zeros(Entrepisos,1);
ve2=zeros(Entrepisos,1);
for i=1:Entrepisos
    for j=1:Entrepisos
        ve1(j,1)=Masa(j)*(Modos2_1(j+1,1)^2);
        ve2(j,1)=(R(j,j)^2)*((Modos2_1(j+1,1)-Modos2_1(j,1))^2);
    end
    cmd(i,1)=((4*pi*a1_cmd)/Periodo(1))*((sum(ve1))/(sum(ve2)));  
end
Cmd=(R')*(diag(cmd))*R; % Matriz con los coeficientes de los FVDs de cada entrepiso
Cmd=Cmd.*0.5; % Matriz con los coeficientes de los FVDs de cada viga


% 19.- MATRIZ DE AMORTIGUAMIENTO LATERAL DEL EDIFICIO CON BASE FLEXIBLE

cs1=zeros(2,2);
cs1(1,1)=cr1;
cs1(2,2)=ct1;

cs2=zeros(2,2);
cs2(1,1)=cr2;
cs2(2,2)=ct2;

C1=zeros(NM+4,NM+4); 
C1(1:2,1:2)=cs1;
C1(3:(N1+2),3:(N1+2))=CD1;
C1((N1+3):(N1+4),(N1+3):(N1+4))=cs2;
C1((N1+5):(NM+4),(N1+5):(NM+4))=CD2;

C2=zeros(NM+4,NM+4); % Matriz de amortiguamiento de acoplamiento entre ambas vigas
C2(3:(N1+2),3:(N1+2))=Cmd;
C2(3:(N1+2),(N1+5):(NM+4))=-C2_12;
C2((N1+5):(NM+4),3:(N1+2))=-C2_21;
C2((N1+5):(NM+4),(N1+5):(NM+4))=Cmd;

CD4=C1+C2; % Matriz de amortiguamiento lateral del sistema acoplado con base flexible en N*s/m


% 20.- RESPUESTA DINÁMICA DEL EDIFICIO CON BASE FLEXIBLE

Nsim = 4; % Número de simulaciones del viento
n=NM+4; % Número de grados de libertad
M = MD4; % Matriz de masas [kg]
K = KD4; % Matriz de rigidez [N/m]
C = CD4; % Matriz de amortiguamiento [N s/m]
for kk = 1:Nsim
    % =========================================================
    % WIND SIMULATION
    % =========================================================
    Viento(:,:,kk) = Sim_along_wind(44,1.45,45.6); % Simulación de viento TODO: THIS ACCODING THE FILE
    t = Viento(:,1,kk);                            % Tiempo (s)
    deltat = t(2) - t(1);                         
    Fuerzas = Viento(:,2:(Entrepisos+1),kk);      % Fuerzas por entrepiso (N)

    f_1 = (Fuerzas./2)'; % nodos viga de flexión
    f_2 = (Fuerzas./2)'; % nodos viga de corte

    vector1 = zeros(N1, length(t));
    for i = 1:N1
        vector1(i,:) = f_1(i,:) .* z(i);
    end

    vector2 = zeros(N2, length(t));
    for i = 1:N2
        vector2(i,:) = f_2(i,:) .* z(i);
    end

    f = zeros(n, length(t)); % Fuerzas eólicas para el sistema acoplado
    for i = 1:length(t)
        f(1,i)    = sum(vector1(:,i));
        f(2,i)    = sum(f_1(:,i));
        f(N1+3,i) = sum(vector2(:,i));
        f(N1+4,i) = sum(f_2(:,i));
    end
    f(3:(N1+2),:) = f_1;
    f((N1+5):n,:) = f_2;

    % =========================================================
    % STATE-SPACE MODEL
    % =========================================================
    A_sys = [zeros(n) eye(n); -(M\K) -(M\C)];
    B_sys = [zeros(n); M\eye(n)];

    C_out = [eye(n) zeros(n);
             zeros(n) eye(n);
             -(M\K) -(M\C)];

    D_out = [zeros(n,n);
             zeros(n,n);
             M\eye(n)];

    sys = ss(A_sys, B_sys, C_out, D_out);

    % =========================================================
    % SYSTEM RESPONSE
    % =========================================================
    Y = lsim(sys, f', t);

    y_disp = Y(:, 1:n);
    y_vel  = Y(:, n+1:2*n);
    y_acc  = Y(:, 2*n+1:3*n);

    Dr = y_disp(:,1);             % rotación suelo
    Dt = y_disp(:,2);             % traslación suelo
    Drel = y_disp(:,3:(N1+2));    % desplazamientos relativos

    Vr = y_vel(:,1);
    Vt = y_vel(:,2);
    Vrel = y_vel(:,3:(N1+2));

    Ar = y_acc(:,1);
    At = y_acc(:,2);
    Arel = y_acc(:,3:(N1+2));

    DT = zeros(length(t), N1);    % desplazamientos totales
    VT = zeros(length(t), N1);    % velocidades totales
    AT = zeros(length(t), N1);    % aceleraciones totales
    d_r = zeros(length(t), N1);   %#ok<NASGU> % drift relativo
    dtot = zeros(length(t), N1);  % drift total

    for i = 1:N1
        DT(:,i) = Dt + Dr.*z(i) + Drel(:,i);
        VT(:,i) = Vt + Vr.*z(i) + Vrel(:,i);
        AT(:,i) = At + Ar.*z(i) + Arel(:,i);

        if i == 1
            d_r(:,i)  = Drel(:,1) / z(1);
            dtot(:,i) = (DT(:,1) - Dt) / z(1);
        else
            d_r(:,i)  = (Drel(:,i) - Drel(:,i-1)) / (z(i) - z(i-1));
            dtot(:,i) = (DT(:,i)   - DT(:,i-1))   / (z(i) - z(i-1));
        end
    end

    % =========================================================
    % OPTIONAL: STORE ALL SIMULATIONS
    % =========================================================
    Desplazamientos(:,1,kk) = t;
    Desplazamientos(:,2:(N1+1),kk) = DT;

    Velocidades(:,1,kk) = t;
    Velocidades(:,2:(N1+1),kk) = VT;

    Aceleraciones(:,1,kk) = t;
    Aceleraciones(:,2:(N1+1),kk) = AT;

    Drift(:,1,kk) = t;
    Drift(:,2:(N1+1),kk) = dtot;

    % =========================================================
    % CURRENT SIMULATION ONLY: RMS / MAX MATRICES (2 COLUMNS)
    % col 1 = z, col 2 = result of current simulation
    % =========================================================
    D_rms_sim     = [z(:), zeros(N1,1)];
    D_max_sim     = [z(:), zeros(N1,1)];
    V_rms_sim     = [z(:), zeros(N1,1)];
    V_max_sim     = [z(:), zeros(N1,1)];
    A_rms_sim     = [z(:), zeros(N1,1)];
    A_max_sim     = [z(:), zeros(N1,1)];
    Drift_rms_sim = [z(:), zeros(N1,1)];
    Drift_max_sim = [z(:), zeros(N1,1)];
    F_rms_sim     = [z(:), zeros(N1,1)];
    F_max_sim     = [z(:), zeros(N1,1)];

    for i = 1:N1
        D_rms_sim(i,2)     = rms(DT(:,i));
        D_max_sim(i,2)     = max(abs(DT(:,i)));

        V_rms_sim(i,2)     = rms(VT(:,i));
        V_max_sim(i,2)     = max(abs(VT(:,i)));

        A_rms_sim(i,2)     = rms(AT(:,i));
        A_max_sim(i,2)     = max(abs(AT(:,i)));

        Drift_rms_sim(i,2) = rms(dtot(:,i));
        Drift_max_sim(i,2) = max(abs(dtot(:,i)));

        F_rms_sim(i,2)     = rms(Fuerzas(:,i));
        F_max_sim(i,2)     = max(abs(Fuerzas(:,i)));
    end

    % =========================================================
    % CURRENT SIMULATION ONLY: DATA FOR CONCOMITANTS
    % Each matrix is [time, floor1, floor2, ..., floorN]
    % =========================================================
    data_sim.Desplazamientos = [t, DT];
    data_sim.Velocidades     = [t, VT];
    data_sim.Aceleraciones   = [t, AT];
    data_sim.Drift           = [t, dtot];
    data_sim.Viento          = [t, Fuerzas];

    dmax_con  = getConcomitants(data_sim, 'Desplazamientos', D_max_sim, 'D_max');
    vmax_con  = getConcomitants(data_sim, 'Velocidades',     V_max_sim, 'V_max');
    amax_con  = getConcomitants(data_sim, 'Aceleraciones',   A_max_sim, 'A_max');
    drmax_con = getConcomitants(data_sim, 'Drift',           Drift_max_sim, 'Drift_max');
    fmax_con  = getConcomitants(data_sim, 'Viento',          F_max_sim, 'F_max');

    % =========================================================
    % CREATE FOLDERS
    % =========================================================
    no_sim = kk;

    sim_base_folder = fullfile('sim_results', ['sim_no_', num2str(no_sim)]);
    con_folder = fullfile(sim_base_folder, 'max_concomitant_results');
    max_folder = fullfile(sim_base_folder, 'max_results');

    if ~exist(con_folder, 'dir')
        mkdir(con_folder);
    end
    if ~exist(max_folder, 'dir')
        mkdir(max_folder);
    end

    % =========================================================
    % SAVE CONCOMITANT TABLES
    % =========================================================
    writetable(dmax_con,  fullfile(con_folder, 'dmax_con.csv'));
    writetable(vmax_con,  fullfile(con_folder, 'vmax_con.csv'));
    writetable(amax_con,  fullfile(con_folder, 'amax_con.csv'));
    writetable(drmax_con, fullfile(con_folder, 'drmax_con.csv'));
    writetable(fmax_con,  fullfile(con_folder, 'fmax_con.csv'));

    % =========================================================
    % SAVE MAX / RMS MATRICES (ONLY CURRENT SIMULATION)
    % =========================================================
    saveTwoColumnCSV(fullfile(max_folder, 'D_rms.csv'),     D_rms_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'D_max.csv'),     D_max_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'V_rms.csv'),     V_rms_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'V_max.csv'),     V_max_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'A_rms.csv'),     A_rms_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'A_max.csv'),     A_max_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'Drift_rms.csv'), Drift_rms_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'Drift_max.csv'), Drift_max_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'F_rms.csv'),     F_rms_sim);
    saveTwoColumnCSV(fullfile(max_folder, 'F_max.csv'),     F_max_sim);
end

tiempo = toc;
disp(['Tiempo de ejecución: ', num2str(tiempo), ' s'])


function con_table = getConcomitants(data, targetField, targetMax, targetLabel)
% GETCONCOMITANTS
% data.<field>  = [time, response_1, response_2, ..., response_N]
% targetMax     = [measure_point, extreme_value]

    fields = fieldnames(data);
    otherFields = fields(~strcmp(fields, targetField));

    nCases = size(targetMax, 1);
    results = nan(nCases, 1 + numel(otherFields));

    targetMatrix = data.(targetField);

    for i = 1:nCases
        targetVal = targetMax(i, 2);

        % response of story i is in column i+1
        [~, idx] = min(abs(targetMatrix(:, i+1) - targetVal));

        results(i,1) = targetVal;

        for j = 1:numel(otherFields)
            thisMatrix = data.(otherFields{j});
            results(i,j+1) = thisMatrix(idx, i+1);
        end
    end

    varNames = [{targetLabel}, otherFields'];
    con_table = array2table(results, 'VariableNames', varNames);
    con_table = addvars(con_table, targetMax(:,1), 'Before', 1, ...
                        'NewVariableNames', 'measure_point');
end


function saveTwoColumnCSV(filename, M)
% SAVETWOCOLUMNCSV
% Saves a 2-column numeric matrix to csv.
    writematrix(M, filename);
end
COPIAR ESTE PARA LOS DEMAS ARCHIVOS Y CORRER EL CLUSTER