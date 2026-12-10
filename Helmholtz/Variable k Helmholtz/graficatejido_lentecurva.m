function graficatejido_lentecurva(r,a,rl,zmin,m,n)
r2=norm([0.03 0.12]);
alphap=0.2;
alphag=0.15;
alpham=0.3;
cp=3400;
cg=3300;
cm=3700;
km=0.35;
kp=0.2;
kg=0.2;
alphap=24; %skin
alpham=12.7; %muscle

figure_visibility = get(0, 'DefaultFigureVisible');

XF=linspace(-r,r,m);
YF=linspace(zmin,r,n);

for i=1:n
  if YF(i)<= y1
      C(i,1:m)=cp;
      A(i,1:m)=alphap;
  elseif YF(i)>y1 && YF(i)<= y2
      C(i,1:m)=cg;
      A(i,1:m)=alphag;
  else   
     C(i,1:m)=cm;  
     A(i,1:m)=alpham;
  end
 end
 
 MFX=zeros(n,m);
 MFY=zeros(n,m);
 
for ii=1:n
    for jj=1:m
        MFX(ii,jj)=XF(jj);
        MFY(ii,jj)=YF(ii);
        K(ii,jj)=kp;
        COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=0.58; COLOR(ii,jj,3)=0.56;
        if MFY(ii,jj)< z1
            K(ii,jj)=kp;
            COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=0.58; COLOR(ii,jj,3)=0.56;
           elseif MFY(ii,jj)>= z1 && MFY(ii,jj)< z2
            K(ii,jj)=kg;
            COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=0.78; COLOR(ii,jj,3)=0.56;
           else
            K(ii,jj)=km;
            COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=0.22; COLOR(ii,jj,3)=0.22; 
           end  
           if MFX(ii,jj)^2+MFY(ii,jj)^2 > r^2
            COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=1; COLOR(ii,jj,3)=1; 
           end
           if MFY(ii,jj) < 0 && MFX(ii,jj)^2+(MFY(ii,jj)-(zmin + rl))^2 > rl^2
               COLOR(ii,jj,1)=1; COLOR(ii,jj,2)=1; COLOR(ii,jj,3)=1; 
           end
       end
    end
end
fig23 = figure(23, 'Visible', figure_visibility); clf(fig23); hold on 
%mesh(MFX,MFY,C,COLOR)
surf(MFX,MFY,C,COLOR,'Facecolor','interp','EdgeColor','none','FaceAlpha',0.5);
ax=gca;
ax.FontSize=16;
xlabel('x')
ylabel('z')
ax.XLim = [0 r];
ax.YLim = [zmin r];

fig25 = figure(25, 'Visible', figure_visibility); clf(fig25); grid on, hold on 
surf(MFX,MFY,abs(K),COLOR,'Facecolor','interp','EdgeColor','none','FaceAlpha',0.5);
ax=gca;
ax.FontSize=16;
xlabel('x')
ylabel('z')
ax.XLim = [0 r];
ax.YLim = [zmin r];
