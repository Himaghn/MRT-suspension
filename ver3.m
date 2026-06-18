clear; clc; close all;

%% Parameters
XL=-50; XR=50; UH=40; BUMP=30; NSTEP=20; NPLOT=200;

%% Initial guess and bounds
% [L1  L2  L3a L3b L3c  al   be   x2n  y2n  x3n  y3n]
x0=[ 45  35   20  25   35  120  150   -5   60   10   45];
lb=[ 10  10    5   5   10   91   91  -40   42  -20   42];
ub=[ 80  70   50  50   70  169  169   10   85   40   85];

%% Optimise
oo=optimoptions('fmincon','Display','iter','Algorithm','sqp',...
    'MaxIterations',3000,'MaxFunctionEvaluations',60000,...
    'StepTolerance',1e-8,'OptimalityTolerance',1e-8);

[xopt,fval,ef]=fmincon(@(v)OBJ(v,XL,XR,UH,BUMP,NSTEP),x0,...
    [],[],[],[],lb,ub,@(v)CON(v,XL,XR,UH,BUMP,NSTEP),oo);

fprintf('\nExit:%d  MaxDisp:%.4f cm\n',ef,fval);
nm={'L1','L2','L3a','L3b','L3c','alpha','beta','x2n','y2n','x3n','y3n'};
for i=1:11; fprintf('  %-8s = %.3f\n',nm{i},xopt(i)); end

%% Plot at full resolution
zv=BUMP*sin(linspace(0,pi,NPLOT));
[cf,gf]=SIM(xopt,XL,XR,UH,zv,'front');
[cr,gr]=SIM(xopt,XL,XR,UH,zv,'rear');
t=1:NPLOT;

fig=figure('Position',[80 80 1050 820]);

subplot(3,1,1);
yyaxis left;  plot(t,zv,'b','LineWidth',1.8); ylabel('Wheel input (cm)');
yyaxis right; plot(t,cf,'r','LineWidth',1.8); ylabel('\Deltay chassis centre (cm)');
title('Front wheel input (Link 3 side)');
legend('Wheel input','Chassis disp'); grid on; xlim([1 NPLOT]);

subplot(3,1,2);
yyaxis left;  plot(t,zv,'b','LineWidth',1.8); ylabel('Wheel input (cm)');
yyaxis right; plot(t,cr,'r','LineWidth',1.8); ylabel('\Deltay chassis centre (cm)');
title('Rear wheel input (Link 1 side)');
legend('Wheel input','Chassis disp'); grid on; xlim([1 NPLOT]);

subplot(3,1,3);
plot(t,gf,'g','LineWidth',1.8); hold on;
plot(t,gr,'m','LineWidth',1.8);
yline(0,'k--'); ylabel('Ground clearance (cm)'); xlabel('Step');
title('Ground clearance of linkage');
legend('Front input','Rear input'); grid on; xlim([1 NPLOT]);

sgtitle('MRT Suspension - Optimised (vertical disp)','FontSize',13,'FontWeight','bold');
saveas(fig,'suspension_results.png');
fprintf('Plot saved.\n');

%% ----------------------------------------------------------------
function f=OBJ(v,xl,xr,uh,bump,n)
    zv=bump*sin(linspace(0,pi,n));
    [cf,~]=SIM(v,xl,xr,uh,zv,'front');
    [cr,~]=SIM(v,xl,xr,uh,zv,'rear');
    if any(isnan(cf))||any(isnan(cr)); f=1e6; return; end
    f=max(max(abs(cf)),max(abs(cr)));
end

function [c,ceq]=CON(v,xl,xr,uh,bump,n)
    ceq=[];
    zv=bump*sin(linspace(0,pi,n));
    [cf,~]=SIM(v,xl,xr,uh,zv,'front');
    [cr,~]=SIM(v,xl,xr,uh,zv,'rear');
    if any(isnan(cf))||any(isnan(cr)); c=1e4; else; c=-1; end
end

function [cd,gc]=SIM(v,xl,xr,uh,zv,side)
    n=numel(zv); cd=nan(1,n); gc=nan(1,n);
    [p0,ok]=SOLVE(v,xl,xr,uh,uh,[]);
    if ~ok; return; end
    cc0=p0.cc;
    u_prev=[];
    for i=1:n
        z=zv(i);
        if strcmp(side,'front'); yl=uh; yr=uh+z;
        else;                    yl=uh+z; yr=uh; end
        [p,ok,u_sol]=SOLVE(v,xl,xr,yl,yr,u_prev);
        if ~ok; cd(i)=NaN; gc(i)=NaN; u_prev=[]; continue; end
        u_prev=u_sol;
        cd(i)=p.cc(2)-cc0(2);
        gc(i)=min([p.B(2) p.C2(2) p.C3(2) p.P1(2)]);
    end
end

function [pos,ok,u_out]=SOLVE(v,xl,xr,yl,yr,u_warm)
    L1=v(1); L2=v(2); L3a=v(3); L3b=v(4); L3c=v(5);
    al=deg2rad(v(6)); be=deg2rad(v(7));
    x2n=v(8); y2n=v(9); x3n=v(10); y3n=v(11);

    % chassis rigid body vector C2->C3 in body frame
    dvx=x3n-x2n; dvy=y3n-y2n;
    dc=sqrt(dvx^2+dvy^2);
    gam=atan2(dvy,dvx);

    % known upright pivot positions (scalars)
    Ax=xl; Ay=yl; Dx=xr; Dy=yr;

    % initial guess
    if nargin>=6 && ~isempty(u_warm)
        u0=u_warm;
    else
        [Bx0,By0]=CI(Ax,Ay,L1,x2n,y2n,L2);
        if isnan(Bx0); th0=atan2(Dy-Ay,Dx-Ax);
        else;          th0=atan2(Dy-By0,Dx-Bx0); end
        u0=[x2n; y2n; 0; th0];
    end

    fo=optimoptions('fsolve','Display','none','TolFun',1e-9,'TolX',1e-9,...
        'MaxIterations',500,'Algorithm','levenberg-marquardt');
    [us,~,fl]=fsolve(@(u)RES(u,Ax,Ay,Dx,Dy,dc,gam,L1,L2,L3a,L3b,L3c,al,be),u0,fo);
    us=us(:);

    pos=struct('A',[0;0],'B',[0;0],'C2',[0;0],'C3',[0;0],...
               'P1',[0;0],'D',[0;0],'cc',[0;0],'phi',0);
    ok=false; u_out=[];
    if fl<=0; return; end

    rv=RES(us,Ax,Ay,Dx,Dy,dc,gam,L1,L2,L3a,L3b,L3c,al,be);
    if norm(rv)>1e-3; return; end

    % reconstruct — all scalar arithmetic
    xc2=us(1); yc2=us(2); phi=us(3); th=us(4);
    C3x=xc2+dc*cos(gam+phi); C3y=yc2+dc*sin(gam+phi);
    [Bx,By]=CI(Ax,Ay,L1,xc2,yc2,L2);
    if isnan(Bx); return; end
    P1x=Bx+L3a*cos(th);    P1y=By+L3a*sin(th);
    th3b=th+pi-be;
    C3cx=P1x+L3b*cos(th3b); C3cy=P1y+L3b*sin(th3b);
    th3c=th3b+pi-al;
    Dcx=C3cx+L3c*cos(th3c); Dcy=C3cy+L3c*sin(th3c);
    if sqrt((Dcx-Dx)^2+(Dcy-Dy)^2)>0.5; return; end

    pos.A=[Ax;Ay]; pos.B=[Bx;By]; pos.C2=[xc2;yc2];
    pos.C3=[C3x;C3y]; pos.P1=[P1x;P1y]; pos.D=[Dcx;Dcy];
    pos.cc=[(xc2+C3x)/2; (yc2+C3y)/2];
    pos.phi=phi;
    u_out=us;
    ok=true;
end

function r=RES(u,Ax,Ay,Dx,Dy,dc,gam,L1,L2,L3a,L3b,L3c,al,be)
    xc2=u(1); yc2=u(2); phi=u(3); th=u(4);
    C3x=xc2+dc*cos(gam+phi); C3y=yc2+dc*sin(gam+phi);
    [Bx,By]=CI(Ax,Ay,L1,xc2,yc2,L2);
    if isnan(Bx); r=[1e6;1e6;1e6;1e6]; return; end
    P1x=Bx+L3a*cos(th);    P1y=By+L3a*sin(th);
    th3b=th+pi-be;
    C3cx=P1x+L3b*cos(th3b); C3cy=P1y+L3b*sin(th3b);
    th3c=th3b+pi-al;
    Dcx=C3cx+L3c*cos(th3c); Dcy=C3cy+L3c*sin(th3c);
    r1=C3cx-C3x; r2=C3cy-C3y; r3=Dcx-Dx; r4=Dcy-Dy;
    r=[r1;r2;r3;r4];
end

function [Px,Py]=CI(c1x,c1y,r1,c2x,c2y,r2)
    % circle intersect — returns upper point as scalars
    dx=c2x-c1x; dy=c2y-c1y;
    d=sqrt(dx^2+dy^2);
    if d>r1+r2 || d<abs(r1-r2) || d<1e-10
        Px=NaN; Py=NaN; return;
    end
    a=(r1^2-r2^2+d^2)/(2*d);
    h=sqrt(max(0,r1^2-a^2));
    mx=c1x+a*dx/d; my=c1y+a*dy/d;
    P1x=mx+h*(-dy/d); P1y=my+h*(dx/d);
    P2x=mx-h*(-dy/d); P2y=my-h*(dx/d);
    if P1y>=P2y; Px=P1x; Py=P1y;
    else;        Px=P2x; Py=P2y; end
end
