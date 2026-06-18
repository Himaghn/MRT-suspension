%% MRT Rover Suspension - Lambda Linkage Optimisation
% -------------------------------------------------------------------------
% Origin: bottom of right wheel
%   Right upright base : (0,   0)
%   Left  upright base : (-100,0)
%   Right upright pivot D : (0,   40) nominal
%   Left  upright pivot A : (-100,40) nominal
%
% Mechanism:
%   LEFT SIDE - Chebyshev Lambda 4-bar:
%     Ground link : (x2,y2) -> (x3,y3)  length = 2a
%     Crank  L2   : (x2,y2) -> J         length = a
%     Coupler     : J -> B               length = 2.5a  [L1b]
%     Rocker L3a  : (x3,y3) -> B         length = 2.5a
%     Extension   : J -> A               length = a     [L1a, opposite side of J]
%     A = left upright pivot (traces approx straight vertical line)
%     B = common pin
%
%   RIGHT SIDE - Bent rigid link:
%     B -> (x3,y3) : length L3a = 2.5a  [rocker, shared with lambda]
%     (x3,y3) -> D : length L3b, bend angle alpha
%
% Optimisation variables (6):
%   [a, x2, y2, theta_ground, L3b, alpha_deg]
%   x3 = x2 + 2a*cos(theta_ground)
%   y3 = y2 + 2a*sin(theta_ground)
%
% Objective: min max(max|chassis_centre_disp_front|, max|chassis_centre_disp_rear|)
% Chassis centre = midpoint of (x2,y2) and (x3,y3) on chassis
%
% NSTEP=20 for optimisation, NPLOT=200 for final plot
% -------------------------------------------------------------------------

clear; clc; close all;

%% Fixed Parameters
XR  =   0;   % right upright x
XL  = -100;  % left  upright x
UH  =  40;   % nominal upright pivot height
BUMP=  30;   % sine bump amplitude
NSTEP= 20;   % steps for optimisation
NPLOT=200;   % steps for plotting

%% Optimisation Variables
% [a,   x2,   y2,  theta_gnd, L3b, alpha_deg]
x0 = [20,  -65,   55,   -20,      35,   130  ];
lb = [ 5,  -95,   42,   -60,      10,    91  ];
ub = [35,  -10,   70,    60,      70,   169  ];

%% Test initial guess before optimising
fprintf('Testing initial guess...\n');
[p_test, ok_test] = SOLVE(x0, XL, XR, UH, UH, []);
if ok_test
    fprintf('Initial guess FEASIBLE. cc=(%.2f,%.2f)\n', p_test.cc(1), p_test.cc(2));
else
    fprintf('Initial guess INFEASIBLE - trying multiple starts...\n');
    found=false;
    for a_t=[15 20 25 30]
        for x2_t=[-85 -75 -65]
            for y2_t=[55 65 75]
                for tg_t=[-40 -20 0 20 40]
                    for L3b_t=[25 35 45]
                        for al_t=[100 120 140]
                            xt=[a_t x2_t y2_t tg_t L3b_t al_t];
                            [~,ok_t]=SOLVE(xt,XL,XR,UH,UH,[]);
                            if ok_t
                                fprintf('Found feasible: a=%.0f x2=%.0f y2=%.0f tg=%.0f L3b=%.0f al=%.0f\n',...
                                    a_t,x2_t,y2_t,tg_t,L3b_t,al_t);
                                x0=xt; found=true; break;
                            end
                        end
                        if found; break; end
                    end
                    if found; break; end
                end
                if found; break; end
            end
            if found; break; end
        end
        if found; break; end
    end
    if ~found; fprintf('No feasible initial guess found - check bounds/topology\n'); return; end
end

%% Optimise
oo = optimoptions('fmincon','Display','iter','Algorithm','sqp',...
    'MaxIterations',3000,'MaxFunctionEvaluations',60000,...
    'StepTolerance',1e-8,'OptimalityTolerance',1e-8);

[xopt,fval,ef] = fmincon(@(v)OBJ(v,XL,XR,UH,BUMP,NSTEP),x0,...
    [],[],[],[],lb,ub,@(v)CON(v,XL,XR,UH,BUMP,NSTEP),oo);

%% Print Results
fprintf('\nExit:%d  Max pitch angle:%.4f deg\n',ef,fval);
a=xopt(1); x2=xopt(2); y2=xopt(3); tg=deg2rad(xopt(4));
x3=x2+2*a*cos(tg); y3=y2+2*a*sin(tg);
fprintf('  a           = %.3f cm\n', a);
fprintf('  (x2,y2)     = (%.3f, %.3f) cm\n', x2, y2);
fprintf('  (x3,y3)     = (%.3f, %.3f) cm  [derived]\n', x3, y3);
fprintf('  theta_ground= %.3f deg\n', xopt(4));
fprintf('  L3b         = %.3f cm\n', xopt(5));
fprintf('  alpha       = %.3f deg\n', xopt(6));
fprintf('Lambda proportions:\n');
fprintf('  Ground(x2->x3)= %.3f  Crank(L2)= %.3f  Coupler(L1b)= %.3f  Rocker(L3a)= %.3f  Ext(L1a)= %.3f\n',...
    2*a, a, 2.5*a, 2.5*a, a);

%% Plot
zv = BUMP*sin(linspace(0,pi,NPLOT));
[cr,gr,cv] = SIM(xopt,XL,XR,UH,zv,'rear',true);
t = 1:NPLOT;

fig = figure('Position',[80 80 1050 820]);

subplot(3,1,1);
yyaxis left;  plot(t,zv,'b','LineWidth',1.8); ylabel('Wheel input (cm)');
yyaxis right; plot(t,rad2deg(cr),'r','LineWidth',1.8); ylabel('Pitch angle (deg)');
title('Chassis Pitch Angle - Rear Wheel Input (Lambda Side)');
legend('Wheel input','Chassis pitch'); grid on; xlim([1 NPLOT]);

subplot(3,1,2);
yyaxis left;  plot(t,zv,'b','LineWidth',1.8); ylabel('Wheel input (cm)');
yyaxis right; plot(t,cv,'r','LineWidth',1.8); ylabel('\Deltay chassis (cm)');
title('Chassis Vertical Displacement - Rear Wheel Input');
legend('Wheel input','Chassis disp'); grid on; xlim([1 NPLOT]);

subplot(3,1,3);
plot(t,gr,'m','LineWidth',1.8);
yline(0,'k--'); ylabel('Ground clearance (cm)'); xlabel('Step');
title('Ground clearance of linkage');
grid on; xlim([1 NPLOT]);

sgtitle('MRT Suspension - Lambda (Rear Wheel Input Only)','FontSize',13,'FontWeight','bold');
saveas(fig,'suspension_lambda_results.png');
fprintf('Plot saved.\n');

%% ----------------------------------------------------------------
function f=OBJ(v,xl,xr,uh,bump,n)
    zv=bump*sin(linspace(0,pi,n));
    [cr,~]=SIM(v,xl,xr,uh,zv,'rear',false);
    if any(isnan(cr)); f=1e6; return; end
    f=max(abs(rad2deg(cr)));  % minimise max pitch angle in degrees
end

function [c,ceq]=CON(v,xl,xr,uh,bump,n)
    ceq=[];
    a=v(1); x2=v(2); y2=v(3); tg=deg2rad(v(4));
    x3=x2+2*a*cos(tg); y3=y2+2*a*sin(tg);
    % Chassis height constraints: C2 and C3 must be between 42 and 70cm
    c_height = [y2-70; y3-70; 42-y2; 42-y3];
    % C3 must be within rover footprint x: -100 <= x3 <= 0
    c_x3 = [x3-(-5); -100-x3];
    zv=bump*sin(linspace(0,pi,n));
    [cr,~]=SIM(v,xl,xr,uh,zv,'rear',false);
    if any(isnan(cr))
        c=[c_height; c_x3; 1e4];
    else
        c=[c_height; c_x3; -1];
    end
end

function [cd,gc,cv]=SIM(v,xl,xr,uh,zv,side,interp_nans)
    % interp_nans: true for plotting, false for optimisation
    if nargin<7; interp_nans=false; end
    n=numel(zv); cd=nan(1,n); gc=nan(1,n); cv=nan(1,n);
    [p0,ok]=SOLVE(v,xl,xr,uh,uh,[]);
    if ~ok; return; end
    cc0=p0.cc;
    u_prev=[];
    for i=1:n
        z=zv(i);
        if strcmp(side,'front'); yl=uh; yr=uh+z;
        else;                    yl=uh+z; yr=uh; end
        [p,ok,u_sol]=SOLVE(v,xl,xr,yl,yr,u_prev);
        if ~ok
            % warm start failed — try multiple crank angle seeds
            a=v(1); x2=v(2); y2=v(3);
            ok_retry=false;
            for th_try=linspace(-pi,pi,12)
                u_try=[x2; y2+30; -0.25; th_try];
                [p,ok_retry,u_sol]=SOLVE(v,xl,xr,yl,yr,u_try);
                if ok_retry; break; end
            end
            if ~ok_retry
                cd(i)=NaN; gc(i)=NaN; u_prev=[]; continue;
            end
        end
        u_prev=u_sol;
        cd(i)=p.phi;           % chassis pitch angle (rad)
        cv(i)=p.cc(2)-cc0(2);  % chassis centre vertical displacement (cm)
        gc(i)=min([p.B(2) p.J(2) p.C2(2) p.C3(2)]);
    end
    % only interpolate NaNs when plotting, not during optimisation
    if interp_nans
        t_vec=1:n;
        nan_idx=isnan(cd);
        if any(nan_idx) && ~all(nan_idx)
            cd(nan_idx)=interp1(t_vec(~nan_idx),cd(~nan_idx),t_vec(nan_idx),'pchip');
            cv(nan_idx)=interp1(t_vec(~nan_idx),cv(~nan_idx),t_vec(nan_idx),'pchip');
            gc(nan_idx)=interp1(t_vec(~nan_idx),gc(~nan_idx),t_vec(nan_idx),'pchip');
        end
    end
end

function [pos,ok,u_out]=SOLVE(v,xl,xr,yl,yr,u_warm)
    % Unpack
    a=v(1); x2=v(2); y2=v(3); tg=deg2rad(v(4)); L3b=v(5); al=deg2rad(v(6));

    % Lambda proportions
    Lc  = a;      % crank L2
    Lcp = 2.5*a;  % coupler L1b (J->B)
    Lr  = 2.5*a;  % rocker L3a  ((x3,y3)->B)
    Le  = a;      % extension L1a (J->A)

    % Derived chassis points
    x3=x2+2*a*cos(tg); y3=y2+2*a*sin(tg);

    % Known upright positions
    Ax=xl; Ay=yl;   % left  upright (rear)
    Dx=xr; Dy=yr;   % right upright (front)

    % Chassis rigid body: vector C2->C3 in body frame
    dvx=x3-x2; dvy=y3-y2;
    dc=sqrt(dvx^2+dvy^2);  % = 2a
    gam=atan2(dvy,dvx);

    % Initial guess
    if nargin>=6 && ~isempty(u_warm)
        u0=u_warm;
    else
        % [xc2, yc2, phi, theta_crank]
        th_c0=atan2(yl-y2, xl-x2);  % crank pointing toward A
        u0=[x2; y2+30; -0.25; th_c0];  % offset y upward, slight negative phi
    end

    fo=optimoptions('fsolve','Display','none','TolFun',1e-9,'TolX',1e-9,...
        'MaxIterations',500,'Algorithm','levenberg-marquardt');
    [us,~,fl]=fsolve(@(u)RES(u,Ax,Ay,Dx,Dy,dc,gam,Lc,Lcp,Lr,Le,L3b,al,x2,y2),...
        u0,fo);
    us=us(:);

    pos=struct('A',[0;0],'B',[0;0],'J',[0;0],'C2',[0;0],'C3',[0;0],'D',[0;0],'cc',[0;0],'phi',0);
    ok=false; u_out=[];
    if fl<=0; return; end

    rv=RES(us,Ax,Ay,Dx,Dy,dc,gam,Lc,Lcp,Lr,Le,L3b,al,x2,y2);
    if norm(rv)>1e-3; return; end

    % Reconstruct
    xc2=us(1); yc2=us(2); phi=us(3); th_c=us(4);

    % Chassis pivots (move with chassis pitch phi about C2)
    C3x=xc2+dc*cos(gam+phi); C3y=yc2+dc*sin(gam+phi);

    % Crank: C2 -> J
    Jx=xc2+Lc*cos(th_c); Jy=yc2+Lc*sin(th_c);

    % B from circle intersect of circle(J,Lcp) and circle(C3,Lr)
    [Bx,By]=CI(Jx,Jy,Lcp,C3x,C3y,Lr);
    if isnan(Bx); return; end

    % Extension: J -> A along J->B direction extended beyond J
    % A, J, B are collinear; A is on opposite side of J from B
    JBx=Jx-Bx; JBy=Jy-By; JBd=sqrt(JBx^2+JBy^2);
    if JBd<1e-10; return; end
    Ax_calc=Jx+Le*JBx/JBd; Ay_calc=Jy+Le*JBy/JBd;

    % Right side: B -> C3 via alpha bend, then C3 -> D
    % B to C3: already have C3
    % C3 -> D: length L3b, angle determined by right upright
    % Verify D_calc matches D
    th_3b=atan2(C3y-By,C3x-Bx);  % angle B->C3
    th_3c=th_3b+pi-al;             % angle after bend alpha
    Dcx=C3x+L3b*cos(th_3c); Dcy=C3y+L3b*sin(th_3c);
    if sqrt((Dcx-Dx)^2+(Dcy-Dy)^2)>0.5; return; end

    pos.A=[Ax_calc;Ay_calc]; pos.B=[Bx;By]; pos.J=[Jx;Jy];
    pos.C2=[xc2;yc2]; pos.C3=[C3x;C3y]; pos.D=[Dcx;Dcy];
    pos.cc=[(xc2+C3x)/2; (yc2+C3y)/2];
    pos.phi=phi;
    u_out=us;
    ok=true;
end

function r=RES(u,Ax,Ay,Dx,Dy,dc,gam,Lc,Lcp,Lr,Le,L3b,al,x2n,y2n)
    xc2=u(1); yc2=u(2); phi=u(3); th_c=u(4);

    % Chassis C3
    C3x=xc2+dc*cos(gam+phi); C3y=yc2+dc*sin(gam+phi);

    % Crank: C2->J
    Jx=xc2+Lc*cos(th_c); Jy=yc2+Lc*sin(th_c);

    % B from circle intersect of circle(J,Lcp) and circle(C3,Lr)
    [Bx,By]=CI(Jx,Jy,Lcp,C3x,C3y,Lr);
    if isnan(Bx); r=[1e6;1e6;1e6;1e6]; return; end

    % Extension: J->A along J->B direction beyond J (A,J,B collinear)
    JBx=Jx-Bx; JBy=Jy-By; JBd=sqrt(JBx^2+JBy^2);
    if JBd<1e-10; r=[1e6;1e6;1e6;1e6]; return; end
    Ax_calc=Jx+Le*JBx/JBd; Ay_calc=Jy+Le*JBy/JBd;

    % Right side: B->C3->D
    th_3b=atan2(C3y-By,C3x-Bx);
    th_3c=th_3b+pi-al;
    Dcx=C3x+L3b*cos(th_3c); Dcy=C3y+L3b*sin(th_3c);

    % 4 residuals:
    % Eq1,2: A_calc must match actual left upright A
    % Eq3,4: D_calc must match actual right upright D
    r=[Ax_calc-Ax; Ay_calc-Ay; Dcx-Dx; Dcy-Dy];
end

function [Px,Py]=CI(c1x,c1y,r1,c2x,c2y,r2)
    dx=c2x-c1x; dy=c2y-c1y;
    d=sqrt(dx^2+dy^2);
    if d>r1+r2||d<abs(r1-r2)||d<1e-10; Px=NaN; Py=NaN; return; end
    a=(r1^2-r2^2+d^2)/(2*d);
    h=sqrt(max(0,r1^2-a^2));
    mx=c1x+a*dx/d; my=c1y+a*dy/d;
    P1x=mx+h*(-dy/d); P1y=my+h*(dx/d);
    P2x=mx-h*(-dy/d); P2y=my-h*(dx/d);
    if P1y>=P2y; Px=P1x; Py=P1y; else; Px=P2x; Py=P2y; end
end