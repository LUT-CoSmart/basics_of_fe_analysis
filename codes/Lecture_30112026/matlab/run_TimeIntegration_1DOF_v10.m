% BK10A6400 Basics of FE Analysis (FEMBasics2026)
% Teacher in charge: Marko Matikainen (MKM)
% Lecture 12: explicit time integration, 1DOF mass-spring system
%
%   m*u'' + k*u = 0,  u(0) = u0,  u'(0) = 0
%   exact: u(t) = u0*cos(omega*t), omega = sqrt(k/m)
%
% The same three methods as in run_TimeIntegration_EB_Cantilever_v10.m:
% explicit Euler, RK4 and central difference. Change dt and see what happens.

clear all;
close all;
clc;

%% Data
m  = 1.0;
k  = (2*pi)^2;          % omega = 2*pi rad/s -> period T = 1 s
u0 = 1.0;
v0 = 0.0;
dt   = 0.02;            % time step [s]   (try 0.05, 0.1, 0.3, 0.5)
tEnd = 5.0;

omega = sqrt(k/m);
nSteps = ceil(tEnd/dt);
t = (0:nSteps)*dt;
fprintf('omega*dt = %.3f  (RK4 stable if <= 2.83, central difference if <= 2)\n', omega*dt);

%% State form y = [u; v],  y' = A*y
A = [0     1;
     -k/m  0];
f = @(y) A*y;

%% Explicit Euler
yE = zeros(2,nSteps+1); yE(:,1) = [u0; v0];
for n = 1:nSteps
    yE(:,n+1) = yE(:,n) + dt*f(yE(:,n));
end

%% RK4
yR = zeros(2,nSteps+1); yR(:,1) = [u0; v0];
for n = 1:nSteps
    y  = yR(:,n);
    k1 = f(y);
    k2 = f(y + dt/2*k1);
    k3 = f(y + dt/2*k2);
    k4 = f(y + dt*k3);
    yR(:,n+1) = y + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end

%% Central difference: u_{n+1} = 2u_n - u_{n-1} + dt^2 * a_n
uC = zeros(1,nSteps+1); uC(1) = u0;
a0 = -k/m*u0;
uPrev = u0 - dt*v0 + dt^2/2*a0;          % fictitious u_{-1}
for n = 1:nSteps
    aN = -k/m*uC(n);
    uC(n+1) = 2*uC(n) - uPrev + dt^2*aN;
    uPrev = uC(n);
end
vC = gradient(uC,dt);                     % velocity for the energy only

%% Exact solution and energies E = 1/2 m v^2 + 1/2 k u^2
uEx = u0*cos(omega*t);
E0 = 0.5*k*u0^2;
EE = (0.5*m*yE(2,:).^2 + 0.5*k*yE(1,:).^2)/E0;
ER = (0.5*m*yR(2,:).^2 + 0.5*k*yR(1,:).^2)/E0;
EC = (0.5*m*vC.^2 + 0.5*k*uC.^2)/E0;

%% Plots
figure(1)
subplot(2,1,1)
plot(t,uEx,'k--','LineWidth',1); hold on
plot(t,yE(1,:),t,yR(1,:),t,uC,'LineWidth',1.2)
ylabel('u [m]'); grid on
legend('exact','explicit Euler','RK4','central difference','Location','northwest')
title(sprintf('1DOF, \\omega\\Deltat = %.3f', omega*dt))
subplot(2,1,2)
plot(t,EE,t,ER,t,EC,'LineWidth',1.2)
ylabel('energy / initial energy'); xlabel('time [s]'); grid on
legend('explicit Euler','RK4','central difference','Location','northwest')
