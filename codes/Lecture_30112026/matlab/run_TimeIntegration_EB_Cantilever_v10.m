% BK10A6400 Basics of FE Analysis (FEMBasics2026)
% Teacher in charge: Marko Matikainen (MKM)
% Lecture 12: explicit time integration of the equations of motion
%
% Goal: free vibration of a cantilever beam (Euler-Bernoulli elements).
% The tip is first deflected statically by a force F, and at t = 0 the
% force is removed, so the beam starts to vibrate.
%
%   M*u'' + C*u' + K*u = 0,   u(0) = u_static,  u'(0) = 0
%
%          N1     N2     N3          Nn
%          \o------o------o-- ... ---o   <- F removed at t = 0
%          \  (1)    (2)       (nElems)
%
% Choose below:
%   Method   : 1 = explicit Euler
%              2 = Runge-Kutta 4 (RK4)
%              3 = central difference
%   dtFactor : time step as a fraction of 2/omega_max
%              (2/omega_max = stability limit of the central difference)
%
% Reference solution: modal superposition (exact solution of the same
% FE equations, so the difference comes only from the time integration).
%
% Needed functions: KlocEB4DOF.m, MlocEB4DOF.m

clear all;
close all;
clc;
format shortG;

%% Choices
Method   = 2;       % 1 = explicit Euler, 2 = RK4, 3 = central difference
dtFactor = 0.9;     % dt = dtFactor*2/omega_max
nElems   = 10;      % number of beam elements
tEnd     = 0.5;     % simulation time [s]
xiDamp   = 0.0;     % Rayleigh damping C = beta*K, damping ratio xiDamp at omega_1

MethodNames = {'explicit Euler','RK4','central difference'};

%% Data (units m, N, kg, s), steel strip 30 mm x 10 mm
E   = 210e9;
rho = 7850;
L   = 1.0;
b   = 0.03;
h   = 0.01;
A   = b*h;
Iz  = b*h^3/12;
F   = -3*E*Iz*0.01/L^3;     % tip force giving 10 mm static tip deflection

DofsAtNode = 2;             % v, theta
Le = L/nElems;
NumberOfNodes   = nElems + 1;
NumberOfAllDofs = DofsAtNode*NumberOfNodes;

%% Assembly: element ii has nodes ii and ii+1 -> dofs 2*ii-1 ... 2*ii+2
Kglob = zeros(NumberOfAllDofs,NumberOfAllDofs);
Mglob = zeros(NumberOfAllDofs,NumberOfAllDofs);
Kloc = KlocEB4DOF(E,Iz,Le);      % all elements are equal
Mloc = MlocEB4DOF(rho,A,Le);
for ii = 1:nElems
    dofs = 2*ii-1:2*ii+2;
    Kglob(dofs,dofs) = Kglob(dofs,dofs) + Kloc;
    Mglob(dofs,dofs) = Mglob(dofs,dofs) + Mloc;
end

%% Boundary conditions: clamped at node 1 (v1 = theta1 = 0)
bc = true(1,NumberOfAllDofs);
bc([1,2]) = false;
K = Kglob(bc,bc);
M = Mglob(bc,bc);
n = size(K,1);
TipDof = n - 1;                  % v at the free end (reduced numbering)

%% Eigenfrequencies: the largest one decides the stable time step
[Phi,D] = eig(K,M);              % for symmetric K, M: Phi'*M*Phi = I
[lambda,idx] = sort(diag(D));
Phi   = Phi(:,idx);
omega = sqrt(lambda);
omega_max = omega(end);
beta = 2*xiDamp/omega(1);        % C = beta*K
C = beta*K;

fprintf('nElems = %d, DOFs = %d\n', nElems, n);
fprintf('Lowest eigenfrequencies [rad/s]: %8.2f %8.2f %8.2f\n', omega(1:3));
fprintf('Euler-Bernoulli exact    [rad/s]: %8.2f %8.2f %8.2f\n', ...
        [1.8751 4.6941 7.8548].^2/L^2*sqrt(E*Iz/(rho*A)));
fprintf('omega_max = %.1f rad/s\n', omega_max);
fprintf('Stability limits for undamped systems:\n');
fprintf('  explicit Euler     : unstable for every dt\n');
fprintf('  RK4                : dt <= 2.83/omega_max = %.3e s\n', 2.83/omega_max);
fprintf('  central difference : dt <= 2/omega_max    = %.3e s\n', 2/omega_max);

%% Initial conditions: static deflection under the tip force F
fext = zeros(n,1);
fext(TipDof) = F;
u0 = K\fext;
v0 = zeros(n,1);
fprintf('Static tip deflection = %.2f mm\n', 1000*u0(TipDof));

%% Time step
dt = dtFactor*2/omega_max;
nSteps = ceil(tEnd/dt);
t = (0:nSteps)*dt;
fprintf('Method: %s, dt = %.3e s, steps = %d\n', MethodNames{Method}, dt, nSteps);

%% State form y = [u; v],  y' = Amat*y
Minv = inv(M);                   % consistent M is full -> invert once
Amat = [zeros(n),   eye(n);
        -Minv*K,   -Minv*C];
f = @(y) Amat*y;

U = zeros(n,nSteps+1);           % displacement history
V = zeros(n,nSteps+1);           % velocity history
U(:,1) = u0;
V(:,1) = v0;

if Method == 1 || Method == 2
    y = [u0; v0];
    for k = 1:nSteps
        if Method == 1                       % explicit Euler
            y = y + dt*f(y);
        else                                 % RK4
            k1 = f(y);
            k2 = f(y + dt/2*k1);
            k3 = f(y + dt/2*k2);
            k4 = f(y + dt*k3);
            y = y + dt/6*(k1 + 2*k2 + 2*k3 + k4);
        end
        U(:,k+1) = y(1:n);
        V(:,k+1) = y(n+1:end);
        if max(abs(U(:,k+1))) > 100*max(abs(u0))   % blow-up check
            fprintf('UNSTABLE: the solution blew up at t = %.4f s (step %d)\n', t(k+1), k);
            nSteps = k;
            break
        end
    end
else                                         % central difference
    a0 = Minv*(-C*v0 - K*u0);
    uPrev = u0 - dt*v0 + dt^2/2*a0;          % fictitious u_{-1}
    Aeff = M/dt^2 + C/(2*dt);
    for k = 1:nSteps
        uNow = U(:,k);
        rhs = -(K - 2*M/dt^2)*uNow - (M/dt^2 - C/(2*dt))*uPrev;
        uNext = Aeff\rhs;
        U(:,k+1) = uNext;
        V(:,k) = (uNext - uPrev)/(2*dt);
        uPrev = uNow;
        if max(abs(U(:,k+1))) > 100*max(abs(u0))   % blow-up check
            fprintf('UNSTABLE: the solution blew up at t = %.4f s (step %d)\n', t(k+1), k);
            nSteps = k;
            break
        end
    end
    V(:,nSteps+1) = (U(:,nSteps+1) - U(:,nSteps))/dt;   % last velocity, backward
end

% keep only the computed steps (shorter if the solution blew up)
t = t(1:nSteps+1);
U = U(:,1:nSteps+1);
V = V(:,1:nSteps+1);

%% Reference: modal superposition (undamped, v0 = 0)
q0 = Phi'*M*u0;                              % modal coordinates at t = 0
Uref = Phi*(q0.*cos(omega*t));

%% Energy E = 1/2 v'*M*v + 1/2 u'*K*u
Energy = 0.5*sum(V.*(M*V),1) + 0.5*sum(U.*(K*U),1);

%% Post processing
figure(1)
subplot(2,1,1)
plot(t,1000*Uref(TipDof,:),'k--','LineWidth',1); hold on
plot(t,1000*U(TipDof,:),'LineWidth',1.2)
ylabel('tip deflection [mm]')
legend('reference (modal)',MethodNames{Method},'Location','northeast')
title(sprintf('%s, \\Deltat = %g \\cdot 2/\\omega_{max}, %d elements', ...
      MethodNames{Method}, dtFactor, nElems))
grid on
subplot(2,1,2)
plot(t,Energy/Energy(1),'LineWidth',1.2)
ylabel('energy / initial energy')
xlabel('time [s]')
grid on
