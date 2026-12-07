# BK10A6400 Basics of FE Analysis (FEMBasics2026)
# Teacher in charge: Marko Matikainen (MKM)
# Lecture 12: explicit time integration, 1DOF mass-spring system
#
#   m*u'' + k*u = 0,  u(0) = u0,  u'(0) = 0
#   exact: u(t) = u0*cos(omega*t), omega = sqrt(k/m)
#
# The same three methods as in run_TimeIntegration_EB_Cantilever_v10.py:
# explicit Euler, RK4 and central difference. Change dt and see what happens.

import numpy as np
import matplotlib.pyplot as plt

# %% Data
m  = 1.0
k  = (2*np.pi)**2       # omega = 2*pi rad/s -> period T = 1 s
u0 = 1.0
v0 = 0.0
dt   = 0.02             # time step [s]   (try 0.05, 0.1, 0.3, 0.5)
tEnd = 5.0

omega = np.sqrt(k/m)
nSteps = int(np.ceil(tEnd/dt))
t = np.arange(nSteps + 1)*dt
print(f"omega*dt = {omega*dt:.3f}  (RK4 stable if <= 2.83, central difference if <= 2)")

# %% State form y = [u; v],  y' = A*y
A = np.array([[0.0, 1.0],
              [-k/m, 0.0]])

def f(y):
    return A @ y

# %% Explicit Euler
yE = np.zeros((2, nSteps + 1)); yE[:, 0] = [u0, v0]
for n in range(nSteps):
    yE[:, n+1] = yE[:, n] + dt*f(yE[:, n])

# %% RK4
yR = np.zeros((2, nSteps + 1)); yR[:, 0] = [u0, v0]
for n in range(nSteps):
    y = yR[:, n]
    k1 = f(y)
    k2 = f(y + dt/2*k1)
    k3 = f(y + dt/2*k2)
    k4 = f(y + dt*k3)
    yR[:, n+1] = y + dt/6*(k1 + 2*k2 + 2*k3 + k4)

# %% Central difference: u_{n+1} = 2u_n - u_{n-1} + dt^2 * a_n
uC = np.zeros(nSteps + 1); uC[0] = u0
a0 = -k/m*u0
uPrev = u0 - dt*v0 + dt**2/2*a0          # fictitious u_{-1}
for n in range(nSteps):
    aN = -k/m*uC[n]
    uC[n+1] = 2*uC[n] - uPrev + dt**2*aN
    uPrev = uC[n]
vC = np.gradient(uC, dt)                  # velocity for the energy only

# %% Exact solution and energies E = 1/2 m v^2 + 1/2 k u^2
uEx = u0*np.cos(omega*t)
E0 = 0.5*k*u0**2
EE = (0.5*m*yE[1]**2 + 0.5*k*yE[0]**2)/E0
ER = (0.5*m*yR[1]**2 + 0.5*k*yR[0]**2)/E0
EC = (0.5*m*vC**2 + 0.5*k*uC**2)/E0

# %% Plots
fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ax[0].plot(t, uEx, "k--", lw=1, label="exact")
ax[0].plot(t, yE[0], label="explicit Euler")
ax[0].plot(t, yR[0], label="RK4")
ax[0].plot(t, uC, label="central difference")
ax[0].set_ylabel("u [m]"); ax[0].grid(True); ax[0].legend(loc="upper left")
ax[0].set_title(f"1DOF, $\\omega\\Delta t$ = {omega*dt:.3f}")
ax[1].plot(t, EE, label="explicit Euler")
ax[1].plot(t, ER, label="RK4")
ax[1].plot(t, EC, label="central difference")
ax[1].set_ylabel("energy / initial energy"); ax[1].set_xlabel("time [s]")
ax[1].grid(True); ax[1].legend(loc="upper left")
plt.tight_layout()
plt.show()
