# BK10A6400 Basics of FE Analysis (FEMBasics2026)
# Teacher in charge: Marko Matikainen (MKM)
# Lecture 12: explicit time integration of the equations of motion
#
# Goal: free vibration of a cantilever beam (Euler-Bernoulli elements).
# The tip is first deflected statically by a force F, and at t = 0 the
# force is removed, so the beam starts to vibrate.
#
#   M*u'' + C*u' + K*u = 0,   u(0) = u_static,  u'(0) = 0
#
#          N1     N2     N3          Nn
#          \o------o------o-- ... ---o   <- F removed at t = 0
#          \  (1)    (2)       (nElems)
#
# Choose below:
#   Method   : 1 = explicit Euler
#              2 = Runge-Kutta 4 (RK4)
#              3 = central difference
#   dtFactor : time step as a fraction of 2/omega_max
#              (2/omega_max = stability limit of the central difference)
#
# Reference solution: modal superposition (exact solution of the same
# FE equations, so the difference comes only from the time integration).

import numpy as np
import scipy.linalg as sl
import matplotlib.pyplot as plt

from KlocEB4DOF import klocEB4DOF
from MlocEB4DOF import mlocEB4DOF

# %% Choices
Method   = 2        # 1 = explicit Euler, 2 = RK4, 3 = central difference
dtFactor = 0.9      # dt = dtFactor*2/omega_max
nElems   = 10       # number of beam elements
tEnd     = 0.5      # simulation time [s]
xiDamp   = 0.0      # Rayleigh damping C = beta*K, damping ratio xiDamp at omega_1

MethodNames = {1: "explicit Euler", 2: "RK4", 3: "central difference"}

# %% Data (units m, N, kg, s), steel strip 30 mm x 10 mm
E   = 210e9
rho = 7850
L   = 1.0
b   = 0.03
h   = 0.01
A   = b*h
Iz  = b*h**3/12
F   = -3*E*Iz*0.01/L**3      # tip force giving 10 mm static tip deflection

DofsAtNode = 2               # v, theta
Le = L/nElems
NumberOfNodes   = nElems + 1
NumberOfAllDofs = DofsAtNode*NumberOfNodes

# %% Assembly: element i has nodes i and i+1 -> dofs 2i ... 2i+3 (0-based)
Kglob = np.zeros((NumberOfAllDofs, NumberOfAllDofs))
Mglob = np.zeros((NumberOfAllDofs, NumberOfAllDofs))
Kloc = klocEB4DOF(E, Iz, Le)     # all elements are equal
Mloc = mlocEB4DOF(rho, A, Le)
for ii in range(nElems):
    dofs = np.arange(2*ii, 2*ii + 4)
    Kglob[np.ix_(dofs, dofs)] += Kloc
    Mglob[np.ix_(dofs, dofs)] += Mloc

# %% Boundary conditions: clamped at node 1 (v1 = theta1 = 0)
bc = np.ones(NumberOfAllDofs, dtype=bool)
bc[[0, 1]] = False
K = Kglob[np.ix_(bc, bc)]
M = Mglob[np.ix_(bc, bc)]
n = K.shape[0]
TipDof = n - 2                    # v at the free end (reduced numbering)

# %% Eigenfrequencies: the largest one decides the stable time step
lam, Phi = sl.eigh(K, M)          # mass-normalized: Phi^T M Phi = I
omega = np.sqrt(lam)
omega_max = omega[-1]
beta = 2*xiDamp/omega[0]          # C = beta*K
C = beta*K

print(f"nElems = {nElems}, DOFs = {n}")
print("Lowest eigenfrequencies [rad/s]:", np.round(omega[:3], 2))
print("Euler-Bernoulli exact     [rad/s]:",
      np.round(np.array([1.8751, 4.6941, 7.8548])**2/L**2*np.sqrt(E*Iz/(rho*A)), 2))
print(f"omega_max = {omega_max:.1f} rad/s")
print("Stability limits for undamped systems:")
print("  explicit Euler     : unstable for every dt")
print(f"  RK4                : dt <= 2.83/omega_max = {2.83/omega_max:.3e} s")
print(f"  central difference : dt <= 2/omega_max    = {2/omega_max:.3e} s")

# %% Initial conditions: static deflection under the tip force F
fext = np.zeros(n)
fext[TipDof] = F
u0 = np.linalg.solve(K, fext)
v0 = np.zeros(n)
print(f"Static tip deflection = {1000*u0[TipDof]:.2f} mm")

# %% Time step
dt = dtFactor*2/omega_max
nSteps = int(np.ceil(tEnd/dt))
t = np.arange(nSteps + 1)*dt
print(f"Method: {MethodNames[Method]}, dt = {dt:.3e} s, steps = {nSteps}")

# %% State form y = [u; v],  y' = Amat*y
Minv = np.linalg.inv(M)           # consistent M is full -> invert once
Amat = np.block([[np.zeros((n, n)), np.eye(n)],
                 [-Minv @ K,         -Minv @ C]])

def f(y):
    return Amat @ y

U = np.zeros((n, nSteps + 1))     # displacement history
V = np.zeros((n, nSteps + 1))     # velocity history
U[:, 0] = u0
V[:, 0] = v0

if Method in (1, 2):
    y = np.concatenate([u0, v0])
    for k in range(nSteps):
        if Method == 1:                       # explicit Euler
            y = y + dt*f(y)
        else:                                 # RK4
            k1 = f(y)
            k2 = f(y + dt/2*k1)
            k3 = f(y + dt/2*k2)
            k4 = f(y + dt*k3)
            y = y + dt/6*(k1 + 2*k2 + 2*k3 + k4)
        U[:, k+1] = y[:n]
        V[:, k+1] = y[n:]
        if np.abs(U[:, k+1]).max() > 100*np.abs(u0).max():   # blow-up check
            print(f"UNSTABLE: the solution blew up at t = {t[k+1]:.4f} s (step {k+1})")
            nSteps = k + 1
            break
else:                                         # central difference
    a0 = Minv @ (-C @ v0 - K @ u0)
    uPrev = u0 - dt*v0 + dt**2/2*a0           # fictitious u_{-1}
    Aeff = M/dt**2 + C/(2*dt)
    for k in range(nSteps):
        uNow = U[:, k]
        rhs = -(K - 2*M/dt**2) @ uNow - (M/dt**2 - C/(2*dt)) @ uPrev
        uNext = np.linalg.solve(Aeff, rhs)
        U[:, k+1] = uNext
        V[:, k] = (uNext - uPrev)/(2*dt)
        uPrev = uNow
        if np.abs(U[:, k+1]).max() > 100*np.abs(u0).max():   # blow-up check
            print(f"UNSTABLE: the solution blew up at t = {t[k+1]:.4f} s (step {k+1})")
            nSteps = k + 1
            break
    V[:, nSteps] = (U[:, nSteps] - U[:, nSteps-1])/dt       # last velocity, backward

# keep only the computed steps (shorter if the solution blew up)
t = t[:nSteps+1]
U = U[:, :nSteps+1]
V = V[:, :nSteps+1]

# %% Reference: modal superposition (undamped, v0 = 0)
q0 = Phi.T @ M @ u0                           # modal coordinates at t = 0
Uref = Phi @ (q0[:, None]*np.cos(np.outer(omega, t)))

# %% Energy E = 1/2 v^T M v + 1/2 u^T K u
Energy = 0.5*np.einsum("it,ij,jt->t", V, M, V) + 0.5*np.einsum("it,ij,jt->t", U, K, U)

# %% Post processing
fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ax[0].plot(t, 1000*Uref[TipDof], "k--", lw=1, label="reference (modal)")
ax[0].plot(t, 1000*U[TipDof], lw=1.2, label=MethodNames[Method])
ax[0].set_ylabel("tip deflection [mm]")
ax[0].legend(loc="upper right")
ax[0].set_title(f"{MethodNames[Method]}, $\\Delta t$ = {dtFactor:g}$\\cdot 2/\\omega_{{max}}$, "
                f"{nElems} elements")
ax[0].grid(True)
ax[1].plot(t, Energy/Energy[0])
ax[1].set_ylabel("energy / initial energy")
ax[1].set_xlabel("time [s]")
ax[1].grid(True)
plt.tight_layout()
plt.show()
