import numpy as np


def mlocEB4DOF(rho, A, L):
    """
    Consistent mass matrix of the Euler-Bernoulli beam element (4 DOFs).

    Element DOFs: v1, theta1, v2, theta2
    Mloc = rho*A*int_0^L N^T N dx, N = Hermite shape functions.
    """
    return rho*A*L/420*np.array([
        [ 156,    22*L,    54,   -13*L],
        [ 22*L,  4*L**2,  13*L, -3*L**2],
        [ 54,     13*L,   156,   -22*L],
        [-13*L, -3*L**2, -22*L,  4*L**2]
    ])
