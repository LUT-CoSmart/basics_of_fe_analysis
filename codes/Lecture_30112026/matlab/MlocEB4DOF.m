function Mloc = MlocEB4DOF(rho,A,L)
%MlocEB4DOF  Consistent mass matrix of the Euler-Bernoulli beam element
%    Mloc = MlocEB4DOF(rho,A,L)
%
%    Element DOFs: v1, theta1, v2, theta2
%    Mloc = rho*A*int_0^L N'*N dx, N = Hermite shape functions
%    (same shape functions as in KlocEB4DOF and Shapef_EB4DOF).

Mloc = rho*A*L/420*[ 156,    22*L,    54,   -13*L;
                     22*L,  4*L^2,  13*L, -3*L^2;
                     54,     13*L,   156,   -22*L;
                    -13*L, -3*L^2, -22*L,  4*L^2];
end
