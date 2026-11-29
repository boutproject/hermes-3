# Finite-volume X–Z potential solves

The ion-energy vorticity recovery and conservative polarisation current use
`bout::ion_energy::Div_a_Grad_perp_XZ`. Both retain physical radial face fluxes.
For the static coefficient `a = average_atomic_mass / Bxy²`, the diagonal
area-integrated fluxes at the upper faces of cell `i` are

```
Fx = (a_i+a_x)/2 * (J_i*g11_i*dz_i+J_x*g11_x*dz_x)
     / (dx_i+dx_x) * dy_i * (f_x-f_i)
Fz = (a_i+a_z)/2 * (J_i*g33_i*dx_i+J_z*g33_z*dx_z)
     / (dz_i+dz_z) * dy_i * (f_z-f_i).
```

At each upper X–Z corner, `q = mean(a) * mean(J*g13)`. The cross
contributions are `q/2 * (f_z-f_i+f_xz-f_x)` towards X and
`q/2 * (f_x-f_i+f_xz-f_z)` towards Z. Each face takes the arithmetic
mean of its two neighbouring corner contributions and multiplies by `dy_i`.
The forward operator is `(Fx_i-Fx_xm+Fz_i-Fz_zm)/(J*dx*dy*dz)_i`.

Only adjacent X guards enter this stencil. Interprocessor guards must be
communicated; physical guards encode the midpoint wall values. Recovery uses
`Phi = phi + psi`, with `phi_guard = 2*phi_wall-phi_interior` and Neumann
pressure-potential guards. A homogeneous Phi correction therefore has
`delta_guard = -delta_interior` in every Z mode. The auxiliary chi solve
uses midpoint Dirichlet DC at the wall rate and, by default, Neumann AC.
