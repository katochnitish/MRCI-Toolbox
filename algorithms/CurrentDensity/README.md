# Magnetic Resonance Current Density Imaging (MRCDI)

MRCDI estimates internal current density from MRI measurements of the current-induced magnetic flux density, $B_z$. This module implements the three projected current density methods of the original MRCI Toolbox [1] and a sparse single-slice Type 1 implementation developed for MRCI Toolbox 2.0.

## Available functions

| MATLAB function | Required inputs | Method |
|---|---|---|
| `mrci_projected_current_density1(J0,Bz,p)` | Reference current density, measured Bz, parameters | Type 1 |
| `mrci_projected_current_density2(J0,Bz0,Bz,p)` | Reference current density, modeled and measured Bz, parameters | Type 2 |
| `mrci_regional_projected_current_density(J0,Bz0,Bz,ROI,p)` | Reference current density, modeled and measured Bz, regional mask, parameters | Regional projection |
| `mrci_projected_current_density1_2D(J0,Bz,Mask,dx,dy)` | Reference current density, measured Bz, mask, pixel spacing | Sparse 2-D Type 1 (new) |

### Inputs and units

| Variable | Definition |
|---|---|
| `J0` | Reference current density in A/m², `[M,N,3]` for legacy functions or `[M,N,3,E]` for the new function |
| `Bz`, `Bz0` | Measured and modeled magnetic flux density in tesla, `[M,N]` per injection or `[M,N,E]` for the new function |
| `Mask`, `ROI` | Binary domain or region of interest, `[M,N]` |
| `p.Mask` | Explicit binary domain for legacy Type 1 and Type 2 functions |
| `p.VoxelSize` | Pixel spacing in metres internally for legacy functions; use mm when calling the applicable parameter helper that converts to SI |
| `dx`, `dy` | Column and row pixel spacing in metres, respectively |

Here $M,N$ denote the image dimensions and $E$ the number of current injections. Component order is $x,y,z$; physical $x$ increases to the right and $y$ increases upwards (opposite to the image row index). Measured and modeled fields must have matching geometry, orientation, injection amplitude and polarity. Supply an explicit mask rather than inferring the domain from nonzero current components.

## Mathematical formulation

The electric potential $u$ in a homogeneous reference conductor satisfies

```math
\nabla\cdot(\sigma_0\nabla u)=0,\qquad
\mathbf J_0=-\sigma_0\nabla u.
```

The reference forward problem must use the experimental current-injection boundary conditions. Define the in-plane rotated gradient as

```math
\nabla_{xy}^{\perp}f=(\partial_y f,-\partial_x f,0)^T,
\qquad \mu_0=4\pi\times10^{-7}\ \mathrm{H/m}.
```

### 1. Projected current density Type 1

The projected current density is calculated from a scalar stream function [1,2,5]:

```math
\mathbf J^P=\mathbf J_0+\nabla_{xy}^{\perp}\psi,
\qquad
\nabla_{xy}^2\psi=\frac{1}{\mu_0}\nabla^2B_z,
\qquad \psi|_{\partial\Omega_t}=0.
```

The original formulation uses the three-dimensional magnetic-field Laplacian on the right-hand side. The legacy implementation approximates it using in-plane derivatives and calls the original Poisson solver.

### 2. Projected current density Type 2

Given a matched reference magnetic field $B_z^0$ obtained from the homogeneous forward model [1,3],

```math
\mathbf J^P=\mathbf J_0+
\frac{1}{\mu_0}\nabla_{xy}^{\perp}(B_z-B_z^0).
```

This method avoids a Poisson solve but requires both modeled fields, $\mathbf J_0$ and $B_z^0$. Its accuracy depends on the reference model and the assumptions of the magnetic-field projection.

### 3. Regional projected current density

For a selected ROI $R$ within a slice, the regional method changes the stream-function boundary condition [1,4]:

```math
\mathbf J^{P,R}=\mathbf J_0^R+\nabla_{xy}^{\perp}\psi_R,
\qquad
\nabla_{xy}^2\psi_R=\frac{1}{\mu_0}\nabla^2B_z,
\qquad
\psi_R|_{\partial R}=\frac{B_z-B_z^0}{\mu_0}.
```

This permits reconstruction in a chosen region, for example when low signal elsewhere limits the quality of full-domain reconstruction. The legacy implementation again uses in-plane derivatives. Interpret results inside the specified ROI.

### 4. Sparse single-slice Type 1 (MRCI 2.0)

Neglecting through-plane Bz derivatives, define $H$ as the harmonic extension of the measured boundary field:

```math
\nabla_{xy}^2 H=0\quad\text{in }\Omega_t,
\qquad H|_{\partial\Omega_t}=B_z.
```

Then

```math
\psi=\frac{B_z-H}{\mu_0},
\qquad \mathbf J^P=\mathbf J_0+\nabla_{xy}^{\perp}\psi.
```

This is equivalent to the two-dimensional Poisson formulation with zero Dirichlet boundary values. The new implementation uses a sparse five-point finite-difference system and reuses its Cholesky factorization for all injections. It avoids explicit second differentiation of Bz, supports rectangular images and unequal in-plane spacing, and uses mask-aware derivatives without the Image Processing Toolbox.

**Revision:** Nitish Katoch, PhD, 2026-12-22. Original Type 1 implementation: Saurav Z. K. Sajib, PhD, 2017-01-20.

## Quick start

Run the complete phantom current-density example from the repository root:

```matlab
run('examples/example_projected_phantom.m')
```

With reference currents and measurements already loaded in SI units:

```matlab
[Jp,psi,info] = mrci_projected_current_density1_2D( ...
    J0,Bz_T,Mask,dx,dy);

J = Jp(:,:,1:2,:); % In-plane components for subsequent MREIT
```

The new function returns `Jp[M,N,3,E]` in A/m², `psi[M,N,E]` in A/m, and diagnostics in `info`. The reference current solver is in [utilities/Numerical](../../utilities/Numerical/). See the [examples README](../../examples/README.md) for dataset requirements, execution and analytical tests.

## Scope and limitations

A single measured Bz component cannot in general recover the full three-dimensional current density. The new implementation is a single-slice approximation, retains the reference z-component, and does not include denoising. Boundary segmentation, electrode geometry, noise and omitted through-plane derivatives affect quantitative accuracy. Legacy functions remain available for reproducibility and use their original numerical utilities. The new phantom workflow requires base MATLAB only; the older Poisson-based functions may require the Image Processing Toolbox. This is research software.

## References

1. Sajib SZK, Katoch N, Kim HJ, Kwon OI, Woo EJ. [Software Toolbox for Low-Frequency Conductivity and Current Density Imaging Using MRI](https://doi.org/10.1109/TBME.2017.2732502). *IEEE Trans Biomed Eng*. 2017;64:2505–2514. Section III, Eqs. (5)–(10).
2. Park C, et al. Analysis of recoverable current from one component of magnetic flux density in MREIT. *Phys Med Biol*. 2007;52:3001–3013.
3. Jeong WC, et al. Focused current density imaging using internal electrode in magnetic resonance electrical impedance tomography (MREIT). *IEEE Trans Biomed Eng*. 2014;61:1938–1946.
4. Sajib SZK, et al. Regional absolute conductivity reconstruction using projected current density in MREIT. *Phys Med Biol*. 2012;57:5841–5859.
5. Kwon OI, Jeong WC, Sajib SZK, Kim HJ, Woo EJ. [Anisotropic conductivity tensor imaging in MREIT using directional diffusion rate of water molecules](https://doi.org/10.1088/0031-9155/59/12/2955). *Phys Med Biol*. 2014;59:2955–2974.

Original MATLAB implementation and copyright: Impedance Imaging Research Center (IIRC), Kyung Hee University.
