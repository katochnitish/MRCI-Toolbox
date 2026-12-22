# Magnetic Resonance Electrical Impedance Tomography (MREIT)

MREIT reconstructs an equivalent isotropic, low-frequency electrical conductivity distribution from MRI measurements of the current-induced magnetic flux density, $B_z$. This module implements four reconstruction algorithms described by Sajib et al. [1].

## Algorithms and inputs

Each reconstruction function returns a two-dimensional conductivity map, `sigma` (S/m). Multiple slices are reconstructed separately.

| MATLAB function | Required numerical inputs for one slice | Method |
|---|---|---|
| `mrci_harmonic_Bz(gradU,Bz,p)` | `gradU[M,N,2,E]`, `Bz[M,N,E]` | One harmonic Bz update |
| `mrci_noniterative_harmonic_Bz(J,p)` | `J[M,N,2,E]` | Single-step reconstruction from in-plane projected current density |
| `mrci_J_substitution(gradU,J,p)` | `gradU[M,N,3,E]`, `J[M,N,3,E]` | One J-substitution update |
| `mrci_JT_substitution(gradU,Bz0,Bz,p)` | `gradU[M,N,3,E]`, `Bz0[M,N,E]`, `Bz[M,N,E]` | One transversal J-substitution update |

Here, $M,N$ are the image dimensions, $E$ is the number of independent current injection patterns (normally at least two), and `p` holds the reconstruction parameters. In-plane components are ordered $x,y$; three-component arrays use $x,y,z$. The existing two-dimensional spatial operators assume square images and equal in-plane voxel spacing.

| Quantity | Unit / meaning |
|---|---|
| `Bz`, `Bz0` | Measured and modeled current-induced magnetic flux density (T), respectively |
| `gradU` | Electric potential gradient (V/m), not the electric field |
| `J`, `J0` | Reconstructed/projected and modeled reference current density (A/m²) |
| `p.Mask` | Binary reconstruction-domain mask of size `[M,N]` |
| `p.VoxelSize` | Internally in metres; the parameter helper accepts mm and converts once |
| `p.s0` | Prescribed boundary conductivity (S/m) for the harmonic methods |
| `p.Lambda` | Regularization parameter for the harmonic methods |
| `p.PixelSmoothFactor` | Legacy boundary smoothing control; set to 0 for initial validation |
| `p.sigma0` | Conductivity from the preceding iteration (S/m), scalar or `[M,N]`, for transversal J-substitution |

Use an explicit mask, consistent physical units, co-registered arrays, and the same current amplitude, polarity, orientation, and injection ordering in the measured and modeled fields. In the legacy spatial operators, $x$ increases with column index and $y$ decreases with row index. Confirm this convention against the dataset and forward solver.

## 1. Harmonic Bz algorithm

In the conducting domain $\Omega$, the electric potential for injection $e$ satisfies


```math
\frac{\partial\sigma}{\partial x}
\frac{\partial u_e}{\partial y}
-
\frac{\partial\sigma}{\partial y}
\frac{\partial u_e}{\partial x}
=
\frac{1}{\mu_0}\nabla^2 B_{z,e}
```

For the measured magnetic flux density component,

$$
\frac{\partial\sigma}{\partial x}\frac{\partial u_e}{\partial y}
-
\frac{\partial\sigma}{\partial y}\frac{\partial u_e}{\partial x}
=\frac{1}{\mu_0}\nabla^2B_{z,e},
$$

where $\mu_0=4\pi\times10^{-7}\ \mathrm{H/m}$ is the permeability of free space.

At iteration $k$, assemble the matrix $U^k$ with row $[\partial_y u_e^k,-\partial_x u_e^k]$ and vector $b$ with entry $\nabla^2 B_{z,e}/\mu_0$. The conductivity gradient $s^{k+1}=(\partial_x\sigma^{k+1},\partial_y\sigma^{k+1})^T$ is obtained using regularized least squares:

$$
s^{k+1}=((U^k)^TU^k+\alpha I_2)^{-1}(U^k)^Tb.
$$

Integrate this gradient by solving a two-dimensional Poisson problem in the reconstruction slice $\Omega_t$:

$$
\nabla_{xy}^2\sigma^{k+1}=\nabla_{xy}\cdot s^{k+1},
\qquad \sigma^{k+1}|_{\partial\Omega_t}=\sigma_0.
$$

The reference formulation [1,2] uses the full Laplacian of $B_z$. The legacy code uses only in-plane derivatives, omitting $\partial_{zz}B_z$. Its determinant-based regularization also differs from Eq. (14) of [1] for small determinants. Both choices require verification before changing the implementation.

The forward potential is obtained with the electrode current boundary conditions $-\sigma\nabla u_e\cdot\mathbf n=g_e$ on $\partial\Omega$. The reconstruction boundary value $\sigma_0$ is a separate Dirichlet condition for the inverse Poisson problem. A single update requires a supplied potential gradient. Further iterations require recalculating the forward solution using the updated conductivity.

## 2. Non-iterative harmonic Bz algorithm

Using Ohm's law, the conductivity gradient can be recovered from the current density:

$$
\nabla\log\sigma\times\mathbf J_e=\nabla\times\mathbf J_e.
$$

The in-plane system is

$$
J_{y,e}\,\partial_x\log\sigma-J_{x,e}\,\partial_y\log\sigma
=\partial_xJ_{y,e}-\partial_yJ_{x,e}.
$$

Use the same regularized least-squares approach with matrix rows $[J_{y,e},-J_{x,e}]$ and curl data as the right-hand side. If the reconstructed logarithmic gradient is $\ell$, solve

$$
\nabla_{xy}^2 q=\nabla_{xy}\cdot\ell,
\qquad q|_{\partial\Omega_t}=\log(\sigma_0/\sigma_{\rm ref}),
\qquad \sigma=\sigma_{\rm ref}e^q.
$$

The reference $\sigma_{\rm ref}=1\ \mathrm{S/m}$ makes the logarithm dimensionless; the MATLAB implementation operates on numerical conductivity values in S/m. The prescribed boundary conductivity must be positive.

Projected in-plane current densities can substitute for the true currents [1,3]. No additional forward solves are needed once these inputs are available. To calculate them from measured $B_z$, a suitable reference field is still required; see the workflow below.

## 3. J-substitution algorithm

The conductivity update minimizes the local squared residual between projected current density and the current density predicted from the potential gradient:

$$
\sigma^{k+1}=-\frac{\sum_{e=1}^{E}\mathbf J_e^{P,k}\cdot\nabla u_e^k}
{\sum_{e=1}^{E}\|\nabla u_e^k\|^2}.
$$

Both vector fields must describe corresponding injections in the same spatial and physical coordinate system. The denominator must be nonzero. Full iterations require recalculating the forward fields and projected currents [1,4].

## 4. Transversal J-substitution algorithm

The update uses measured and modeled magnetic fields rather than explicitly forming a projected current density image [1,5]. Define

$$
\nabla_{xy}^{\perp}f=(\partial_y f,-\partial_x f,0)^T.
$$

For fields expressed in tesla, the update implemented in the toolbox is

$$
\sigma^{k+1}=\sigma^k-
\frac{\sum_{e=1}^{E}\nabla_{xy}^{\perp}(B_{z,e}-B_{z,e}^k)\cdot\nabla u_e^k}
{\mu_0\sum_{e=1}^{E}\|\nabla u_e^k\|^2}.
$$

The factor $1/\mu_0$ converts the magnetic field gradient to current density units, as required by Ampère's law. A zero magnetic field residual should return the previous conductivity within the mask, provided the forward gradient is valid.

## From measured Bz to conductivity

For the initial reproducible example, we recommend projected current density Type 2 [1,6], followed by non-iterative harmonic Bz:

$$
\mathbf J_e^P=\mathbf J_{0,e}+\frac{1}{\mu_0}\nabla_{xy}^{\perp}
(B_{z,e}-B_{z,e}^0).
$$

This pathway uses measured $B_z$, reference current density $J_0$, and reference magnetic field $B_z^0$. The reference fields must correspond to the same homogeneous model and experimental current patterns. Alternatively, use precomputed in-plane projected current densities. A full forward solver is not included in the original toolbox.

### Dataset and example status

The original `dog_001` dataset [1,7], locally named `MREIT_dog_001`, was acquired at 3 T with a 128 × 128 matrix, 8 slices, a 180 × 180 mm² FOV, 3 mm slice thickness, and two nominal 40 mA current injection patterns. These are published parameters, not verification of the local files. The anisotropic `DTMREIT_phantom_001` dataset is reserved for the DT-MREIT module (or a clearly labeled equivalent-isotropic demonstration).

The suggested release data contract is:

- `Bz[M,N,S,E]`: measured magnetic flux density, T.
- `Mask[M,N,S]`: reconstruction mask; `MR` and a separate display mask are optional.
- `VoxelSize_mm[1,3]`: row, column and through-slice spacing in mm.
- `J0[M,N,S,3,E]` and `Bz0[M,N,S,E]`: matching modeled fields, or `Jp[M,N,S,2,E]` containing precomputed in-plane projected currents.
- `gradU[M,N,S,3,E]`: matching potential gradients for one-step harmonic Bz and J-substitution examples (select the first two components for harmonic Bz).
- Metadata: current amplitude and polarity, array orientation, reference conductivity, model provenance, and preprocessing.

Run `setup` from the repository root before reconstruction. The original `examples/example_dog001.m` illustrates the historical workflow but is not a standalone executable example: its forward-solver calls are commented out, its default non-iterative branch is missing, and its dataset paths are legacy paths.

Once the measured and reference fields are available in the format above, the following illustrates one slice of the intended workflow. All variables must already be loaded, including a justified positive boundary conductivity `sigmaBoundary` and a selected regularization value `lambda`. This example has not been run against the experimental files.

```matlab
% From the repository root, run setup first.
ns = 1;                          % Select a valid slice
[M,N,~,E] = size(Bz);
p = mrci_reconstruction_parameters('noniterative harmonic bz', ...
    'VoxelSize', VoxelSize_mm, 'Mask', double(Mask(:,:,ns) ~= 0), ...
    's0', sigmaBoundary, 'Lambda', lambda, 'PixelSmoothFactor', 0);

Jp = zeros(M,N,2,E);
for e = 1:E
    Jref = reshape(J0(:,:,ns,:,e), M,N,3);
    Jtmp = mrci_projected_current_density2( ...
        Jref, Bz0(:,:,ns,e), Bz(:,:,ns,e), p);
    Jp(:,:,:,e) = Jtmp(:,:,1:2);
end
sigma = mrci_noniterative_harmonic_Bz(Jp,p);
imagesc(sigma); axis image off; colorbar;
title('Equivalent isotropic conductivity (S/m)');
```

The revised dataset loader and example script require verification of the actual data files before publication. Precomputed reference fields would enable single-step demonstrations without COMSOL, but not general multi-iteration reconstruction on arbitrary measured data.

## Limitations

The original code uses slice-wise derivatives, a dense Poisson solver, legacy image morphology, and determinant-based regularization. Input validation, rank-deficiency handling, support for rectangular/anisotropic grids, sparse solvers, and numerical regression tests are planned improvements. Absolute conductivity depends on valid reference/boundary conditions and calibrated measurements. Projected current densities approximate the true three-dimensional current distributions. This software is for research use.

## References

1. S. Z. K. Sajib, N. Katoch, H. J. Kim, O. I. Kwon, and E. J. Woo. [Software Toolbox for Low-Frequency Conductivity and Current Density Imaging Using MRI](https://doi.org/10.1109/TBME.2017.2732502). *IEEE Transactions on Biomedical Engineering*, 64(11), 2505–2514, 2017. Sections III–IV, VII–VIII; Table I.
2. S. H. Oh et al. Conductivity and current density image reconstruction using harmonic Bz algorithm in magnetic resonance electrical impedance tomography. *Physics in Medicine & Biology*, 48, 3101–3116, 2003.
3. J. K. Seo et al. Non-iterative harmonic Bz algorithm in MREIT. *Inverse Problems*, 27, 085003, 2011.
4. O. Kwon et al. Magnetic resonance electrical impedance tomography (MREIT): Simulation study of J-substitution algorithm. *IEEE Transactions on Biomedical Engineering*, 49(2), 160–167, 2002.
5. H. S. Nam et al. Conductivity imaging with low level current injection using transversal J-substitution algorithm in MREIT. *Physics in Medicine & Biology*, 52, 6717–6730, 2007.
6. W. C. Jeong et al. Focused current density imaging using internal electrode in magnetic resonance electrical impedance tomography (MREIT). *IEEE Transactions on Biomedical Engineering*, 61(7), 1938–1946, 2014.
7. H. J. Kim et al. Conductivity imaging of canine brain using a 3T MREIT system: Postmortem experiments. *Physiological Measurement*, 28, 1341–1353, 2007.

Original MATLAB implementation and copyright: Impedance Imaging Research Center (IIRC), Kyung Hee University.
