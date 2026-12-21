# Magnetic Resonance Conductivity Imaging (MRCI) Toolbox

![Version](https://img.shields.io/badge/version-1.0.0-blue)
![MATLAB](https://img.shields.io/badge/Language-MATLAB-orange)
[![DOI](https://img.shields.io/badge/DOI-10.1109/TBME.2017.2732502-blue)](https://doi.org/10.1109/TBME.2017.2732502)

## Overview

The Magnetic Resonance Conductivity Imaging (MRCI) Toolbox is a scientific software package for reconstructing electrical conductivity and current density distributions using MRI data.

Originally developed at the Impedance Imaging Research Center (IIRC), Kyung Hee University, South Korea, the toolbox provides 11 reconstruction algorithms for isotropic and anisotropic conductivity imaging and projected current density imaging.

## Supported Imaging Techniques

| Technique | Description |
|---|---|
| MRCDI | Magnetic Resonance Current Density Imaging |
| MREIT | Magnetic Resonance Electrical Impedance Tomography |
| DT-MREIT | Diffusion Tensor MREIT |
| CTI | Conductivity Tensor Imaging |
| MREPT | Magnetic Resonance Electrical Properties Tomography |

## Installation

Download or clone the repository, open MATLAB, navigate to the toolbox directory, and execute:

```matlab
setup
```

Reconstruction algorithms are available in `algorithms/`, supporting mathematical functions in `utilities/`, and example scripts in `examples/`.

Some reconstruction workflows require preprocessed MRI data and external forward modeling software, such as COMSOL Multiphysics.

## Experimental Datasets

- Postmortem canine brain (MREIT and MRCDI).
- Anisotropic tissue phantom (DT-MREIT).
- In vivo human brain (CTI and MREPT).

Dataset redistribution is subject to applicable permissions.

## Development Roadmap

- **v1.0:** Original MATLAB reconstruction algorithms.
- **v2.0:** Numerical optimization and improved computational efficiency.
- **v3.0:** Integrated mesh generation and electromagnetic forward modeling.
- **Future:** Python implementation and automated reconstruction workflows.

## Citation

If you use this toolbox in your research, please cite:

S. Z. K. Sajib, N. Katoch, H. J. Kim, O. I. Kwon, and E. J. Woo, "Software Toolbox for Low-Frequency Conductivity and Current Density Imaging Using MRI," IEEE Transactions on Biomedical Engineering, vol. 64, no. 11, pp. 2505–2514, 2017.

**DOI:** [10.1109/TBME.2017.2732502](https://doi.org/10.1109/TBME.2017.2732502)

## Related Resources

- [Original MRCI Toolbox](https://iirc.khu.ac.kr/toolbox.html)
- [CoReHa Software](https://iirc.khu.ac.kr/CoReHa.html)
- [Original Publication](https://ieeexplore.ieee.org/document/7994618)

## License

Original copyright and author attribution are retained.
Software redistribution terms are under review.

This toolbox is intended for scientific research and educational purposes.
