# MRCI Toolbox Examples

Run the MATLAB commands below from the repository root.

## 1. Phantom current density imaging (MRCDI)

**Dataset:** `datasets/DTMREIT_phantom_001/`

- `MR.mat`: MR magnitude (`MR`, 128 × 128).
- `Bz.mat`: magnetic flux density (`Bz`, 128 × 128 × 2, tesla; horizontal and vertical injections).

**Run:**

```matlab
run('examples/example_projected_phantom.m')
```

**Output:** Reference and projected current density maps (A/m²) for both injections.

This example automatically loads the data, generates the mask and runs the 2D forward and projection solvers. Base MATLAB is sufficient; no COMSOL is required. Conductivity reconstruction is not included yet. See the [MRCDI documentation](../algorithms/CurrentDensity/README.md) for details.

## Analytical tests

```matlab
run('tests/test_forward_solver2D.m')
run('tests/test_projected_current_density2D.m')
```

The original canine example is retained in `examples/legacy/` and requires external forward modeling and legacy data paths.
