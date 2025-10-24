# Basin Hopping Pipeline (ASE + Gaussian)

A minimal example of basin hopping using the **Atomic Simulation Environment (ASE)** with **Gaussian** as the energy calculator.

The script performs:
- Reading an initial structure (`NH3_Init.xyz`)
- Validity checking of atomic distances
- Safe random displacements
- Local optimization with **BFGS**
- Basin hopping over multiple steps
- Logging and trajectory output

## Usage
Run the script from a folder containing `NH3_Init.xyz`:

```bash
python BH_hopping_pipeline.py

