#!/usr/bin/env python3

from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.gaussian import Gaussian
from ase.optimize import BFGS
from ase.optimize.basin import BasinHopping
from ase.calculators.calculator import CalculationFailed
import numpy as np
from datetime import datetime

# Read molecule
atoms = read("NH3_Init.xyz")

# validity checker
def is_structure_valid(atoms, min_distance=0.8):
    positions = atoms.get_positions()
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            if np.linalg.norm(positions[i] - positions[j]) < min_distance:
                return False
    return True

# random displacement
def safe_random_displacement(atoms, dr=0.2, min_distance=0.8, max_tries=100):
    for _ in range(max_tries):
        candidate = atoms.copy()
        delta = dr * (2.0 * np.random.rand(*atoms.positions.shape) - 1.0)
        candidate.set_positions(atoms.positions + delta)
        if is_structure_valid(candidate, min_distance):
            atoms.set_positions(candidate.get_positions())
            return True
    print(f"Could not find valid displacement after {max_tries} tries.")
    return False

# trajectory
traj = Trajectory("bh_trajectory_all.traj", 'w')

# writing raw unrelaxed geometry
atoms.calc = Gaussian(label="NH3_BH_raw", method="HF", basis="3-21G")
raw_energy = atoms.get_potential_energy()
print(f"Raw geometry energy: {raw_energy:.6f} eV")
traj.write(atoms)

# Local relaxation BFGS and write relaxed structure
atoms.calc = Gaussian(label="NH3_BH_relaxed", method="HF", basis="3-21G")
dyn = BFGS(atoms)
dyn.run(fmax=0.1)
relaxed_energy = atoms.get_potential_energy()
print(f"Relaxed geometry energy: {relaxed_energy:.6f} eV")
traj.write(atoms)

# Basin Hopping
bh = BasinHopping(
    atoms,
    temperature=0.1,
    dr=0.2,
    optimizer=BFGS,
    fmax=0.1
)

# Perform 10 hops writing after each iteration
for step in range(1, 11):
    print(f"--- BH hop {step} ---")
    if not safe_random_displacement(atoms, dr=0.2):
        print(f"Step {step}: invalid displacement, skipping")
    else:
        atoms.calc = Gaussian(label=f"NH3_BH_step{step}", method="HF", basis="3-21G")
        try:
            bh.run(1)
        except CalculationFailed as e:
            print(f"Step {step}: Gaussian failed: {e}")
        except Exception as e:
            print(f"Step {step}: unexpected error: {e}")
    energy = atoms.get_potential_energy()
    print(f"Step {step} energy: {energy:.6f} eV")
    traj.write(atoms)

# Close trajectory
traj.close()
