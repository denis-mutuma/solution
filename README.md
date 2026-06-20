# Geometric Pharmacophore Alignment

This solution docks each target ligand by combining a small amount of conformer generation, RDKit feature matching, rigid alignment, clash filtering, and scoring.

## Approach

- Generate a compact set of 3D conformers with RDKit.
- Detect ligand pharmacophore features from the molecule.
- Build a simple reference from the target interaction sites.
- Align each conformer to the target using RDKit's alignment utilities.
- Reject poses that clash with excluded volumes.
- Score surviving poses and keep the best one per target.

## Tradeoffs

- The code is intentionally small and easy to follow.
- The search space is limited, so it favors simplicity over exhaustive optimization.
- RDKit handles the heavy lifting, which keeps the implementation concise but means the solution depends on a specific chemistry runtime.

## Outcome

- Produces one best-pose conformer per target.
- Writes the result to `/root/results/docked_poses.sdf`.
- Preserves the input target order.

## Run

```bash
docker build -t docked-poses .
docker run --rm docked-poses
```

