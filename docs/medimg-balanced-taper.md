# Opt-in arterial pressure-balanced taper and wall thickness

The MEDIMG native tapered Y fixture rejected the original arterial static-pressure state. See EONMedImage run 49116578506, job 151088115052. Existing arterial reconstruction limits A and discretizes geometry with local derivatives; this does not guarantee a discrete stationary state for tapered geometry.

Set `wellBalancedArtery: true` per reviewed elastic artery. Reconstruct pressure relative to its constant Pext+Pd and axial flow, invert at the actual face law, use A/rho times reconstructed pressure gradient in the Hancock predictor, and use the difference of equilibrium pressure potentials at a common midpoint pressure as the geometry source. This cancels the same pressure potential in the momentum flux at rest. It does not alter the HLL conservative area flux. Legacy arterial default and venous law remain unchanged.

Optional `hLists` has M+1 strictly positive thickness values in metres on uniform `xLists`/`RLists`, requires explicit E and the balanced elastic option, and excludes h0/hR. Cell thickness is the adjacent-face average, face derivatives use adjacent cell slopes. No inferred stiffness or thickness; no arbitrary nonuniform E profile or viscoelastic/transport qualification. Dynamic pressurization and legacy special test cases are rejected in this mode.

New test: tapered Y at 10 kPa, variable thickness on one daughter, 12 reference rest windows then 12 nonzero flow windows, exact port and global volume checks. Requires native CI receipts before qualification. The original validated benchmarks use default legacy mode.
