# Lattice Architecture Comparison Matrix (Phase 1 Seed -> Phase 2 Deep Literature Review)

> **Note:** This matrix tracks the 15 candidate structural families from Project Scope §6. Verified peer-reviewed DOIs and experimental scaling coefficients will be populated during Phase 2 systematic literature review before any architecture is shortlisted or claimed superior.

| # | Architecture Family | Mechanics Mode | Candidate Prototype Fit | Key Engineering Trade-offs (To Quantify in Phase 2) |
| :--- | :--- | :--- | :--- | :--- |
| 1 | Octet-truss (Baseline) | Stretch-dominated | Prototype 1 & 2 | High specific modulus ($E/\rho \propto \bar{\rho}$), self-supporting 45° struts in FDM; sharp nodal stress concentrations & post-yield softening |
| 2 | Body-centred cubic (BCC) | Bending-dominated | Prototype 2 (cushioning) | Lower peak stiffness, flat plateau stress, high energy absorption without sudden catastrophic collapse |
| 3 | Reinforced BCC (BCCZ) | Mixed (vertical struts + BCC) | Prototype 1 & 2 | Vertical struts boost axial stiffness/load capacity while BCC diagonals stabilize buckling & absorb impact |
| 4 | Face-centred cubic (FCC / FCCZ) | Stretch / Mixed | Prototype 1 | High Z-axis compressive stiffness when aligned; anisotropic off-axis behavior |
| 5 | Kelvin cell (Tetrakaidecahedron) | Bending-dominated | Prototype 2 | Isotropic energy absorption; lower specific compression load than stretch-dominated frames |
| 6 | Diamond lattice | Bending / Mixed | Prototype 2 | Smooth self-supporting angles (~35.3° from horizontal -> check printability); good multi-axis isotropy |
| 7 | Kagome lattice | Stretch-dominated | Prototype 1 | High buckling resistance and structural efficiency in thin walls/shells |
| 8 | Gyroid TPMS | Smooth shell / mixed | Prototype 1 & 2 | Eliminates sharp strut-junction stress risers! Self-supporting printability; thin-wall buckling & slicer path fidelity need care |
| 9 | Schwarz Primitive TPMS | Shell-like | Prototype 1 | Very high uniaxial stiffness along principal axes; requires care on internal horizontal bridging regions |
| 10 | Schwarz Diamond TPMS | Smooth shell | Prototype 1 & 2 | High stiffness and isotropic energy absorption; complex overhangs/print time at small cell sizes |
| 11 | Re-entrant auxetic | Negative Poisson's ratio | Prototype 2 | Densifies under impact (indentation resistance), ideal for radial impact shell / inner egg cradle |
| 12 | Hierarchical lattices | Multi-scale strut/shell | Prototype 1 & 2 | Delays local Euler buckling by replacing solid struts with hollow/micro-truss members; nozzle min-feature limit |
| 13 | Functionally graded (FGL) | Tailored density gradient | Prototype 1 & 2 | Concentrates mass around load path/cavity rim in Cube and creates progressive outer-to-inner crush zones in Egg Cage |
| 14 | Hybrid truss-shell | Coupled frame + skin/TPMS | Prototype 1 & 2 | Combines high stretch stiffness with continuous shell stabilization and distributed contact |
| 15 | Geodesic / radial cage | Membrane + radial struts | Prototype 2 (adaptable to Cube) | Ideal omnidirectional impact force distribution around spherical/ellipsoidal egg cavity |
