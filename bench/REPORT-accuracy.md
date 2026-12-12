## Accuracy against analytical solutions

Each benchmark is a mesh-refinement series per element type, run through ccx-rs and ccx 2.24 on identical decks (bench/accuracy.py, bench/benchmarks.py). Rate = observed convergence order of |error| in h from the two finest levels above the print-precision noise floor ("exact" = reproduced to print precision, "-" = one level above it: no rate). Verdict: ok = rate within 0.3 of the expected order and finest error within the limit; waived = a documented element limitation (reasons below); a waiver never covers ccx-rs vs ccx agreement; reported = a benchmark on the coarse meshes of its paper, without a criterion: its ratio to the reference is the result (see "Distorted meshes and locking").

| benchmark | element | quantity | levels | finest DOF | expected rate | observed rate | finest error | limit | verdict |
|---|---|---|---|---|---|---|---|---|---|
| cantilever | C3D8 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.30 | +0.832% | 1% | ok |
| cantilever | C3D8 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.195% | 1% | ok |
| cantilever | C3D8R | root_stress | 2 4 8 16 | 70227 | 1.0 | 0.95 | +6.59% | 1% | waived |
| cantilever | C3D8R | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.242% | 1% | ok |
| cantilever | C3D20 | root_stress | 1 2 4 8 | 37395 | 2.0 | 2.05 | +0.00673% | 1% | ok |
| cantilever | C3D20 | tip_deflection | 1 2 4 8 | 37395 | 3.0 | 3.75 | -5.08e-05% | 1% | ok |
| cantilever | C3D20R | root_stress | 2 4 8 | 37395 | 2.0 | exact | +0.00367% | 1% | ok |
| cantilever | C3D20R | tip_deflection | 2 4 8 | 37395 | 3.0 | 3.01 | -9.77e-06% | 1% | ok |
| cantilever | C3D4 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.68 | +2.09% | 1% | waived |
| cantilever | C3D4 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.32% | 1% | waived |
| cantilever | C3D10 | root_stress | 1 2 4 8 | 70227 | 2.0 | 2.04 | +0.0517% | 1% | ok |
| cantilever | C3D10 | tip_deflection | 1 2 4 8 | 70227 | 3.0 | 3.79 | -0.000174% | 1% | ok |
| cantilever | C3D6 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.68 | +2.05% | 1% | waived |
| cantilever | C3D6 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.33% | 1% | waived |
| cantilever | C3D15 | root_stress | 1 2 4 8 | 46035 | 2.0 | 2.04 | +0.0497% | 1% | ok |
| cantilever | C3D15 | tip_deflection | 1 2 4 8 | 46035 | 3.0 | 3.92 | -0.000174% | 1% | ok |
| cantilever_beam | B31 | tip_deflection | 2 4 8 16 | 486 | - | 0.04 | -0.394% | - | reported |
| cantilever_beam | B31R | tip_deflection | 2 4 8 16 | 486 | - | -0.04 | +709% | - | reported |
| cantilever_beam | B32 | tip_deflection | 1 2 4 8 | 486 | - | -2.28 | +0.0639% | - | reported |
| cantilever_beam | B32R | tip_deflection | 1 2 4 8 | 486 | - | -2.23 | +0.064% | - | reported |
| cantilever_circle | C3D20 | mid_deflection_full | 1 2 4 | 7263 | - | 0.00 | -0.0497% | 1% | ok |
| cantilever_circle | C3D20 | mid_deflection_half | 1 2 4 | 7263 | - | exact | +4.34e-06% | 1% | ok |
| cantilever_circle | C3D20 | mid_deflection_quarter | 1 2 4 | 7263 | - | 0.01 | +0.014% | 1% | ok |
| cantilever_circle | C3D20 | moment_full | 1 2 4 | 7263 | - | 0.96 | -0.163% | 1% | ok |
| cantilever_circle | C3D20 | moment_half | 1 2 4 | 7263 | - | 3.46 | +0.0121% | 1% | ok |
| cantilever_circle | C3D20 | moment_quarter | 1 2 4 | 7263 | - | 0.60 | +0.059% | 1% | ok |
| cantilever_circle | C3D20R | mid_deflection_full | 1 2 4 | 7263 | - | -0.01 | -0.0496% | 1% | ok |
| cantilever_circle | C3D20R | mid_deflection_half | 1 2 4 | 7263 | - | exact | +4.34e-06% | 1% | ok |
| cantilever_circle | C3D20R | mid_deflection_quarter | 1 2 4 | 7263 | - | 0.00 | +0.014% | 1% | ok |
| cantilever_circle | C3D20R | moment_full | 1 2 4 | 7263 | - | -0.00 | -0.196% | 1% | ok |
| cantilever_circle | C3D20R | moment_half | 1 2 4 | 7263 | - | -0.00 | +0.00375% | 1% | ok |
| cantilever_circle | C3D20R | moment_quarter | 1 2 4 | 7263 | - | -0.00 | +0.0569% | 1% | ok |
| cantilever_circle | C3D10 | mid_deflection_full | 2 4 | 12075 | - | -1.08 | -0.3% | 1% | ok |
| cantilever_circle | C3D10 | mid_deflection_half | 2 4 | 12075 | - | 2.52 | +0.000362% | 1% | ok |
| cantilever_circle | C3D10 | mid_deflection_quarter | 2 4 | 12075 | - | 0.03 | +0.0141% | 1% | ok |
| cantilever_circle | C3D10 | moment_full | 2 4 | 12075 | - | -3.04 | -0.424% | 1% | ok |
| cantilever_circle | C3D10 | moment_half | 2 4 | 12075 | - | 3.19 | +0.00907% | 1% | ok |
| cantilever_circle | C3D10 | moment_quarter | 2 4 | 12075 | - | 0.35 | +0.0577% | 1% | ok |
| cantilever_circle | C3D15 | mid_deflection_full | 1 2 4 | 8703 | - | 0.11 | -0.0495% | 1% | ok |
| cantilever_circle | C3D15 | mid_deflection_half | 1 2 4 | 8703 | - | 2.49 | +0.000381% | 1% | ok |
| cantilever_circle | C3D15 | mid_deflection_quarter | 1 2 4 | 8703 | - | 0.03 | +0.014% | 1% | ok |
| cantilever_circle | C3D15 | moment_full | 1 2 4 | 8703 | - | -3.77 | -0.176% | 1% | ok |
| cantilever_circle | C3D15 | moment_half | 1 2 4 | 8703 | - | 2.80 | +0.0073% | 1% | ok |
| cantilever_circle | C3D15 | moment_quarter | 1 2 4 | 8703 | - | 0.20 | +0.0572% | 1% | ok |
| cantilever_sections | C3D8 | cut_bending_moment | 2 4 8 16 | 70227 | 1.0 | 1.97 | -0.199% | 1% | ok |
| cantilever_sections | C3D8 | cut_shear_force | 2 4 8 16 | 70227 | 1.0 | 1.98 | -0.589% | 1% | ok |
| cantilever_sections | C3D8R | cut_bending_moment | 2 4 8 16 | 70227 | 1.0 | 1.92 | -1.24% | 1% | waived |
| cantilever_sections | C3D8R | cut_shear_force | 2 4 8 16 | 70227 | 1.0 | exact | +0% | 1% | ok |
| cantilever_sections | C3D20 | cut_bending_moment | 1 2 4 8 | 37395 | 2.0 | exact | +0.00773% | 1% | ok |
| cantilever_sections | C3D20 | cut_shear_force | 1 2 4 8 | 37395 | 2.0 | 1.98 | +0.784% | 1% | ok |
| cantilever_sections | C3D20R | cut_bending_moment | 2 4 8 | 37395 | 2.0 | exact | -0.00393% | 1% | ok |
| cantilever_sections | C3D20R | cut_shear_force | 2 4 8 | 37395 | 2.0 | exact | -0.004% | 1% | ok |
| cantilever_sections | C3D4 | cut_bending_moment | 2 4 8 16 | 70227 | 1.0 | 1.90 | -2.32% | 1% | waived |
| cantilever_sections | C3D4 | cut_shear_force | 2 4 8 16 | 70227 | 1.0 | 1.93 | -0.192% | 1% | ok |
| cantilever_sections | C3D10 | cut_bending_moment | 1 2 4 8 | 70227 | 2.0 | exact | -0.001% | 1% | ok |
| cantilever_sections | C3D10 | cut_shear_force | 1 2 4 8 | 70227 | 2.0 | 1.82 | +0.461% | 1% | ok |
| cantilever_sections | C3D6 | cut_bending_moment | 2 4 8 16 | 70227 | 1.0 | 1.91 | -2.46% | 1% | waived |
| cantilever_sections | C3D6 | cut_shear_force | 2 4 8 16 | 70227 | 1.0 | 1.94 | -0.193% | 1% | ok |
| cantilever_sections | C3D15 | cut_bending_moment | 1 2 4 8 | 46035 | 2.0 | exact | -0.000967% | 1% | ok |
| cantilever_sections | C3D15 | cut_shear_force | 1 2 4 8 | 46035 | 2.0 | 1.85 | +0.472% | 1% | ok |
| concentric_cylinders | C3D8 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 0.96 | +0.458% | 1% | ok |
| concentric_cylinders | C3D8 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.09 | +227% | 1% | waived |
| concentric_cylinders | C3D8 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 2.54 | -0.00307% | 1% | ok |
| concentric_cylinders | C3D8 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.83 | -0.00186% | 1% | ok |
| concentric_cylinders | C3D8R | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.01 | -0.621% | 1% | ok |
| concentric_cylinders | C3D8R | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.44 | +189% | 1% | waived |
| concentric_cylinders | C3D8R | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 3.07 | -0.00244% | 1% | ok |
| concentric_cylinders | C3D8R | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.83 | -0.00169% | 1% | ok |
| concentric_cylinders | C3D20 | bore_hoop_stress | 4 8 16 | 51042 | - | 1.80 | +0.0302% | 1% | ok |
| concentric_cylinders | C3D20 | contact_pressure | 4 8 16 | 51042 | - | 4.14 | +0.0111% | 1% | ok |
| concentric_cylinders | C3D20 | outer_radial_displacement | 4 8 16 | 51042 | - | 0.03 | -0.00249% | 1% | ok |
| concentric_cylinders | C3D20 | resultant_contact_pressure | 4 8 16 | 51042 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders | C3D20R | bore_hoop_stress | 4 8 16 | 51042 | - | 1.83 | -0.0333% | 1% | ok |
| concentric_cylinders | C3D20R | contact_pressure | 4 8 16 | 51042 | - | 4.16 | +0.0107% | 1% | ok |
| concentric_cylinders | C3D20R | outer_radial_displacement | 4 8 16 | 51042 | - | 0.02 | -0.00249% | 1% | ok |
| concentric_cylinders | C3D20R | resultant_contact_pressure | 4 8 16 | 51042 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders | C3D4 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.04 | -0.254% | 1% | ok |
| concentric_cylinders | C3D4 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.19 | +230% | 1% | waived |
| concentric_cylinders | C3D4 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.00 | -0.00543% | 1% | ok |
| concentric_cylinders | C3D4 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.74 | -0.00303% | 1% | ok |
| concentric_cylinders | C3D10 | bore_hoop_stress | 4 8 16 | 86130 | - | 2.02 | -0.0124% | 1% | ok |
| concentric_cylinders | C3D10 | contact_pressure | 4 8 16 | 86130 | - | 3.73 | +0.00799% | 1% | ok |
| concentric_cylinders | C3D10 | outer_radial_displacement | 4 8 16 | 86130 | - | -0.01 | -0.00249% | 1% | ok |
| concentric_cylinders | C3D10 | resultant_contact_pressure | 4 8 16 | 86130 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders | C3D6 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.03 | -0.258% | 1% | ok |
| concentric_cylinders | C3D6 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.24 | +227% | 1% | waived |
| concentric_cylinders | C3D6 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.05 | -0.00494% | 1% | ok |
| concentric_cylinders | C3D6 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.92 | -0.00255% | 1% | ok |
| concentric_cylinders | C3D15 | bore_hoop_stress | 4 8 16 | 64866 | - | 1.96 | -0.0156% | 1% | ok |
| concentric_cylinders | C3D15 | contact_pressure | 4 8 16 | 64866 | - | 3.37 | +0.0254% | 1% | ok |
| concentric_cylinders | C3D15 | outer_radial_displacement | 4 8 16 | 64866 | - | -0.00 | -0.00249% | 1% | ok |
| concentric_cylinders | C3D15 | resultant_contact_pressure | 4 8 16 | 64866 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 0.96 | +0.458% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.09 | +227% | 1% | waived |
| concentric_cylinders_outer_slave | C3D8 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 2.54 | -0.00307% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.84 | -0.00178% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8R | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.01 | -0.621% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8R | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.44 | +188% | 1% | waived |
| concentric_cylinders_outer_slave | C3D8R | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 3.07 | -0.00244% | 1% | ok |
| concentric_cylinders_outer_slave | C3D8R | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.84 | -0.00166% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20 | bore_hoop_stress | 4 8 16 | 51042 | - | 1.80 | +0.0302% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20 | contact_pressure | 4 8 16 | 51042 | - | 3.80 | -0.0136% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20 | outer_radial_displacement | 4 8 16 | 51042 | - | 0.03 | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20 | resultant_contact_pressure | 4 8 16 | 51042 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20R | bore_hoop_stress | 4 8 16 | 51042 | - | 1.83 | -0.0333% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20R | contact_pressure | 4 8 16 | 51042 | - | 3.80 | -0.0139% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20R | outer_radial_displacement | 4 8 16 | 51042 | - | 0.02 | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D20R | resultant_contact_pressure | 4 8 16 | 51042 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D4 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.04 | -0.254% | 1% | ok |
| concentric_cylinders_outer_slave | C3D4 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.19 | +230% | 1% | waived |
| concentric_cylinders_outer_slave | C3D4 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.00 | -0.00543% | 1% | ok |
| concentric_cylinders_outer_slave | C3D4 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.71 | -0.00298% | 1% | ok |
| concentric_cylinders_outer_slave | C3D10 | bore_hoop_stress | 4 8 16 | 86130 | - | 2.02 | -0.0124% | 1% | ok |
| concentric_cylinders_outer_slave | C3D10 | contact_pressure | 4 8 16 | 86130 | - | 5.45 | +0.00179% | 1% | ok |
| concentric_cylinders_outer_slave | C3D10 | outer_radial_displacement | 4 8 16 | 86130 | - | -0.01 | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D10 | resultant_contact_pressure | 4 8 16 | 86130 | - | exact | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D6 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.03 | -0.258% | 1% | ok |
| concentric_cylinders_outer_slave | C3D6 | contact_pressure | 4 8 16 32 64 | 225420 | - | 1.24 | +227% | 1% | waived |
| concentric_cylinders_outer_slave | C3D6 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.05 | -0.00494% | 1% | ok |
| concentric_cylinders_outer_slave | C3D6 | resultant_contact_pressure | 4 8 16 32 64 | 225420 | - | 2.92 | -0.00246% | 1% | ok |
| concentric_cylinders_outer_slave | C3D15 | bore_hoop_stress | 4 8 16 | 64866 | - | 1.96 | -0.0156% | 1% | ok |
| concentric_cylinders_outer_slave | C3D15 | contact_pressure | 4 8 16 | 64866 | - | 4.34 | -0.00232% | 1% | ok |
| concentric_cylinders_outer_slave | C3D15 | outer_radial_displacement | 4 8 16 | 64866 | - | -0.00 | -0.00249% | 1% | ok |
| concentric_cylinders_outer_slave | C3D15 | resultant_contact_pressure | 4 8 16 | 64866 | - | exact | -0.00249% | 1% | ok |
| cooks_membrane | C3D8 | tip_deflection | 2 4 8 16 32 | 6534 | - | 1.88 | -0.692% | - | reported |
| cooks_membrane | C3D8I | tip_deflection | 2 4 8 16 32 | 6534 | - | 1.88 | -0.094% | - | reported |
| cooks_membrane | C3D8R | tip_deflection | 2 4 8 16 32 | 6534 | - | 3.49 | -0.307% | - | reported |
| cooks_membrane | C3D20 | tip_deflection | 2 4 8 16 32 | 22473 | - | 2.24 | -0.0233% | - | reported |
| cooks_membrane | C3D20R | tip_deflection | 2 4 8 16 32 | 22473 | - | 2.45 | -0.0167% | - | reported |
| cooks_membrane | C3D4 | tip_deflection | 2 4 8 16 32 | 6534 | - | 1.76 | -3.54% | - | reported |
| cooks_membrane | C3D10 | tip_deflection | 2 4 8 16 32 | 38025 | - | 2.04 | -0.0357% | - | reported |
| cooks_membrane | C3D6 | tip_deflection | 2 4 8 16 32 | 6534 | - | 1.75 | -3.47% | - | reported |
| cooks_membrane | C3D15 | tip_deflection | 2 4 8 16 32 | 28617 | - | 1.99 | -0.0369% | - | reported |
| cooks_membrane_plane_stress | CPS4 | tip_deflection | 2 4 8 16 32 | 2178 | - | 1.88 | -0.697% | - | reported |
| cooks_membrane_plane_stress | CPS4R | tip_deflection | 2 4 8 16 32 | 2178 | - | 3.17 | -0.125% | - | reported |
| cooks_membrane_plane_stress | CPS8 | tip_deflection | 2 4 8 16 32 | 6402 | - | 1.94 | -0.0304% | - | reported |
| cooks_membrane_plane_stress | CPS8R | tip_deflection | 2 4 8 16 32 | 6402 | - | 2.04 | -0.024% | - | reported |
| cooks_membrane_plane_stress | CPS3 | tip_deflection | 2 4 8 16 32 | 2178 | - | 1.75 | -3.48% | - | reported |
| cooks_membrane_plane_stress | CPS6 | tip_deflection | 2 4 8 16 32 | 8450 | - | 1.79 | -0.0442% | - | reported |
| coupled_cantilever | C3D8 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.30 | +0.832% | 1% | ok |
| coupled_cantilever | C3D8 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.195% | 1% | ok |
| coupled_cantilever | C3D8R | root_stress | 2 4 8 16 | 70227 | 1.0 | 0.95 | +6.59% | 1% | waived |
| coupled_cantilever | C3D8R | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.242% | 1% | ok |
| coupled_cantilever | C3D20 | root_stress | 1 2 4 8 | 37395 | 2.0 | 2.05 | +0.00673% | 1% | ok |
| coupled_cantilever | C3D20 | tip_deflection | 1 2 4 8 | 37395 | 3.0 | 3.95 | -9.77e-06% | 1% | ok |
| coupled_cantilever | C3D20R | root_stress | 2 4 8 | 37395 | 2.0 | exact | +0.00367% | 1% | ok |
| coupled_cantilever | C3D20R | tip_deflection | 2 4 8 | 37395 | 3.0 | exact | -9.77e-06% | 1% | ok |
| coupled_cantilever | C3D4 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.68 | +2.09% | 1% | waived |
| coupled_cantilever | C3D4 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.32% | 1% | waived |
| coupled_cantilever | C3D10 | root_stress | 1 2 4 8 | 70227 | 2.0 | 2.04 | +0.0517% | 1% | ok |
| coupled_cantilever | C3D10 | tip_deflection | 1 2 4 8 | 70227 | 3.0 | 3.76 | -0.000174% | 1% | ok |
| coupled_cantilever | C3D6 | root_stress | 2 4 8 16 | 70227 | 1.0 | 1.68 | +2.05% | 1% | waived |
| coupled_cantilever | C3D6 | tip_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.33% | 1% | waived |
| coupled_cantilever | C3D15 | root_stress | 1 2 4 8 | 46035 | 2.0 | 2.04 | +0.0497% | 1% | ok |
| coupled_cantilever | C3D15 | tip_deflection | 1 2 4 8 | 46035 | 3.0 | 3.90 | -0.000174% | 1% | ok |
| coupling_end_moment | C3D8 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.211% | 1% | ok |
| coupling_end_moment | C3D8 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.211% | 1% | ok |
| coupling_end_moment | C3D8 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 0.55 | -0.845% | 1% | waived |
| coupling_end_moment | C3D8R | end_deflection | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.238% | 1% | ok |
| coupling_end_moment | C3D8R | end_rotation | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.238% | 1% | ok |
| coupling_end_moment | C3D8R | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 0.95 | +6% | 1% | waived |
| coupling_end_moment | C3D20 | end_deflection | 1 2 4 8 | 37395 | 3.0 | exact | +4e-05% | 1% | ok |
| coupling_end_moment | C3D20 | end_rotation | 1 2 4 8 | 37395 | 3.0 | exact | -0.0001% | 1% | ok |
| coupling_end_moment | C3D20 | fibre_stress | 1 2 4 8 | 37395 | 2.0 | exact | -0.000265% | 1% | ok |
| coupling_end_moment | C3D20R | end_deflection | 2 4 8 | 37395 | 3.0 | exact | +4e-05% | 1% | ok |
| coupling_end_moment | C3D20R | end_rotation | 2 4 8 | 37395 | 3.0 | exact | -0.0001% | 1% | ok |
| coupling_end_moment | C3D20R | fibre_stress | 2 4 8 | 37395 | 2.0 | exact | +0.0035% | 1% | ok |
| coupling_end_moment | C3D4 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.91 | -1.62% | 1% | waived |
| coupling_end_moment | C3D4 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.91 | -1.65% | 1% | waived |
| coupling_end_moment | C3D4 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.78 | +1.58% | 1% | waived |
| coupling_end_moment | C3D10 | end_deflection | 1 2 4 8 | 70227 | 3.0 | exact | +4e-05% | 1% | ok |
| coupling_end_moment | C3D10 | end_rotation | 1 2 4 8 | 70227 | 3.0 | exact | -0.0001% | 1% | ok |
| coupling_end_moment | C3D10 | fibre_stress | 1 2 4 8 | 70227 | 2.0 | exact | +0.000922% | 1% | ok |
| coupling_end_moment | C3D6 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.93 | -1.51% | 1% | waived |
| coupling_end_moment | C3D6 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.93 | -1.51% | 1% | waived |
| coupling_end_moment | C3D6 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.77 | +1.52% | 1% | waived |
| coupling_end_moment | C3D15 | end_deflection | 1 2 4 8 | 46035 | 3.0 | exact | +4e-05% | 1% | ok |
| coupling_end_moment | C3D15 | end_rotation | 1 2 4 8 | 46035 | 3.0 | exact | -0.0001% | 1% | ok |
| coupling_end_moment | C3D15 | fibre_stress | 1 2 4 8 | 46035 | 2.0 | exact | +0.000833% | 1% | ok |
| creep_cylinder | C3D8 | bore_hoop_stress | 4 8 16 32 | 12870 | - | 0.92 | +96.4% | 3% | waived |
| creep_cylinder | C3D8 | bore_stress_difference | 4 8 16 32 | 12870 | - | 1.41 | -0.478% | 3% | ok |
| creep_cylinder | C3D8 | outer_hoop_stress | 4 8 16 32 | 12870 | - | 1.03 | -7.03% | 3% | waived |
| creep_cylinder | C3D8R | bore_hoop_stress | 4 8 16 32 | 12870 | - | 0.95 | +2.32% | 3% | ok |
| creep_cylinder | C3D8R | bore_stress_difference | 4 8 16 32 | 12870 | - | 1.19 | -0.711% | 3% | ok |
| creep_cylinder | C3D8R | outer_hoop_stress | 4 8 16 32 | 12870 | - | 1.15 | -0.559% | 3% | ok |
| creep_cylinder | C3D20 | bore_hoop_stress | 2 4 8 16 | 11481 | - | 1.85 | +5.64% | 3% | waived |
| creep_cylinder | C3D20 | bore_stress_difference | 2 4 8 16 | 11481 | - | 2.30 | -0.0137% | 3% | ok |
| creep_cylinder | C3D20 | outer_hoop_stress | 2 4 8 16 | 11481 | - | 2.21 | +0.197% | 3% | ok |
| creep_cylinder | C3D20R | bore_hoop_stress | 2 4 8 16 | 11481 | - | 1.95 | +0.113% | 3% | ok |
| creep_cylinder | C3D20R | bore_stress_difference | 2 4 8 16 | 11481 | - | 2.22 | +0.0151% | 3% | ok |
| creep_cylinder | C3D20R | outer_hoop_stress | 2 4 8 16 | 11481 | - | 2.41 | -0.00323% | 3% | ok |
| creep_cylinder | C3D4 | bore_hoop_stress | 4 8 16 32 | 12870 | - | 0.80 | +22.9% | 3% | waived |
| creep_cylinder | C3D4 | bore_stress_difference | 4 8 16 32 | 12870 | - | 1.45 | -0.939% | 3% | ok |
| creep_cylinder | C3D4 | outer_hoop_stress | 4 8 16 32 | 12870 | - | 1.11 | -2.36% | 3% | ok |
| creep_cylinder | C3D10 | bore_hoop_stress | 2 4 8 16 | 19305 | - | 1.71 | +0.682% | 3% | ok |
| creep_cylinder | C3D10 | bore_stress_difference | 2 4 8 16 | 19305 | - | 2.22 | +0.0121% | 3% | ok |
| creep_cylinder | C3D10 | outer_hoop_stress | 2 4 8 16 | 19305 | - | 2.98 | +0.0211% | 3% | ok |
| creep_cylinder | C3D6 | bore_hoop_stress | 4 8 16 32 | 12870 | - | 0.80 | +32.3% | 3% | waived |
| creep_cylinder | C3D6 | bore_stress_difference | 4 8 16 32 | 12870 | - | 1.46 | -0.972% | 3% | ok |
| creep_cylinder | C3D6 | outer_hoop_stress | 4 8 16 32 | 12870 | - | 1.08 | -2.91% | 3% | ok |
| creep_cylinder | C3D15 | bore_hoop_stress | 2 4 8 16 | 14553 | - | 1.75 | +0.723% | 3% | ok |
| creep_cylinder | C3D15 | bore_stress_difference | 2 4 8 16 | 14553 | - | 2.31 | +0.0193% | 3% | ok |
| creep_cylinder | C3D15 | outer_hoop_stress | 2 4 8 16 | 14553 | - | 2.71 | +0.0305% | 3% | ok |
| creep_relaxation | C3D8 | relaxed_stress | 1 2 | 81 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D8R | relaxed_stress | 1 2 | 81 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D20 | relaxed_stress | 1 2 | 243 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D20R | relaxed_stress | 2 | 243 | - | - | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D4 | relaxed_stress | 1 2 | 81 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D10 | relaxed_stress | 1 2 | 375 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D6 | relaxed_stress | 1 2 | 81 | - | 0.00 | +0.0812% | 0.2% | ok |
| creep_relaxation | C3D15 | relaxed_stress | 1 2 | 279 | - | 0.00 | +0.0812% | 0.2% | ok |
| cyclic_bar_combined | C3D8 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D8 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D8 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D8R | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D8R | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D8R | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D20 | stress_at_end | 1 2 | 243 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D20 | stress_at_first_reversal | 1 2 | 243 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D20 | stress_at_second_reversal | 1 2 | 243 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D20R | stress_at_end | 2 | 243 | - | - | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D20R | stress_at_first_reversal | 2 | 243 | - | - | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D20R | stress_at_second_reversal | 2 | 243 | - | - | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D4 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D4 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D4 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D10 | stress_at_end | 1 2 | 375 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D10 | stress_at_first_reversal | 1 2 | 375 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D10 | stress_at_second_reversal | 1 2 | 375 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D6 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D6 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D6 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_combined | C3D15 | stress_at_end | 1 2 | 279 | - | 0.00 | +0.0434% | 0.1% | ok |
| cyclic_bar_combined | C3D15 | stress_at_first_reversal | 1 2 | 279 | - | 0.00 | +0.0322% | 0.1% | ok |
| cyclic_bar_combined | C3D15 | stress_at_second_reversal | 1 2 | 279 | - | 0.00 | +0.0435% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8R | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8R | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D8R | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20 | stress_at_end | 1 2 | 243 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20 | stress_at_first_reversal | 1 2 | 243 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20 | stress_at_second_reversal | 1 2 | 243 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20R | stress_at_end | 2 | 243 | - | - | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20R | stress_at_first_reversal | 2 | 243 | - | - | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D20R | stress_at_second_reversal | 2 | 243 | - | - | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D4 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D4 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D4 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D10 | stress_at_end | 1 2 | 375 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D10 | stress_at_first_reversal | 1 2 | 375 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D10 | stress_at_second_reversal | 1 2 | 375 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D6 | stress_at_end | 1 2 | 81 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D6 | stress_at_first_reversal | 1 2 | 81 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D6 | stress_at_second_reversal | 1 2 | 81 | - | 0.00 | +0.0391% | 0.1% | ok |
| cyclic_bar_kinematic | C3D15 | stress_at_end | 1 2 | 279 | - | 0.00 | +0.0511% | 0.1% | ok |
| cyclic_bar_kinematic | C3D15 | stress_at_first_reversal | 1 2 | 279 | - | 0.00 | +0.0276% | 0.1% | ok |
| cyclic_bar_kinematic | C3D15 | stress_at_second_reversal | 1 2 | 279 | - | 0.00 | +0.0391% | 0.1% | ok |
| distributing_end_moment | C3D8 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 0.55 | -0.845% | 1% | waived |
| distributing_end_moment | C3D8 | section_deflection | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.211% | 1% | ok |
| distributing_end_moment | C3D8 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.211% | 1% | ok |
| distributing_end_moment | C3D8R | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 0.95 | +6% | 1% | waived |
| distributing_end_moment | C3D8R | section_deflection | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.238% | 1% | ok |
| distributing_end_moment | C3D8R | section_rotation | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.238% | 1% | ok |
| distributing_end_moment | C3D20 | fibre_stress | 1 2 4 8 | 37395 | 2.0 | exact | -0.000265% | 1% | ok |
| distributing_end_moment | C3D20 | section_deflection | 1 2 4 8 | 37395 | 3.0 | 3.35 | +5.56e-05% | 1% | ok |
| distributing_end_moment | C3D20 | section_rotation | 1 2 4 8 | 37395 | 3.0 | 11.55 | +1.67e-05% | 1% | ok |
| distributing_end_moment | C3D20R | fibre_stress | 2 4 8 | 37395 | 2.0 | exact | +0.0035% | 1% | ok |
| distributing_end_moment | C3D20R | section_deflection | 2 4 8 | 37395 | 3.0 | exact | +5.56e-05% | 1% | ok |
| distributing_end_moment | C3D20R | section_rotation | 2 4 8 | 37395 | 3.0 | exact | +1.67e-05% | 1% | ok |
| distributing_end_moment | C3D4 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.78 | +1.58% | 1% | waived |
| distributing_end_moment | C3D4 | section_deflection | 2 4 8 16 | 70227 | 2.0 | 1.91 | -1.61% | 1% | waived |
| distributing_end_moment | C3D4 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.91 | -1.63% | 1% | waived |
| distributing_end_moment | C3D10 | fibre_stress | 1 2 4 8 | 70227 | 2.0 | exact | +0.000922% | 1% | ok |
| distributing_end_moment | C3D10 | section_deflection | 1 2 4 8 | 70227 | 3.0 | exact | +5.56e-05% | 1% | ok |
| distributing_end_moment | C3D10 | section_rotation | 1 2 4 8 | 70227 | 3.0 | exact | +1.67e-05% | 1% | ok |
| distributing_end_moment | C3D6 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.77 | +1.52% | 1% | waived |
| distributing_end_moment | C3D6 | section_deflection | 2 4 8 16 | 70227 | 2.0 | 1.93 | -1.5% | 1% | waived |
| distributing_end_moment | C3D6 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.93 | -1.49% | 1% | waived |
| distributing_end_moment | C3D15 | fibre_stress | 1 2 4 8 | 46035 | 2.0 | exact | +0.000833% | 1% | ok |
| distributing_end_moment | C3D15 | section_deflection | 1 2 4 8 | 46035 | 3.0 | exact | +5.56e-05% | 1% | ok |
| distributing_end_moment | C3D15 | section_rotation | 1 2 4 8 | 46035 | 3.0 | 8.08 | +1.67e-05% | 1% | ok |
| elastica_cantilever | C3D20 | tip_deflection | 1 2 4 | 21795 | - | -0.02 | +0.23% | 1% | ok |
| elastica_cantilever | C3D20 | tip_shortening | 1 2 4 | 21795 | - | -0.01 | -0.442% | 1% | ok |
| elastica_cantilever | C3D20R | tip_deflection | 2 4 | 21795 | - | -0.01 | +0.23% | 1% | ok |
| elastica_cantilever | C3D20R | tip_shortening | 2 4 | 21795 | - | -0.01 | -0.442% | 1% | ok |
| elastica_cantilever | C3D10 | tip_deflection | 1 2 4 | 39123 | - | -0.02 | +0.229% | 1% | ok |
| elastica_cantilever | C3D10 | tip_shortening | 1 2 4 | 39123 | - | -0.01 | -0.442% | 1% | ok |
| elastica_cantilever | C3D15 | tip_deflection | 1 2 4 | 26595 | - | -0.02 | +0.229% | 1% | ok |
| elastica_cantilever | C3D15 | tip_shortening | 1 2 4 | 26595 | - | -0.02 | -0.442% | 1% | ok |
| gravity_bar | C3D8 | support_stress | 2 4 8 16 | 56355 | 1.0 | 1.00 | -1.06% | 1% | waived |
| gravity_bar | C3D8 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 1.58 | -0.0156% | 1% | waived |
| gravity_bar | C3D8R | support_stress | 2 4 8 16 | 56355 | 1.0 | 1.00 | -0.781% | 1% | ok |
| gravity_bar | C3D8R | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 1.70 | -0.00327% | 1% | ok |
| gravity_bar | C3D20 | support_stress | 1 2 4 8 | 30051 | 2.0 | exact | +0.00171% | 1% | ok |
| gravity_bar | C3D20 | tip_displacement | 1 2 4 8 | 30051 | 3.0 | exact | +3.69e-06% | 1% | ok |
| gravity_bar | C3D20R | support_stress | 2 4 8 | 30051 | 2.0 | exact | -0.0039% | 1% | ok |
| gravity_bar | C3D20R | tip_displacement | 2 4 8 | 30051 | 3.0 | exact | +3.69e-06% | 1% | ok |
| gravity_bar | C3D4 | support_stress | 2 4 8 16 | 56355 | 1.0 | 0.97 | -0.868% | 1% | ok |
| gravity_bar | C3D4 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 1.81 | -0.472% | 1% | ok |
| gravity_bar | C3D10 | support_stress | 1 2 4 8 | 56355 | 2.0 | exact | -0.000974% | 1% | ok |
| gravity_bar | C3D10 | tip_displacement | 1 2 4 8 | 56355 | 3.0 | exact | +3.69e-06% | 1% | ok |
| gravity_bar | C3D6 | support_stress | 2 4 8 16 | 56355 | 1.0 | 0.98 | -0.84% | 1% | ok |
| gravity_bar | C3D6 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 1.83 | -0.226% | 1% | ok |
| gravity_bar | C3D15 | support_stress | 1 2 4 8 | 36963 | 2.0 | exact | -0.000974% | 1% | ok |
| gravity_bar | C3D15 | tip_displacement | 1 2 4 8 | 36963 | 3.0 | exact | +3.69e-06% | 1% | ok |
| hertz | C3D8 | contact_radius | 8 12 16 | 29478 | - | 4.04 | +5.72% | 5% | waived |
| hertz | C3D8 | peak_pressure | 8 12 16 | 29478 | - | -0.64 | +5.32% | 5% | waived |
| hertz | C3D8R | contact_radius | 8 12 16 | 29478 | - | 0.15 | -3.87% | 5% | ok |
| hertz | C3D8R | peak_pressure | 8 12 16 | 29478 | - | 8.41 | -0.165% | 5% | ok |
| hertz | C3D20 | contact_radius | 4 6 8 | 16038 | - | 2.06 | -0.276% | 5% | ok |
| hertz | C3D20 | peak_pressure | 4 6 8 | 16038 | - | 1.71 | +0.876% | 5% | ok |
| hertz | C3D20R | contact_radius | 4 6 8 | 16038 | - | -6.32 | -1.02% | 5% | ok |
| hertz | C3D20R | peak_pressure | 4 6 8 | 16038 | - | 0.95 | +0.784% | 5% | ok |
| hertz | C3D4 | contact_radius | 8 12 16 | 29478 | - | 1.06 | -13.9% | 5% | waived |
| hertz | C3D4 | peak_pressure | 8 12 16 | 29478 | - | -1.92 | +2.94% | 5% | ok |
| hertz | C3D10 | contact_radius | 4 6 8 | 29478 | - | -2.63 | +1.07% | 5% | ok |
| hertz | C3D10 | peak_pressure | 4 6 8 | 29478 | - | 0.09 | +2.66% | 5% | ok |
| hertz | C3D6 | contact_radius | 8 12 16 | 29478 | - | 3.19 | -1.05% | 5% | ok |
| hertz | C3D6 | peak_pressure | 8 12 16 | 29478 | - | -4.57 | +1.95% | 5% | ok |
| hertz | C3D15 | contact_radius | 4 6 8 | 19494 | - | 3.85 | -1.07% | 5% | ok |
| hertz | C3D15 | peak_pressure | 4 6 8 | 19494 | - | 1.83 | +0.873% | 5% | ok |
| hyperelastic_neo_hooke | C3D8 | confined_axial_stress | 1 2 | 243 | - | exact | +0.0038% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8 | confined_lateral_stress | 1 2 | 243 | - | exact | +0.00386% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8 | shear_normal_stress | 1 2 | 243 | - | exact | -0.00438% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8 | shear_stress | 1 2 | 243 | - | exact | -0.004% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8 | uniaxial_stress | 1 2 | 243 | - | exact | -0.004% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8R | confined_axial_stress | 1 2 | 243 | - | exact | -3.57e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8R | confined_lateral_stress | 1 2 | 243 | - | exact | +2.29e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8R | shear_normal_stress | 1 2 | 243 | - | exact | +0.000312% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8R | shear_stress | 1 2 | 243 | - | exact | +5.55e-14% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D8R | uniaxial_stress | 1 2 | 243 | - | exact | +5.94e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20 | confined_axial_stress | 1 2 | 729 | - | exact | -0.00217% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20 | confined_lateral_stress | 1 2 | 729 | - | exact | -0.00199% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20 | shear_normal_stress | 1 2 | 729 | - | exact | +0.00187% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20 | shear_stress | 1 2 | 729 | - | exact | +0.002% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20 | uniaxial_stress | 1 2 | 729 | - | exact | +0.00197% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20R | confined_axial_stress | 2 | 729 | - | exact | +0.0038% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20R | confined_lateral_stress | 2 | 729 | - | exact | +0.00386% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20R | shear_normal_stress | 2 | 729 | - | exact | -0.00438% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20R | shear_stress | 2 | 729 | - | exact | -0.004% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D20R | uniaxial_stress | 2 | 729 | - | exact | -0.004% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D4 | confined_axial_stress | 1 2 | 243 | - | exact | -3.57e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D4 | confined_lateral_stress | 1 2 | 243 | - | exact | +2.29e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D4 | shear_normal_stress | 1 2 | 243 | - | exact | +0.000312% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D4 | shear_stress | 1 2 | 243 | - | exact | +5.55e-14% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D4 | uniaxial_stress | 1 2 | 243 | - | exact | +5.94e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D10 | confined_axial_stress | 1 2 | 1125 | - | exact | +0.000816% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D10 | confined_lateral_stress | 1 2 | 1125 | - | exact | +0.00112% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D10 | shear_normal_stress | 1 2 | 1125 | - | exact | -0.000625% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D10 | shear_stress | 1 2 | 1125 | - | exact | -0.001% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D10 | uniaxial_stress | 1 2 | 1125 | - | exact | -0.00106% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D6 | confined_axial_stress | 1 2 | 243 | - | exact | -3.57e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D6 | confined_lateral_stress | 1 2 | 243 | - | exact | +2.29e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D6 | shear_normal_stress | 1 2 | 243 | - | exact | +0.000312% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D6 | shear_stress | 1 2 | 243 | - | exact | +5.55e-14% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D6 | uniaxial_stress | 1 2 | 243 | - | exact | +5.94e-05% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D15 | confined_axial_stress | 1 2 | 837 | - | exact | +0.000816% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D15 | confined_lateral_stress | 1 2 | 837 | - | exact | +0.00112% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D15 | shear_normal_stress | 1 2 | 837 | - | exact | -0.000625% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D15 | shear_stress | 1 2 | 837 | - | exact | -0.001% | 0.01% | ok |
| hyperelastic_neo_hooke | C3D15 | uniaxial_stress | 1 2 | 837 | - | exact | -0.00106% | 0.01% | ok |
| hyperelastic_ogden | C3D8 | confined_axial_stress | 1 2 | 243 | - | exact | +0.0038% | 0.01% | ok |
| hyperelastic_ogden | C3D8 | confined_lateral_stress | 1 2 | 243 | - | exact | +0.00413% | 0.01% | ok |
| hyperelastic_ogden | C3D8 | shear_normal_stress | 1 2 | 243 | - | exact | -0.00391% | 0.01% | ok |
| hyperelastic_ogden | C3D8 | shear_stress | 1 2 | 243 | - | exact | -0.00395% | 0.01% | ok |
| hyperelastic_ogden | C3D8 | uniaxial_stress | 1 2 | 243 | - | exact | -0.00405% | 0.01% | ok |
| hyperelastic_ogden | C3D8R | confined_axial_stress | 1 2 | 243 | - | exact | -4.75e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D8R | confined_lateral_stress | 1 2 | 243 | - | exact | -0.000243% | 0.01% | ok |
| hyperelastic_ogden | C3D8R | shear_normal_stress | 1 2 | 243 | - | exact | +0.000141% | 0.01% | ok |
| hyperelastic_ogden | C3D8R | shear_stress | 1 2 | 243 | - | exact | -7.86e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D8R | uniaxial_stress | 1 2 | 243 | - | exact | -3.07e-06% | 0.01% | ok |
| hyperelastic_ogden | C3D20 | confined_axial_stress | 1 2 | 729 | - | exact | -0.00219% | 0.01% | ok |
| hyperelastic_ogden | C3D20 | confined_lateral_stress | 1 2 | 729 | - | exact | -0.00206% | 0.01% | ok |
| hyperelastic_ogden | C3D20 | shear_normal_stress | 1 2 | 729 | - | exact | +0.00203% | 0.01% | ok |
| hyperelastic_ogden | C3D20 | shear_stress | 1 2 | 729 | - | exact | +0.00202% | 0.01% | ok |
| hyperelastic_ogden | C3D20 | uniaxial_stress | 1 2 | 729 | - | exact | +0.00195% | 0.01% | ok |
| hyperelastic_ogden | C3D20R | confined_axial_stress | 2 | 729 | - | exact | +0.0038% | 0.01% | ok |
| hyperelastic_ogden | C3D20R | confined_lateral_stress | 2 | 729 | - | exact | +0.00413% | 0.01% | ok |
| hyperelastic_ogden | C3D20R | shear_normal_stress | 2 | 729 | - | exact | -0.00391% | 0.01% | ok |
| hyperelastic_ogden | C3D20R | shear_stress | 2 | 729 | - | exact | -0.00395% | 0.01% | ok |
| hyperelastic_ogden | C3D20R | uniaxial_stress | 2 | 729 | - | exact | -0.00405% | 0.01% | ok |
| hyperelastic_ogden | C3D4 | confined_axial_stress | 1 2 | 243 | - | exact | -4.75e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D4 | confined_lateral_stress | 1 2 | 243 | - | exact | -0.000243% | 0.01% | ok |
| hyperelastic_ogden | C3D4 | shear_normal_stress | 1 2 | 243 | - | exact | +0.000141% | 0.01% | ok |
| hyperelastic_ogden | C3D4 | shear_stress | 1 2 | 243 | - | exact | -7.86e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D4 | uniaxial_stress | 1 2 | 243 | - | exact | -3.07e-06% | 0.01% | ok |
| hyperelastic_ogden | C3D10 | confined_axial_stress | 1 2 | 1125 | - | exact | +0.000808% | 0.01% | ok |
| hyperelastic_ogden | C3D10 | confined_lateral_stress | 1 2 | 1125 | - | exact | +0.00085% | 0.01% | ok |
| hyperelastic_ogden | C3D10 | shear_normal_stress | 1 2 | 1125 | - | exact | -0.00067% | 0.01% | ok |
| hyperelastic_ogden | C3D10 | shear_stress | 1 2 | 1125 | - | exact | -0.00105% | 0.01% | ok |
| hyperelastic_ogden | C3D10 | uniaxial_stress | 1 2 | 1125 | - | exact | -0.00105% | 0.01% | ok |
| hyperelastic_ogden | C3D6 | confined_axial_stress | 1 2 | 243 | - | exact | -4.75e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D6 | confined_lateral_stress | 1 2 | 243 | - | exact | -0.000243% | 0.01% | ok |
| hyperelastic_ogden | C3D6 | shear_normal_stress | 1 2 | 243 | - | exact | +0.000141% | 0.01% | ok |
| hyperelastic_ogden | C3D6 | shear_stress | 1 2 | 243 | - | exact | -7.86e-05% | 0.01% | ok |
| hyperelastic_ogden | C3D6 | uniaxial_stress | 1 2 | 243 | - | exact | -3.07e-06% | 0.01% | ok |
| hyperelastic_ogden | C3D15 | confined_axial_stress | 1 2 | 837 | - | exact | +0.000808% | 0.01% | ok |
| hyperelastic_ogden | C3D15 | confined_lateral_stress | 1 2 | 837 | - | exact | +0.00085% | 0.01% | ok |
| hyperelastic_ogden | C3D15 | shear_normal_stress | 1 2 | 837 | - | exact | -0.00067% | 0.01% | ok |
| hyperelastic_ogden | C3D15 | shear_stress | 1 2 | 837 | - | exact | -0.00105% | 0.01% | ok |
| hyperelastic_ogden | C3D15 | uniaxial_stress | 1 2 | 837 | - | exact | -0.00105% | 0.01% | ok |
| hyperfoam | C3D8 | confined_axial_stress | 1 2 | 243 | - | exact | +0.004% | 0.01% | ok |
| hyperfoam | C3D8 | confined_lateral_stress | 1 2 | 243 | - | exact | +0.00431% | 0.01% | ok |
| hyperfoam | C3D8 | shear_normal_stress | 1 2 | 243 | - | exact | -0.00382% | 0.01% | ok |
| hyperfoam | C3D8 | shear_stress | 1 2 | 243 | - | exact | -0.00397% | 0.01% | ok |
| hyperfoam | C3D8 | uniaxial_stress | 1 2 | 243 | - | exact | -0.00401% | 0.01% | ok |
| hyperfoam | C3D8R | confined_axial_stress | 1 2 | 243 | - | exact | -1.51e-05% | 0.01% | ok |
| hyperfoam | C3D8R | confined_lateral_stress | 1 2 | 243 | - | exact | -7.72e-05% | 0.01% | ok |
| hyperfoam | C3D8R | shear_normal_stress | 1 2 | 243 | - | exact | -4.71e-14% | 0.01% | ok |
| hyperfoam | C3D8R | shear_stress | 1 2 | 243 | - | exact | +2.1e-14% | 0.01% | ok |
| hyperfoam | C3D8R | uniaxial_stress | 1 2 | 243 | - | exact | +2.32e-05% | 0.01% | ok |
| hyperfoam | C3D20 | confined_axial_stress | 1 2 | 729 | - | exact | -0.00202% | 0.01% | ok |
| hyperfoam | C3D20 | confined_lateral_stress | 1 2 | 729 | - | exact | -0.00203% | 0.01% | ok |
| hyperfoam | C3D20 | shear_normal_stress | 1 2 | 729 | - | exact | +0.00212% | 0.01% | ok |
| hyperfoam | C3D20 | shear_stress | 1 2 | 729 | - | exact | +0.00195% | 0.01% | ok |
| hyperfoam | C3D20 | uniaxial_stress | 1 2 | 729 | - | exact | +0.00202% | 0.01% | ok |
| hyperfoam | C3D20R | confined_axial_stress | 2 | 729 | - | exact | +0.004% | 0.01% | ok |
| hyperfoam | C3D20R | confined_lateral_stress | 2 | 729 | - | exact | +0.00431% | 0.01% | ok |
| hyperfoam | C3D20R | shear_normal_stress | 2 | 729 | - | exact | -0.00382% | 0.01% | ok |
| hyperfoam | C3D20R | shear_stress | 2 | 729 | - | exact | -0.00397% | 0.01% | ok |
| hyperfoam | C3D20R | uniaxial_stress | 2 | 729 | - | exact | -0.00401% | 0.01% | ok |
| hyperfoam | C3D4 | confined_axial_stress | 1 2 | 243 | - | exact | -1.51e-05% | 0.01% | ok |
| hyperfoam | C3D4 | confined_lateral_stress | 1 2 | 243 | - | exact | -7.72e-05% | 0.01% | ok |
| hyperfoam | C3D4 | shear_normal_stress | 1 2 | 243 | - | exact | -4.71e-14% | 0.01% | ok |
| hyperfoam | C3D4 | shear_stress | 1 2 | 243 | - | exact | +2.1e-14% | 0.01% | ok |
| hyperfoam | C3D4 | uniaxial_stress | 1 2 | 243 | - | exact | +2.32e-05% | 0.01% | ok |
| hyperfoam | C3D10 | confined_axial_stress | 1 2 | 1125 | - | exact | +0.000989% | 0.01% | ok |
| hyperfoam | C3D10 | confined_lateral_stress | 1 2 | 1125 | - | exact | +0.000654% | 0.01% | ok |
| hyperfoam | C3D10 | shear_normal_stress | 1 2 | 1125 | - | exact | -0.000848% | 0.01% | ok |
| hyperfoam | C3D10 | shear_stress | 1 2 | 1125 | - | exact | -0.000944% | 0.01% | ok |
| hyperfoam | C3D10 | uniaxial_stress | 1 2 | 1125 | - | exact | -0.00095% | 0.01% | ok |
| hyperfoam | C3D6 | confined_axial_stress | 1 2 | 243 | - | exact | -1.51e-05% | 0.01% | ok |
| hyperfoam | C3D6 | confined_lateral_stress | 1 2 | 243 | - | exact | -7.72e-05% | 0.01% | ok |
| hyperfoam | C3D6 | shear_normal_stress | 1 2 | 243 | - | exact | -4.71e-14% | 0.01% | ok |
| hyperfoam | C3D6 | shear_stress | 1 2 | 243 | - | exact | +2.1e-14% | 0.01% | ok |
| hyperfoam | C3D6 | uniaxial_stress | 1 2 | 243 | - | exact | +2.32e-05% | 0.01% | ok |
| hyperfoam | C3D15 | confined_axial_stress | 1 2 | 837 | - | exact | +0.000989% | 0.01% | ok |
| hyperfoam | C3D15 | confined_lateral_stress | 1 2 | 837 | - | exact | +0.000654% | 0.01% | ok |
| hyperfoam | C3D15 | shear_normal_stress | 1 2 | 837 | - | exact | -0.000848% | 0.01% | ok |
| hyperfoam | C3D15 | shear_stress | 1 2 | 837 | - | exact | -0.000944% | 0.01% | ok |
| hyperfoam | C3D15 | uniaxial_stress | 1 2 | 837 | - | exact | -0.00095% | 0.01% | ok |
| inflated_cylinder | C3D8 | bore_radial_displacement | 4 8 16 32 | 12870 | - | 0.58 | -0.225% | 0.5% | ok |
| inflated_cylinder | C3D8R | bore_radial_displacement | 4 8 16 32 | 12870 | - | 0.17 | -0.195% | 0.5% | ok |
| inflated_cylinder | C3D20 | bore_radial_displacement | 2 4 8 | 3057 | - | 0.22 | -0.19% | 0.5% | ok |
| inflated_cylinder | C3D20R | bore_radial_displacement | 2 4 8 | 3057 | - | 0.05 | -0.188% | 0.5% | ok |
| inflated_cylinder | C3D4 | bore_radial_displacement | 4 8 16 32 | 12870 | - | 1.03 | -0.292% | 0.5% | ok |
| inflated_cylinder | C3D10 | bore_radial_displacement | 2 4 8 | 5049 | - | 0.34 | -0.195% | 0.5% | ok |
| inflated_cylinder | C3D6 | bore_radial_displacement | 4 8 16 32 | 12870 | - | 1.05 | -0.293% | 0.5% | ok |
| inflated_cylinder | C3D15 | bore_radial_displacement | 2 4 8 | 3825 | - | 0.29 | -0.193% | 0.5% | ok |
| kirsch | C3D8 | hoop_stress_at_0 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.89 | -0.826% | 1% | ok |
| kirsch | C3D8 | hoop_stress_at_90 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.93 | +0.539% | 1% | ok |
| kirsch | C3D8 | radial_displacement_at_0 | 4 8 16 32 64 128 | 198918 | 2.0 | 2.01 | -0.00454% | 1% | ok |
| kirsch | C3D8R | hoop_stress_at_0 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.98 | +2.67% | 1% | waived |
| kirsch | C3D8R | hoop_stress_at_90 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.98 | -1.25% | 1% | waived |
| kirsch | C3D8R | radial_displacement_at_0 | 4 8 16 32 64 128 | 198918 | 2.0 | 2.05 | -0.000538% | 1% | ok |
| kirsch | C3D20 | hoop_stress_at_0 | 2 4 8 16 32 | 44457 | 2.0 | 1.86 | -0.121% | 1% | ok |
| kirsch | C3D20 | hoop_stress_at_90 | 2 4 8 16 32 | 44457 | 2.0 | 1.91 | +0.0377% | 1% | ok |
| kirsch | C3D20 | radial_displacement_at_0 | 2 4 8 16 32 | 44457 | 3.0 | 3.96 | +1.67e-14% | 1% | ok |
| kirsch | C3D20R | hoop_stress_at_0 | 2 4 8 16 32 | 44457 | 2.0 | 1.87 | +0.274% | 1% | ok |
| kirsch | C3D20R | hoop_stress_at_90 | 2 4 8 16 32 | 44457 | 2.0 | 1.85 | -0.107% | 1% | ok |
| kirsch | C3D20R | radial_displacement_at_0 | 2 4 8 16 32 | 44457 | 3.0 | 4.00 | +1.67e-14% | 1% | ok |
| kirsch | C3D4 | hoop_stress_at_0 | 4 8 16 32 64 128 | 198918 | 1.0 | 1.02 | +2.32% | 1% | waived |
| kirsch | C3D4 | hoop_stress_at_90 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.54 | +0.105% | 1% | waived |
| kirsch | C3D4 | radial_displacement_at_0 | 4 8 16 32 64 128 | 198918 | 2.0 | 4.14 | +0.000462% | 1% | ok |
| kirsch | C3D10 | hoop_stress_at_0 | 2 4 8 16 32 | 75465 | 2.0 | 1.91 | +0.413% | 1% | ok |
| kirsch | C3D10 | hoop_stress_at_90 | 2 4 8 16 32 | 75465 | 2.0 | 2.07 | -0.029% | 1% | ok |
| kirsch | C3D10 | radial_displacement_at_0 | 2 4 8 16 32 | 75465 | 3.0 | 2.94 | +0.00138% | 1% | ok |
| kirsch | C3D6 | hoop_stress_at_0 | 4 8 16 32 64 128 | 198918 | 1.0 | 1.02 | +2.28% | 1% | waived |
| kirsch | C3D6 | hoop_stress_at_90 | 4 8 16 32 64 128 | 198918 | 1.0 | 0.97 | +0.245% | 1% | ok |
| kirsch | C3D6 | radial_displacement_at_0 | 4 8 16 32 64 128 | 198918 | 2.0 | 2.93 | -0.00254% | 1% | ok |
| kirsch | C3D15 | hoop_stress_at_0 | 2 4 8 16 32 | 56745 | 2.0 | 1.91 | +0.403% | 1% | ok |
| kirsch | C3D15 | hoop_stress_at_90 | 2 4 8 16 32 | 56745 | 2.0 | 2.47 | -0.004% | 1% | ok |
| kirsch | C3D15 | radial_displacement_at_0 | 2 4 8 16 32 | 56745 | 3.0 | 2.88 | +0.000615% | 1% | ok |
| lame | C3D8 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.98 | +0.457% | 1% | ok |
| lame | C3D8 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.0013% | 1% | ok |
| lame | C3D8 | bore_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.99 | +1.81% | 1% | waived |
| lame | C3D8R | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.99 | -0.622% | 1% | ok |
| lame | C3D8R | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.000268% | 1% | ok |
| lame | C3D8R | bore_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.99 | +1.04% | 1% | waived |
| lame | C3D20 | bore_hoop_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.86 | +0.0288% | 1% | ok |
| lame | C3D20 | bore_radial_displacement | 2 4 8 16 32 | 44457 | 3.0 | 3.93 | -1.37e-06% | 1% | ok |
| lame | C3D20 | bore_radial_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.94 | +0.107% | 1% | ok |
| lame | C3D20R | bore_hoop_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.79 | -0.0347% | 1% | ok |
| lame | C3D20R | bore_radial_displacement | 2 4 8 16 32 | 44457 | 3.0 | 3.89 | +1.02e-06% | 1% | ok |
| lame | C3D20R | bore_radial_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.84 | +0.0552% | 1% | ok |
| lame | C3D4 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.99 | -0.255% | 1% | ok |
| lame | C3D4 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.00388% | 1% | ok |
| lame | C3D4 | bore_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.00 | +1.17% | 1% | waived |
| lame | C3D10 | bore_hoop_stress | 2 4 8 16 32 | 75465 | 2.0 | 1.90 | -0.0137% | 1% | ok |
| lame | C3D10 | bore_radial_displacement | 2 4 8 16 32 | 75465 | 3.0 | 2.94 | -5.13e-05% | 1% | ok |
| lame | C3D10 | bore_radial_stress | 2 4 8 16 32 | 75465 | 2.0 | 1.91 | +0.0545% | 1% | ok |
| lame | C3D6 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.99 | -0.259% | 1% | ok |
| lame | C3D6 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.00389% | 1% | ok |
| lame | C3D6 | bore_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.00 | +1.3% | 1% | waived |
| lame | C3D15 | bore_hoop_stress | 2 4 8 16 32 | 56745 | 2.0 | 1.87 | -0.017% | 1% | ok |
| lame | C3D15 | bore_radial_displacement | 2 4 8 16 32 | 56745 | 3.0 | 3.05 | -3.15e-05% | 1% | ok |
| lame | C3D15 | bore_radial_stress | 2 4 8 16 32 | 56745 | 2.0 | 1.91 | +0.0609% | 1% | ok |
| lame_axisymmetric | CAX4 | bore_hoop_stress | 4 8 16 32 64 128 256 | 1028 | - | 1.03 | +0.22% | 1% | ok |
| lame_axisymmetric | CAX4 | bore_radial_displacement | 4 8 16 32 64 128 256 | 1028 | - | 0.04 | -0.0247% | 1% | ok |
| lame_axisymmetric | CAX4 | bore_radial_stress | 4 8 16 32 64 128 256 | 1028 | - | 0.98 | +0.925% | 1% | ok |
| lame_axisymmetric | CAX4R | bore_hoop_stress | 4 8 16 32 64 128 256 | 1028 | - | 0.98 | -0.317% | 1% | ok |
| lame_axisymmetric | CAX4R | bore_radial_displacement | 4 8 16 32 64 128 256 | 1028 | - | 0.00 | -0.021% | 1% | ok |
| lame_axisymmetric | CAX4R | bore_radial_stress | 4 8 16 32 64 128 256 | 1028 | - | 0.98 | +0.527% | 1% | ok |
| lame_axisymmetric | CAX8 | bore_hoop_stress | 2 4 8 16 32 | 326 | - | 2.10 | +0.0034% | 1% | ok |
| lame_axisymmetric | CAX8 | bore_radial_displacement | 2 4 8 16 32 | 326 | - | 0.00 | -0.00846% | 1% | ok |
| lame_axisymmetric | CAX8 | bore_radial_stress | 2 4 8 16 32 | 326 | - | 1.60 | +0.151% | 1% | ok |
| lame_axisymmetric | CAX8R | bore_hoop_stress | 2 4 8 16 32 | 326 | - | 1.50 | -0.0574% | 1% | ok |
| lame_axisymmetric | CAX8R | bore_radial_displacement | 2 4 8 16 32 | 326 | - | 0.00 | -0.00846% | 1% | ok |
| lame_axisymmetric | CAX8R | bore_radial_stress | 2 4 8 16 32 | 326 | - | 1.53 | +0.0931% | 1% | ok |
| lame_axisymmetric | CAX3 | bore_hoop_stress | 4 8 16 32 64 128 256 | 1028 | - | 0.97 | -0.249% | 1% | ok |
| lame_axisymmetric | CAX3 | bore_radial_displacement | 4 8 16 32 64 128 256 | 1028 | - | 0.01 | -0.0245% | 1% | ok |
| lame_axisymmetric | CAX3 | bore_radial_stress | 4 8 16 32 64 128 256 | 1028 | - | 0.97 | +0.517% | 1% | ok |
| lame_axisymmetric | CAX6 | bore_hoop_stress | 2 4 8 16 32 | 390 | - | 1.43 | -0.0512% | 1% | ok |
| lame_axisymmetric | CAX6 | bore_radial_displacement | 2 4 8 16 32 | 390 | - | 0.04 | -0.0085% | 1% | ok |
| lame_axisymmetric | CAX6 | bore_radial_stress | 2 4 8 16 32 | 390 | - | 1.46 | +0.0871% | 1% | ok |
| lame_sphere | C3D8 | bore_hoop_stress | 4 8 16 32 | 107811 | 1.0 | 0.91 | +5.27% | 1% | waived |
| lame_sphere | C3D8 | bore_radial_displacement | 4 8 16 32 | 107811 | 2.0 | 2.00 | -0.0591% | 1% | ok |
| lame_sphere | C3D8 | bore_radial_stress | 4 8 16 32 | 107811 | 1.0 | 0.95 | +9.06% | 1% | waived |
| lame_sphere | C3D8R | bore_hoop_stress | 4 8 16 32 | 107811 | 1.0 | 0.96 | -3.64% | 1% | waived |
| lame_sphere | C3D8R | bore_radial_displacement | 4 8 16 32 | 107811 | 2.0 | 1.97 | -0.021% | 1% | ok |
| lame_sphere | C3D8R | bore_radial_stress | 4 8 16 32 | 107811 | 1.0 | 0.96 | +5.22% | 1% | waived |
| lame_sphere | C3D20 | bore_hoop_stress | 2 4 8 16 | 56355 | 2.0 | 1.81 | +0.412% | 1% | ok |
| lame_sphere | C3D20 | bore_radial_displacement | 2 4 8 16 | 56355 | 3.0 | 3.99 | -0.000155% | 1% | ok |
| lame_sphere | C3D20 | bore_radial_stress | 2 4 8 16 | 56355 | 2.0 | 1.85 | +0.698% | 1% | ok |
| lame_sphere | C3D20R | bore_hoop_stress | 2 4 8 16 | 56355 | 2.0 | 1.76 | -0.234% | 1% | ok |
| lame_sphere | C3D20R | bore_radial_displacement | 2 4 8 16 | 56355 | 3.0 | 4.01 | -4.17e-05% | 1% | ok |
| lame_sphere | C3D20R | bore_radial_stress | 2 4 8 16 | 56355 | 2.0 | 1.81 | +0.344% | 1% | ok |
| lame_sphere | C3D4 | bore_hoop_stress | 4 8 16 32 | 107811 | 1.0 | 0.85 | -0.546% | 1% | ok |
| lame_sphere | C3D4 | bore_radial_displacement | 4 8 16 32 | 107811 | 2.0 | 1.98 | -0.114% | 1% | ok |
| lame_sphere | C3D4 | bore_radial_stress | 4 8 16 32 | 107811 | 1.0 | 0.97 | +6.57% | 1% | waived |
| lame_sphere | C3D10 | bore_hoop_stress | 2 4 8 16 | 107811 | 2.0 | 3.26 | -0.00115% | 1% | ok |
| lame_sphere | C3D10 | bore_radial_displacement | 2 4 8 16 | 107811 | 3.0 | 3.14 | -0.00118% | 1% | ok |
| lame_sphere | C3D10 | bore_radial_stress | 2 4 8 16 | 107811 | 2.0 | 1.80 | +0.459% | 1% | ok |
| lame_sphere | C3D6 | bore_hoop_stress | 4 8 16 32 | 107811 | 1.0 | 0.91 | -1.56% | 1% | waived |
| lame_sphere | C3D6 | bore_radial_displacement | 4 8 16 32 | 107811 | 2.0 | 1.98 | -0.0784% | 1% | ok |
| lame_sphere | C3D6 | bore_radial_stress | 4 8 16 32 | 107811 | 1.0 | 0.97 | +6.12% | 1% | waived |
| lame_sphere | C3D15 | bore_hoop_stress | 2 4 8 16 | 69411 | 2.0 | 1.76 | -0.126% | 1% | ok |
| lame_sphere | C3D15 | bore_radial_displacement | 2 4 8 16 | 69411 | 3.0 | 3.05 | -0.0011% | 1% | ok |
| lame_sphere | C3D15 | bore_radial_stress | 2 4 8 16 | 69411 | 2.0 | 1.82 | +0.391% | 1% | ok |
| limited_bar | C3D8 | end_displacement | 1 2 | 675 | - | exact | -4.58e-06% | 0.01% | ok |
| limited_bar | C3D8 | limited_stress | 1 2 | 675 | - | exact | -1.73e-07% | 0.01% | ok |
| limited_bar | C3D8R | end_displacement | 1 2 | 675 | - | exact | -4.58e-06% | 0.01% | ok |
| limited_bar | C3D8R | limited_stress | 1 2 | 675 | - | exact | +2.77e-06% | 0.01% | ok |
| limited_bar | C3D4 | end_displacement | 1 2 | 675 | - | exact | -4.58e-06% | 0.01% | ok |
| limited_bar | C3D4 | limited_stress | 1 2 | 675 | - | exact | +9.45e-06% | 0.01% | ok |
| limited_bar | C3D6 | end_displacement | 1 2 | 675 | - | exact | -4.58e-06% | 0.01% | ok |
| limited_bar | C3D6 | limited_stress | 1 2 | 675 | - | exact | +6.22e-06% | 0.01% | ok |
| linked_bar | C3D8 | anchor_displacement | 1 2 | 675 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D8 | bar_stress | 1 2 | 675 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D8 | bar_stretch | 1 2 | 675 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D8R | anchor_displacement | 1 2 | 675 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D8R | bar_stress | 1 2 | 675 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D8R | bar_stretch | 1 2 | 675 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D20 | anchor_displacement | 1 2 | 2355 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D20 | bar_stress | 1 2 | 2355 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D20 | bar_stretch | 1 2 | 2355 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D20R | anchor_displacement | 1 2 | 2355 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D20R | bar_stress | 1 2 | 2355 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D20R | bar_stretch | 1 2 | 2355 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D4 | anchor_displacement | 1 2 | 675 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D4 | bar_stress | 1 2 | 675 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D4 | bar_stretch | 1 2 | 675 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D10 | anchor_displacement | 1 2 | 4131 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D10 | bar_stress | 1 2 | 4131 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D10 | bar_stretch | 1 2 | 4131 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D6 | anchor_displacement | 1 2 | 675 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D6 | bar_stress | 1 2 | 675 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D6 | bar_stretch | 1 2 | 675 | - | exact | +8.37e-06% | 0.01% | ok |
| linked_bar | C3D15 | anchor_displacement | 1 2 | 2835 | - | 0.00 | +0.000249% | 0.01% | ok |
| linked_bar | C3D15 | bar_stress | 1 2 | 2835 | - | exact | +2.82e-06% | 0.01% | ok |
| linked_bar | C3D15 | bar_stretch | 1 2 | 2835 | - | exact | +8.37e-06% | 0.01% | ok |
| mean_rotation_bending | C3D8 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.195% | 1% | ok |
| mean_rotation_bending | C3D8R | section_rotation | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.251% | 1% | ok |
| mean_rotation_bending | C3D20 | section_rotation | 1 2 4 8 | 37395 | 3.0 | exact | -1.25e-05% | 1% | ok |
| mean_rotation_bending | C3D20R | section_rotation | 2 4 8 | 37395 | 3.0 | exact | -1.25e-05% | 1% | ok |
| mean_rotation_bending | C3D4 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| mean_rotation_bending | C3D10 | section_rotation | 1 2 4 8 | 70227 | 3.0 | exact | -1.25e-05% | 1% | ok |
| mean_rotation_bending | C3D6 | section_rotation | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| mean_rotation_bending | C3D15 | section_rotation | 1 2 4 8 | 46035 | 3.0 | exact | -1.25e-05% | 1% | ok |
| mean_rotation_roll | C3D20 | section_rotation | 1 2 4 | 21795 | - | exact | +4.66e-06% | 1% | ok |
| mean_rotation_roll | C3D20R | section_rotation | 2 4 | 21795 | - | exact | +4.66e-06% | 1% | ok |
| mean_rotation_roll | C3D10 | section_rotation | 1 2 4 | 39123 | - | exact | +4.66e-06% | 1% | ok |
| mean_rotation_roll | C3D15 | section_rotation | 1 2 4 | 26595 | - | exact | +4.66e-06% | 1% | ok |
| mh_curved_beam | C3D8 | in_plane_shear | 1 | 84 | - | - | -92.7% | - | reported |
| mh_curved_beam | C3D8 | out_of_plane_shear | 1 | 84 | - | - | -76.9% | - | reported |
| mh_curved_beam | C3D8I | in_plane_shear | 1 | 84 | - | - | -12% | - | reported |
| mh_curved_beam | C3D8I | out_of_plane_shear | 1 | 84 | - | - | -19.1% | - | reported |
| mh_curved_beam | C3D8R | in_plane_shear | 1 | 84 | - | - | -94.6% | - | reported |
| mh_curved_beam | C3D8R | out_of_plane_shear | 1 | 84 | - | - | -95.9% | - | reported |
| mh_curved_beam | C3D20 | in_plane_shear | 1 | 240 | - | - | -12.5% | - | reported |
| mh_curved_beam | C3D20 | out_of_plane_shear | 1 | 240 | - | - | -7% | - | reported |
| mh_curved_beam | C3D20R | in_plane_shear | 1 | 240 | - | - | +0.642% | - | reported |
| mh_curved_beam | C3D20R | out_of_plane_shear | 1 | 240 | - | - | -5.68% | - | reported |
| mh_curved_beam | C3D4 | in_plane_shear | 1 | 84 | - | - | -97.4% | - | reported |
| mh_curved_beam | C3D4 | out_of_plane_shear | 1 | 84 | - | - | -99.3% | - | reported |
| mh_curved_beam | C3D10 | in_plane_shear | 1 | 351 | - | - | -9.7% | - | reported |
| mh_curved_beam | C3D10 | out_of_plane_shear | 1 | 351 | - | - | -10.3% | - | reported |
| mh_curved_beam | C3D6 | in_plane_shear | 1 | 84 | - | - | -97.5% | - | reported |
| mh_curved_beam | C3D6 | out_of_plane_shear | 1 | 84 | - | - | -91.1% | - | reported |
| mh_curved_beam | C3D15 | in_plane_shear | 1 | 276 | - | - | -5.26% | - | reported |
| mh_curved_beam | C3D15 | out_of_plane_shear | 1 | 276 | - | - | -7.96% | - | reported |
| mh_cylinder_nu49 | C3D8 | bore_radial_displacement | 1 | 360 | - | - | -15.5% | - | reported |
| mh_cylinder_nu49 | C3D8I | bore_radial_displacement | 1 | 360 | - | - | -1.38% | - | reported |
| mh_cylinder_nu49 | C3D8R | bore_radial_displacement | 1 | 360 | - | - | -0.33% | - | reported |
| mh_cylinder_nu49 | C3D20 | bore_radial_displacement | 1 | 1164 | - | - | -0.139% | - | reported |
| mh_cylinder_nu49 | C3D20R | bore_radial_displacement | 1 | 1164 | - | - | +0.00056% | - | reported |
| mh_cylinder_nu49 | C3D4 | bore_radial_displacement | 1 | 360 | - | - | -20.7% | - | reported |
| mh_cylinder_nu49 | C3D10 | bore_radial_displacement | 1 | 1881 | - | - | -0.113% | - | reported |
| mh_cylinder_nu49 | C3D6 | bore_radial_displacement | 1 | 360 | - | - | -22.5% | - | reported |
| mh_cylinder_nu49 | C3D15 | bore_radial_displacement | 1 | 1434 | - | - | -0.118% | - | reported |
| mh_cylinder_nu499 | C3D8 | bore_radial_displacement | 1 | 360 | - | - | -64.1% | - | reported |
| mh_cylinder_nu499 | C3D8I | bore_radial_displacement | 1 | 360 | - | - | -1.4% | - | reported |
| mh_cylinder_nu499 | C3D8R | bore_radial_displacement | 1 | 360 | - | - | -0.333% | - | reported |
| mh_cylinder_nu499 | C3D20 | bore_radial_displacement | 1 | 1164 | - | - | -1.36% | - | reported |
| mh_cylinder_nu499 | C3D20R | bore_radial_displacement | 1 | 1164 | - | - | +0.000567% | - | reported |
| mh_cylinder_nu499 | C3D4 | bore_radial_displacement | 1 | 360 | - | - | -34.8% | - | reported |
| mh_cylinder_nu499 | C3D10 | bore_radial_displacement | 1 | 1881 | - | - | -0.229% | - | reported |
| mh_cylinder_nu499 | C3D6 | bore_radial_displacement | 1 | 360 | - | - | -35.8% | - | reported |
| mh_cylinder_nu499 | C3D15 | bore_radial_displacement | 1 | 1434 | - | - | -0.284% | - | reported |
| mh_cylinder_nu4999 | C3D8 | bore_radial_displacement | 1 | 360 | - | - | -94.7% | - | reported |
| mh_cylinder_nu4999 | C3D8I | bore_radial_displacement | 1 | 360 | - | - | -1.41% | - | reported |
| mh_cylinder_nu4999 | C3D8R | bore_radial_displacement | 1 | 360 | - | - | -0.333% | - | reported |
| mh_cylinder_nu4999 | C3D20 | bore_radial_displacement | 1 | 1164 | - | - | -12.1% | - | reported |
| mh_cylinder_nu4999 | C3D20R | bore_radial_displacement | 1 | 1164 | - | - | +0.000562% | - | reported |
| mh_cylinder_nu4999 | C3D4 | bore_radial_displacement | 1 | 360 | - | - | -38.1% | - | reported |
| mh_cylinder_nu4999 | C3D10 | bore_radial_displacement | 1 | 1881 | - | - | -0.276% | - | reported |
| mh_cylinder_nu4999 | C3D6 | bore_radial_displacement | 1 | 360 | - | - | -38.2% | - | reported |
| mh_cylinder_nu4999 | C3D15 | bore_radial_displacement | 1 | 1434 | - | - | -0.34% | - | reported |
| mh_straight_beam_parallelogram | C3D8 | extension | 1 | 84 | - | - | -1.42% | - | reported |
| mh_straight_beam_parallelogram | C3D8 | in_plane_shear | 1 | 84 | - | - | -96.8% | - | reported |
| mh_straight_beam_parallelogram | C3D8 | out_of_plane_shear | 1 | 84 | - | - | -98.6% | - | reported |
| mh_straight_beam_parallelogram | C3D8I | extension | 1 | 84 | - | - | -0.576% | - | reported |
| mh_straight_beam_parallelogram | C3D8I | in_plane_shear | 1 | 84 | - | - | -37.6% | - | reported |
| mh_straight_beam_parallelogram | C3D8I | out_of_plane_shear | 1 | 84 | - | - | -47.2% | - | reported |
| mh_straight_beam_parallelogram | C3D8R | extension | 1 | 84 | - | - | -0.515% | - | reported |
| mh_straight_beam_parallelogram | C3D8R | in_plane_shear | 1 | 84 | - | - | -96.3% | - | reported |
| mh_straight_beam_parallelogram | C3D8R | out_of_plane_shear | 1 | 84 | - | - | -96.4% | - | reported |
| mh_straight_beam_parallelogram | C3D20 | extension | 1 | 240 | - | - | -0.58% | - | reported |
| mh_straight_beam_parallelogram | C3D20 | in_plane_shear | 1 | 240 | - | - | -3.3% | - | reported |
| mh_straight_beam_parallelogram | C3D20 | out_of_plane_shear | 1 | 240 | - | - | -5.87% | - | reported |
| mh_straight_beam_parallelogram | C3D4 | extension | 1 | 84 | - | - | -2.34% | - | reported |
| mh_straight_beam_parallelogram | C3D4 | in_plane_shear | 1 | 84 | - | - | -98.9% | - | reported |
| mh_straight_beam_parallelogram | C3D4 | out_of_plane_shear | 1 | 84 | - | - | -99.4% | - | reported |
| mh_straight_beam_parallelogram | C3D10 | extension | 1 | 351 | - | - | -0.597% | - | reported |
| mh_straight_beam_parallelogram | C3D10 | in_plane_shear | 1 | 351 | - | - | -31.5% | - | reported |
| mh_straight_beam_parallelogram | C3D10 | out_of_plane_shear | 1 | 351 | - | - | -27% | - | reported |
| mh_straight_beam_parallelogram | C3D6 | extension | 1 | 84 | - | - | -1.21% | - | reported |
| mh_straight_beam_parallelogram | C3D6 | in_plane_shear | 1 | 84 | - | - | -98.9% | - | reported |
| mh_straight_beam_parallelogram | C3D6 | out_of_plane_shear | 1 | 84 | - | - | -75.2% | - | reported |
| mh_straight_beam_parallelogram | C3D15 | extension | 1 | 276 | - | - | -0.306% | - | reported |
| mh_straight_beam_parallelogram | C3D15 | in_plane_shear | 1 | 276 | - | - | -29.3% | - | reported |
| mh_straight_beam_parallelogram | C3D15 | out_of_plane_shear | 1 | 276 | - | - | -15.5% | - | reported |
| mh_straight_beam_rectangular | C3D8 | extension | 1 | 84 | - | - | -1.44% | - | reported |
| mh_straight_beam_rectangular | C3D8 | in_plane_shear | 1 | 84 | - | - | -90.7% | - | reported |
| mh_straight_beam_rectangular | C3D8 | out_of_plane_shear | 1 | 84 | - | - | -97.5% | - | reported |
| mh_straight_beam_rectangular | C3D8I | extension | 1 | 84 | - | - | -1.24% | - | reported |
| mh_straight_beam_rectangular | C3D8I | in_plane_shear | 1 | 84 | - | - | -2.18% | - | reported |
| mh_straight_beam_rectangular | C3D8I | out_of_plane_shear | 1 | 84 | - | - | -2.71% | - | reported |
| mh_straight_beam_rectangular | C3D8R | extension | 1 | 84 | - | - | -0.589% | - | reported |
| mh_straight_beam_rectangular | C3D8R | in_plane_shear | 1 | 84 | - | - | -93.4% | - | reported |
| mh_straight_beam_rectangular | C3D8R | out_of_plane_shear | 1 | 84 | - | - | -93.4% | - | reported |
| mh_straight_beam_rectangular | C3D20 | extension | 1 | 240 | - | - | -0.577% | - | reported |
| mh_straight_beam_rectangular | C3D20 | in_plane_shear | 1 | 240 | - | - | -2.98% | - | reported |
| mh_straight_beam_rectangular | C3D20 | out_of_plane_shear | 1 | 240 | - | - | -3.93% | - | reported |
| mh_straight_beam_rectangular | C3D4 | extension | 1 | 84 | - | - | -2.17% | - | reported |
| mh_straight_beam_rectangular | C3D4 | in_plane_shear | 1 | 84 | - | - | -96.9% | - | reported |
| mh_straight_beam_rectangular | C3D4 | out_of_plane_shear | 1 | 84 | - | - | -99.1% | - | reported |
| mh_straight_beam_rectangular | C3D10 | extension | 1 | 351 | - | - | -0.688% | - | reported |
| mh_straight_beam_rectangular | C3D10 | in_plane_shear | 1 | 351 | - | - | -3.81% | - | reported |
| mh_straight_beam_rectangular | C3D10 | out_of_plane_shear | 1 | 351 | - | - | -4.3% | - | reported |
| mh_straight_beam_rectangular | C3D6 | extension | 1 | 84 | - | - | -1.1% | - | reported |
| mh_straight_beam_rectangular | C3D6 | in_plane_shear | 1 | 84 | - | - | -96.9% | - | reported |
| mh_straight_beam_rectangular | C3D6 | out_of_plane_shear | 1 | 84 | - | - | -86.4% | - | reported |
| mh_straight_beam_rectangular | C3D15 | extension | 1 | 276 | - | - | -0.416% | - | reported |
| mh_straight_beam_rectangular | C3D15 | in_plane_shear | 1 | 276 | - | - | -2.69% | - | reported |
| mh_straight_beam_rectangular | C3D15 | out_of_plane_shear | 1 | 276 | - | - | -3.44% | - | reported |
| mh_straight_beam_trapezoidal | C3D8 | extension | 1 | 84 | - | - | -1.41% | - | reported |
| mh_straight_beam_trapezoidal | C3D8 | in_plane_shear | 1 | 84 | - | - | -97.4% | - | reported |
| mh_straight_beam_trapezoidal | C3D8 | out_of_plane_shear | 1 | 84 | - | - | -99% | - | reported |
| mh_straight_beam_trapezoidal | C3D8I | extension | 1 | 84 | - | - | -0.567% | - | reported |
| mh_straight_beam_trapezoidal | C3D8I | in_plane_shear | 1 | 84 | - | - | -95.3% | - | reported |
| mh_straight_beam_trapezoidal | C3D8I | out_of_plane_shear | 1 | 84 | - | - | -97% | - | reported |
| mh_straight_beam_trapezoidal | C3D8R | extension | 1 | 84 | - | - | -0.503% | - | reported |
| mh_straight_beam_trapezoidal | C3D8R | in_plane_shear | 1 | 84 | - | - | -97.6% | - | reported |
| mh_straight_beam_trapezoidal | C3D8R | out_of_plane_shear | 1 | 84 | - | - | -98.2% | - | reported |
| mh_straight_beam_trapezoidal | C3D20 | extension | 1 | 240 | - | - | -0.579% | - | reported |
| mh_straight_beam_trapezoidal | C3D20 | in_plane_shear | 1 | 240 | - | - | -11.4% | - | reported |
| mh_straight_beam_trapezoidal | C3D20 | out_of_plane_shear | 1 | 240 | - | - | -8.04% | - | reported |
| mh_straight_beam_trapezoidal | C3D4 | extension | 1 | 84 | - | - | -2.02% | - | reported |
| mh_straight_beam_trapezoidal | C3D4 | in_plane_shear | 1 | 84 | - | - | -98.1% | - | reported |
| mh_straight_beam_trapezoidal | C3D4 | out_of_plane_shear | 1 | 84 | - | - | -99.4% | - | reported |
| mh_straight_beam_trapezoidal | C3D10 | extension | 1 | 351 | - | - | -0.602% | - | reported |
| mh_straight_beam_trapezoidal | C3D10 | in_plane_shear | 1 | 351 | - | - | -68.8% | - | reported |
| mh_straight_beam_trapezoidal | C3D10 | out_of_plane_shear | 1 | 351 | - | - | -62.7% | - | reported |
| mh_straight_beam_trapezoidal | C3D6 | extension | 1 | 84 | - | - | -1.01% | - | reported |
| mh_straight_beam_trapezoidal | C3D6 | in_plane_shear | 1 | 84 | - | - | -98.1% | - | reported |
| mh_straight_beam_trapezoidal | C3D6 | out_of_plane_shear | 1 | 84 | - | - | -97.3% | - | reported |
| mh_straight_beam_trapezoidal | C3D15 | extension | 1 | 276 | - | - | -0.314% | - | reported |
| mh_straight_beam_trapezoidal | C3D15 | in_plane_shear | 1 | 276 | - | - | -64.5% | - | reported |
| mh_straight_beam_trapezoidal | C3D15 | out_of_plane_shear | 1 | 276 | - | - | -41.8% | - | reported |
| mh_twisted_beam | C3D8 | in_plane_shear | 1 | 234 | - | - | -79.4% | - | reported |
| mh_twisted_beam | C3D8 | out_of_plane_shear | 1 | 234 | - | - | -66.8% | - | reported |
| mh_twisted_beam | C3D8I | in_plane_shear | 1 | 234 | - | - | -0.805% | - | reported |
| mh_twisted_beam | C3D8I | out_of_plane_shear | 1 | 234 | - | - | -1.36% | - | reported |
| mh_twisted_beam | C3D8R | in_plane_shear | 1 | 234 | - | - | -40.3% | - | reported |
| mh_twisted_beam | C3D8R | out_of_plane_shear | 1 | 234 | - | - | -34.7% | - | reported |
| mh_twisted_beam | C3D20 | in_plane_shear | 1 | 723 | - | - | -0.95% | - | reported |
| mh_twisted_beam | C3D20 | out_of_plane_shear | 1 | 723 | - | - | -0.43% | - | reported |
| mh_twisted_beam | C3D20R | in_plane_shear | 1 | 723 | - | - | -0.662% | - | reported |
| mh_twisted_beam | C3D20R | out_of_plane_shear | 1 | 723 | - | - | -0.099% | - | reported |
| mh_twisted_beam | C3D4 | in_plane_shear | 1 | 234 | - | - | -92.7% | - | reported |
| mh_twisted_beam | C3D4 | out_of_plane_shear | 1 | 234 | - | - | -84.1% | - | reported |
| mh_twisted_beam | C3D10 | in_plane_shear | 1 | 1125 | - | - | -1.3% | - | reported |
| mh_twisted_beam | C3D10 | out_of_plane_shear | 1 | 1125 | - | - | -0.909% | - | reported |
| mh_twisted_beam | C3D6 | in_plane_shear | 1 | 234 | - | - | -52.6% | - | reported |
| mh_twisted_beam | C3D6 | out_of_plane_shear | 1 | 234 | - | - | -55.2% | - | reported |
| mh_twisted_beam | C3D15 | in_plane_shear | 1 | 867 | - | - | -0.978% | - | reported |
| mh_twisted_beam | C3D15 | out_of_plane_shear | 1 | 867 | - | - | -0.427% | - | reported |
| mohr_coulomb_compression | C3D8 | failure_axial_stress | 1 2 | 81 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D8 | lateral_displacement | 1 2 | 81 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D8R | failure_axial_stress | 1 2 | 81 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D8R | lateral_displacement | 1 2 | 81 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D20 | failure_axial_stress | 1 2 | 243 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D20 | lateral_displacement | 1 2 | 243 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D20R | failure_axial_stress | 2 | 243 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D20R | lateral_displacement | 2 | 243 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D4 | failure_axial_stress | 1 2 | 81 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D4 | lateral_displacement | 1 2 | 81 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D10 | failure_axial_stress | 1 2 | 375 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D10 | lateral_displacement | 1 2 | 375 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D6 | failure_axial_stress | 1 2 | 81 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D6 | lateral_displacement | 1 2 | 81 | - | exact | -4.63e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D15 | failure_axial_stress | 1 2 | 279 | - | exact | +4.83e-06% | 0.01% | ok |
| mohr_coulomb_compression | C3D15 | lateral_displacement | 1 2 | 279 | - | exact | -4.63e-06% | 0.01% | ok |
| nafems_le1 | C3D8 | syy_at_D | 2 4 8 16 32 | 12870 | - | 1.95 | +0.036% | 2% | ok |
| nafems_le1 | C3D8R | syy_at_D | 2 4 8 16 32 | 12870 | - | 2.82 | -0.215% | 2% | ok |
| nafems_le1 | C3D20 | syy_at_D | 1 2 4 8 | 3057 | - | 2.00 | -0.193% | 2% | ok |
| nafems_le1 | C3D20R | syy_at_D | 1 2 4 8 | 3057 | - | 1.21 | +1.05% | 2% | ok |
| nafems_le1 | C3D4 | syy_at_D | 2 4 8 16 32 | 12870 | - | 1.99 | -0.723% | 2% | ok |
| nafems_le1 | C3D10 | syy_at_D | 1 2 4 8 | 5049 | - | -0.91 | +0.667% | 2% | ok |
| nafems_le1 | C3D6 | syy_at_D | 2 4 8 16 32 | 12870 | - | 5.04 | -0.0628% | 2% | ok |
| nafems_le1 | C3D15 | syy_at_D | 1 2 4 8 | 3825 | - | -2.44 | +0.851% | 2% | ok |
| nafems_le10 | C3D8 | syy_at_D | 2 4 8 16 | 82467 | - | 0.66 | -1.45% | 2% | ok |
| nafems_le10 | C3D8R | syy_at_D | 2 4 8 16 | 82467 | - | 1.68 | +1.45% | 2% | ok |
| nafems_le10 | C3D20 | syy_at_D | 1 2 4 8 | 43491 | - | 1.70 | -0.281% | 2% | ok |
| nafems_le10 | C3D20R | syy_at_D | 2 4 8 | 43491 | - | 1.71 | -1.54% | 2% | ok |
| nafems_le10 | C3D4 | syy_at_D | 2 4 8 16 | 82467 | - | 1.79 | +2.3% | 2% | waived |
| nafems_le10 | C3D10 | syy_at_D | 1 2 4 8 | 82467 | - | 1.33 | -1.13% | 2% | ok |
| nafems_le10 | C3D6 | syy_at_D | 2 4 8 16 | 82467 | - | 0.27 | -0.998% | 2% | ok |
| nafems_le10 | C3D15 | syy_at_D | 1 2 4 8 | 53859 | - | 1.45 | -1.98% | 2% | ok |
| nafems_le1_plane_stress | CPS4 | syy_at_D | 2 4 8 16 32 | 4290 | - | -1.39 | +0.258% | 2% | ok |
| nafems_le1_plane_stress | CPS4R | syy_at_D | 2 4 8 16 32 | 4290 | - | 3.23 | +0.123% | 2% | ok |
| nafems_le1_plane_stress | CPS8 | syy_at_D | 1 2 4 8 | 866 | - | 0.83 | +0.197% | 2% | ok |
| nafems_le1_plane_stress | CPS8R | syy_at_D | 1 2 4 8 | 866 | - | 0.95 | +1.36% | 2% | ok |
| nafems_le1_plane_stress | CPS3 | syy_at_D | 2 4 8 16 32 | 4290 | - | 3.66 | +0.148% | 2% | ok |
| nafems_le1_plane_stress | CPS6 | syy_at_D | 1 2 4 8 | 1122 | - | -1.74 | +1.16% | 2% | ok |
| nafems_r0031_1 | C3D8 | sxx_e | 2 4 8 | 177147 | - | 0.02 | +1.11% | 5% | ok |
| nafems_r0031_1 | C3D8 | szx_shear_span | 2 4 8 | 177147 | - | 1.23 | +4.19% | 5% | ok |
| nafems_r0031_1 | C3D8 | uz_e | 2 4 8 | 177147 | - | 1.59 | +0.451% | 5% | ok |
| nafems_r0031_1 | C3D8R | sxx_e | 2 4 8 | 177147 | - | 2.43 | -1.15% | 5% | ok |
| nafems_r0031_1 | C3D8R | szx_shear_span | 2 4 8 | 177147 | - | 0.72 | +2.3% | 5% | ok |
| nafems_r0031_1 | C3D8R | uz_e | 2 4 8 | 177147 | - | 1.91 | +0.81% | 5% | ok |
| nafems_r0031_1 | C3D20 | sxx_e | 1 2 4 | 94587 | - | -0.03 | +2.44% | 5% | ok |
| nafems_r0031_1 | C3D20 | szx_shear_span | 1 2 4 | 94587 | - | 2.52 | -0.951% | 5% | ok |
| nafems_r0031_1 | C3D20 | uz_e | 1 2 4 | 94587 | - | 0.32 | +0.143% | 5% | ok |
| nafems_r0031_1 | C3D20R | sxx_e | 1 2 4 | 94587 | - | 0.06 | +2.53% | 5% | ok |
| nafems_r0031_1 | C3D20R | szx_shear_span | 1 2 4 | 94587 | - | -0.74 | +0.568% | 5% | ok |
| nafems_r0031_1 | C3D20R | uz_e | 1 2 4 | 94587 | - | 1.01 | +0.0154% | 5% | ok |
| nafems_r0031_1 | C3D4 | sxx_e | 2 4 8 | 177147 | - | -1.00 | +3.75% | 5% | ok |
| nafems_r0031_1 | C3D4 | szx_shear_span | 2 4 8 | 177147 | - | 1.03 | +14.7% | 5% | waived |
| nafems_r0031_1 | C3D4 | uz_e | 2 4 8 | 177147 | - | 1.76 | +0.931% | 5% | ok |
| nafems_r0031_1 | C3D10 | sxx_e | 1 2 4 | 177147 | - | -0.12 | +2.57% | 5% | ok |
| nafems_r0031_1 | C3D10 | szx_shear_span | 1 2 4 | 177147 | - | -1.85 | +0.457% | 5% | ok |
| nafems_r0031_1 | C3D10 | uz_e | 1 2 4 | 177147 | - | 0.19 | +0.153% | 5% | ok |
| nafems_r0031_1 | C3D6 | sxx_e | 2 4 8 | 177147 | - | 4.71 | +0.0909% | 5% | ok |
| nafems_r0031_1 | C3D6 | szx_shear_span | 2 4 8 | 177147 | - | 0.72 | +5.25% | 5% | waived |
| nafems_r0031_1 | C3D6 | uz_e | 2 4 8 | 177147 | - | 1.05 | +0.157% | 5% | ok |
| nafems_r0031_1 | C3D15 | sxx_e | 1 2 4 | 114267 | - | -0.03 | +2.64% | 5% | ok |
| nafems_r0031_1 | C3D15 | szx_shear_span | 1 2 4 | 114267 | - | -3.42 | +0.565% | 5% | ok |
| nafems_r0031_1 | C3D15 | uz_e | 1 2 4 | 114267 | - | 0.54 | +0.0762% | 5% | ok |
| pinched_cylinder | S4 | load_deflection | 8 16 32 64 | 25350 | - | 2.98 | +0.336% | - | reported |
| pinched_cylinder | S4R | load_deflection | 8 16 32 64 | 25350 | - | 3.37 | -6.11% | - | reported |
| pinched_cylinder | S8 | load_deflection | 4 8 16 32 | 19206 | - | 3.94 | -0.719% | - | reported |
| pinched_cylinder | S8R | load_deflection | 4 8 16 32 | 19206 | - | -1.85 | +1.41% | - | reported |
| pinched_cylinder | S3 | load_deflection | 8 16 32 64 | 25350 | - | 0.84 | -30.4% | - | reported |
| pinched_cylinder | S6 | load_deflection | 4 8 16 32 | 25350 | - | 3.49 | +0.541% | - | reported |
| plastic_sphere | C3D8 | bore_hoop_stress | 4 8 16 | 14739 | - | 0.83 | +161% | 5% | waived |
| plastic_sphere | C3D8 | outer_hoop_stress | 4 8 16 | 14739 | - | 1.45 | -4.37% | 5% | ok |
| plastic_sphere | C3D8 | outer_radial_displacement | 4 8 16 | 14739 | - | 1.86 | -1.96% | 5% | ok |
| plastic_sphere | C3D8R | bore_hoop_stress | 4 8 16 | 14739 | - | 1.04 | +24.3% | 5% | waived |
| plastic_sphere | C3D8R | outer_hoop_stress | 4 8 16 | 14739 | - | -2.30 | +0.57% | 5% | ok |
| plastic_sphere | C3D8R | outer_radial_displacement | 4 8 16 | 14739 | - | 1.69 | -1% | 5% | ok |
| plastic_sphere | C3D20 | bore_hoop_stress | 2 4 8 | 8019 | - | 1.69 | +22.6% | 5% | waived |
| plastic_sphere | C3D20 | outer_hoop_stress | 2 4 8 | 8019 | - | -0.38 | +0.306% | 5% | ok |
| plastic_sphere | C3D20 | outer_radial_displacement | 2 4 8 | 8019 | - | 3.48 | +0.0752% | 5% | ok |
| plastic_sphere | C3D20R | bore_hoop_stress | 2 4 8 | 8019 | - | 1.88 | +1.14% | 5% | ok |
| plastic_sphere | C3D20R | outer_hoop_stress | 2 4 8 | 8019 | - | -0.39 | -0.322% | 5% | ok |
| plastic_sphere | C3D20R | outer_radial_displacement | 2 4 8 | 8019 | - | 1.47 | -0.24% | 5% | ok |
| plastic_sphere | C3D4 | bore_hoop_stress | 4 8 16 | 14739 | - | 0.73 | +65.2% | 5% | waived |
| plastic_sphere | C3D4 | outer_hoop_stress | 4 8 16 | 14739 | - | 1.47 | -2.51% | 5% | ok |
| plastic_sphere | C3D4 | outer_radial_displacement | 4 8 16 | 14739 | - | 1.46 | -2.89% | 5% | ok |
| plastic_sphere | C3D10 | bore_hoop_stress | 2 4 8 | 14739 | - | 1.41 | +5.75% | 5% | waived |
| plastic_sphere | C3D10 | outer_hoop_stress | 2 4 8 | 14739 | - | 2.70 | -0.00338% | 5% | ok |
| plastic_sphere | C3D10 | outer_radial_displacement | 2 4 8 | 14739 | - | 0.36 | -0.0327% | 5% | ok |
| plastic_sphere | C3D6 | bore_hoop_stress | 4 8 16 | 14739 | - | 0.80 | +53.3% | 5% | waived |
| plastic_sphere | C3D6 | outer_hoop_stress | 4 8 16 | 14739 | - | 1.75 | -1.43% | 5% | ok |
| plastic_sphere | C3D6 | outer_radial_displacement | 4 8 16 | 14739 | - | 1.57 | -2.2% | 5% | ok |
| plastic_sphere | C3D15 | bore_hoop_stress | 2 4 8 | 9747 | - | 1.60 | +3.71% | 5% | ok |
| plastic_sphere | C3D15 | outer_hoop_stress | 2 4 8 | 9747 | - | 0.66 | -0.103% | 5% | ok |
| plastic_sphere | C3D15 | outer_radial_displacement | 2 4 8 | 9747 | - | 1.84 | -0.0799% | 5% | ok |
| rigid_end_moment | C3D8 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.195% | 1% | ok |
| rigid_end_moment | C3D8 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.99 | -0.195% | 1% | ok |
| rigid_end_moment | C3D8 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.97 | +0.199% | 1% | ok |
| rigid_end_moment | C3D8R | end_deflection | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.251% | 1% | ok |
| rigid_end_moment | C3D8R | end_rotation | 2 4 8 16 | 70227 | 2.0 | 2.01 | +0.251% | 1% | ok |
| rigid_end_moment | C3D8R | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 0.95 | +6.02% | 1% | waived |
| rigid_end_moment | C3D20 | end_deflection | 1 2 4 8 | 37395 | 3.0 | exact | -2e-06% | 1% | ok |
| rigid_end_moment | C3D20 | end_rotation | 1 2 4 8 | 37395 | 3.0 | exact | +5e-06% | 1% | ok |
| rigid_end_moment | C3D20 | fibre_stress | 1 2 4 8 | 37395 | 2.0 | exact | -0.000265% | 1% | ok |
| rigid_end_moment | C3D20R | end_deflection | 2 4 8 | 37395 | 3.0 | exact | -2e-06% | 1% | ok |
| rigid_end_moment | C3D20R | end_rotation | 2 4 8 | 37395 | 3.0 | exact | +5e-06% | 1% | ok |
| rigid_end_moment | C3D20R | fibre_stress | 2 4 8 | 37395 | 2.0 | exact | +0.0035% | 1% | ok |
| rigid_end_moment | C3D4 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| rigid_end_moment | C3D4 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| rigid_end_moment | C3D4 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.94 | +1.39% | 1% | waived |
| rigid_end_moment | C3D10 | end_deflection | 1 2 4 8 | 70227 | 3.0 | exact | -2e-06% | 1% | ok |
| rigid_end_moment | C3D10 | end_rotation | 1 2 4 8 | 70227 | 3.0 | exact | +5e-06% | 1% | ok |
| rigid_end_moment | C3D10 | fibre_stress | 1 2 4 8 | 70227 | 2.0 | exact | +0.000922% | 1% | ok |
| rigid_end_moment | C3D6 | end_deflection | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| rigid_end_moment | C3D6 | end_rotation | 2 4 8 16 | 70227 | 2.0 | 1.94 | -1.35% | 1% | waived |
| rigid_end_moment | C3D6 | fibre_stress | 2 4 8 16 | 70227 | 1.0 | 1.94 | +1.35% | 1% | waived |
| rigid_end_moment | C3D15 | end_deflection | 1 2 4 8 | 46035 | 3.0 | exact | -2e-06% | 1% | ok |
| rigid_end_moment | C3D15 | end_rotation | 1 2 4 8 | 46035 | 3.0 | exact | +5e-06% | 1% | ok |
| rigid_end_moment | C3D15 | fibre_stress | 1 2 4 8 | 46035 | 2.0 | exact | +0.000833% | 1% | ok |
| rigid_end_roll | C3D20 | end_deflection | 1 2 4 | 21795 | - | 0.00 | -0.0776% | 1% | ok |
| rigid_end_roll | C3D20 | end_moment | 1 2 4 | 21795 | - | -0.01 | -0.305% | 1% | ok |
| rigid_end_roll | C3D20 | end_shortening | 1 2 4 | 21795 | - | 0.00 | -0.136% | 1% | ok |
| rigid_end_roll | C3D20R | end_deflection | 2 4 | 21795 | - | 0.00 | -0.0776% | 1% | ok |
| rigid_end_roll | C3D20R | end_moment | 2 4 | 21795 | - | -0.00 | -0.305% | 1% | ok |
| rigid_end_roll | C3D20R | end_shortening | 2 4 | 21795 | - | 0.00 | -0.136% | 1% | ok |
| rigid_end_roll | C3D10 | end_deflection | 1 2 4 | 39123 | - | -0.00 | -0.0776% | 1% | ok |
| rigid_end_roll | C3D10 | end_moment | 1 2 4 | 39123 | - | -0.01 | -0.305% | 1% | ok |
| rigid_end_roll | C3D10 | end_shortening | 1 2 4 | 39123 | - | 0.01 | -0.136% | 1% | ok |
| rigid_end_roll | C3D15 | end_deflection | 1 2 4 | 26595 | - | -0.01 | -0.0776% | 1% | ok |
| rigid_end_roll | C3D15 | end_moment | 1 2 4 | 26595 | - | -0.01 | -0.305% | 1% | ok |
| rigid_end_roll | C3D15 | end_shortening | 1 2 4 | 26595 | - | 0.01 | -0.136% | 1% | ok |
| rotating_bar | C3D8 | root_stress | 2 4 8 16 | 56355 | 1.0 | 1.60 | -0.0121% | 1% | ok |
| rotating_bar | C3D8 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | exact | -2.19e-06% | 1% | ok |
| rotating_bar | C3D8R | root_stress | 2 4 8 16 | 56355 | 1.0 | 2.00 | -0.012% | 1% | ok |
| rotating_bar | C3D8R | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 2.00 | -0.00611% | 1% | ok |
| rotating_bar | C3D20 | root_stress | 1 2 4 8 | 30051 | 2.0 | 1.88 | +0.0181% | 1% | ok |
| rotating_bar | C3D20 | tip_displacement | 1 2 4 8 | 30051 | 3.0 | exact | -2.19e-06% | 1% | ok |
| rotating_bar | C3D20R | root_stress | 2 4 8 | 30051 | 2.0 | 2.32 | +0.0123% | 1% | ok |
| rotating_bar | C3D20R | tip_displacement | 2 4 8 | 30051 | 3.0 | exact | -2.19e-06% | 1% | ok |
| rotating_bar | C3D4 | root_stress | 2 4 8 16 | 56355 | 1.0 | 2.09 | -0.0115% | 1% | ok |
| rotating_bar | C3D4 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 2.01 | -0.00311% | 1% | ok |
| rotating_bar | C3D10 | root_stress | 1 2 4 8 | 56355 | 2.0 | 1.98 | +0.0142% | 1% | ok |
| rotating_bar | C3D10 | tip_displacement | 1 2 4 8 | 56355 | 3.0 | 3.14 | +3.55e-05% | 1% | ok |
| rotating_bar | C3D6 | root_stress | 2 4 8 16 | 56355 | 1.0 | 2.00 | -0.0109% | 1% | ok |
| rotating_bar | C3D6 | tip_displacement | 2 4 8 16 | 56355 | 2.0 | 2.01 | -0.0041% | 1% | ok |
| rotating_bar | C3D15 | root_stress | 1 2 4 8 | 36963 | 2.0 | 2.02 | +0.0147% | 1% | ok |
| rotating_bar | C3D15 | tip_displacement | 1 2 4 8 | 36963 | 3.0 | 2.93 | +3.46e-05% | 1% | ok |
| rotating_disk | C3D8 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 0.98 | +0.237% | 1% | ok |
| rotating_disk | C3D8 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.00136% | 1% | ok |
| rotating_disk | C3D8 | midwall_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.68 | -0.015% | 1% | ok |
| rotating_disk | C3D8R | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.00 | -0.437% | 1% | ok |
| rotating_disk | C3D8R | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.000732% | 1% | ok |
| rotating_disk | C3D8R | midwall_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 2.00 | -0.00719% | 1% | ok |
| rotating_disk | C3D20 | bore_hoop_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.83 | +0.0185% | 1% | ok |
| rotating_disk | C3D20 | bore_radial_displacement | 2 4 8 16 32 | 44457 | 3.0 | 3.97 | -4.17e-06% | 1% | ok |
| rotating_disk | C3D20 | midwall_radial_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.99 | +0.0855% | 1% | ok |
| rotating_disk | C3D20R | bore_hoop_stress | 2 4 8 16 32 | 44457 | 2.0 | 1.69 | -0.0209% | 1% | waived |
| rotating_disk | C3D20R | bore_radial_displacement | 2 4 8 16 32 | 44457 | 3.0 | 4.14 | -2.64e-06% | 1% | ok |
| rotating_disk | C3D20R | midwall_radial_stress | 2 4 8 16 32 | 44457 | 2.0 | 2.12 | +0.0344% | 1% | ok |
| rotating_disk | C3D4 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.00 | -0.203% | 1% | ok |
| rotating_disk | C3D4 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.00366% | 1% | ok |
| rotating_disk | C3D4 | midwall_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.96 | +0.00128% | 1% | ok |
| rotating_disk | C3D10 | bore_hoop_stress | 2 4 8 16 32 | 75465 | 2.0 | 1.85 | -0.00836% | 1% | ok |
| rotating_disk | C3D10 | bore_radial_displacement | 2 4 8 16 32 | 75465 | 3.0 | 2.95 | -4.41e-05% | 1% | ok |
| rotating_disk | C3D10 | midwall_radial_stress | 2 4 8 16 32 | 75465 | 2.0 | 2.02 | +0.0389% | 1% | ok |
| rotating_disk | C3D6 | bore_hoop_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 1.00 | -0.209% | 1% | ok |
| rotating_disk | C3D6 | bore_radial_displacement | 4 8 16 32 64 128 | 198918 | 2.0 | 2.00 | -0.00369% | 1% | ok |
| rotating_disk | C3D6 | midwall_radial_stress | 4 8 16 32 64 128 | 198918 | 1.0 | 2.00 | +0.00101% | 1% | ok |
| rotating_disk | C3D15 | bore_hoop_stress | 2 4 8 16 32 | 56745 | 2.0 | 1.82 | -0.00963% | 1% | ok |
| rotating_disk | C3D15 | bore_radial_displacement | 2 4 8 16 32 | 56745 | 3.0 | 3.09 | -2.34e-05% | 1% | ok |
| rotating_disk | C3D15 | midwall_radial_stress | 2 4 8 16 32 | 56745 | 2.0 | 2.01 | +0.0389% | 1% | ok |
| scordelis_lo_roof | S4 | edge_deflection | 4 8 16 32 64 | 25350 | - | 0.33 | -0.312% | - | reported |
| scordelis_lo_roof | S4R | edge_deflection | 4 8 16 32 64 | 25350 | - | 0.42 | +38.3% | - | reported |
| scordelis_lo_roof | S8 | edge_deflection | 2 4 8 16 32 | 19206 | - | 0.78 | -0.29% | - | reported |
| scordelis_lo_roof | S8R | edge_deflection | 2 4 8 16 32 | 19206 | - | -0.00 | -0.161% | - | reported |
| scordelis_lo_roof | S3 | edge_deflection | 4 8 16 32 64 | 25350 | - | 1.00 | -29.1% | - | reported |
| scordelis_lo_roof | S6 | edge_deflection | 2 4 8 16 32 | 25350 | - | 1.14 | -0.235% | - | reported |
| tied_cylinders | C3D8 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 0.98 | +0.457% | 1% | ok |
| tied_cylinders | C3D8 | interface_radial_stress | 4 8 16 32 64 | 225420 | - | 1.01 | -2.12% | 1% | waived |
| tied_cylinders | C3D8 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.87 | -0.00203% | 1% | ok |
| tied_cylinders | C3D8R | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 0.99 | -0.622% | 1% | ok |
| tied_cylinders | C3D8R | interface_radial_stress | 4 8 16 32 64 | 225420 | - | 1.00 | -1.2% | 1% | waived |
| tied_cylinders | C3D8R | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.71 | -0.00138% | 1% | ok |
| tied_cylinders | C3D20 | bore_hoop_stress | 4 8 16 | 51042 | - | 1.83 | +0.0299% | 1% | ok |
| tied_cylinders | C3D20 | interface_radial_stress | 4 8 16 | 51042 | - | -0.82 | -0.763% | 1% | ok |
| tied_cylinders | C3D20 | outer_radial_displacement | 4 8 16 | 51042 | - | 1.00 | -0.00206% | 1% | ok |
| tied_cylinders | C3D20R | bore_hoop_stress | 4 8 16 | 51042 | - | 1.82 | -0.0333% | 1% | ok |
| tied_cylinders | C3D20R | interface_radial_stress | 4 8 16 | 51042 | - | 2.82 | -0.00206% | 1% | ok |
| tied_cylinders | C3D20R | outer_radial_displacement | 4 8 16 | 51042 | - | 1.00 | -0.00254% | 1% | ok |
| tied_cylinders | C3D4 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 1.00 | -0.255% | 1% | ok |
| tied_cylinders | C3D4 | interface_radial_stress | 4 8 16 32 64 | 225420 | - | 1.00 | -1.53% | 1% | waived |
| tied_cylinders | C3D4 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.95 | -0.00393% | 1% | ok |
| tied_cylinders | C3D10 | bore_hoop_stress | 4 8 16 | 86130 | - | 1.95 | -0.0129% | 1% | ok |
| tied_cylinders | C3D10 | interface_radial_stress | 4 8 16 | 86130 | - | 0.82 | +0.103% | 1% | ok |
| tied_cylinders | C3D10 | outer_radial_displacement | 4 8 16 | 86130 | - | 0.99 | -0.00158% | 1% | ok |
| tied_cylinders | C3D6 | bore_hoop_stress | 4 8 16 32 64 | 225420 | - | 0.99 | -0.259% | 1% | ok |
| tied_cylinders | C3D6 | interface_radial_stress | 4 8 16 32 64 | 225420 | - | 1.00 | -1.5% | 1% | waived |
| tied_cylinders | C3D6 | outer_radial_displacement | 4 8 16 32 64 | 225420 | - | 1.95 | -0.00394% | 1% | ok |
| tied_cylinders | C3D15 | bore_hoop_stress | 4 8 16 | 64866 | - | 1.91 | -0.016% | 1% | ok |
| tied_cylinders | C3D15 | interface_radial_stress | 4 8 16 | 64866 | - | 0.80 | +0.13% | 1% | ok |
| tied_cylinders | C3D15 | outer_radial_displacement | 4 8 16 | 64866 | - | 0.99 | -0.00182% | 1% | ok |
| torsion | C3D8 | max_shear_stress | 4 8 16 32 64 128 | 99846 | 1.0 | 1.75 | -0.00757% | 1% | ok |
| torsion | C3D8 | torque | 4 8 16 32 64 128 | 99846 | 2.0 | 2.00 | +0.00537% | 1% | ok |
| torsion | C3D8R | max_shear_stress | 4 8 16 32 64 128 | 99846 | 1.0 | 0.99 | -1.15% | 1% | waived |
| torsion | C3D8R | torque | 4 8 16 32 64 128 | 99846 | 2.0 | 2.00 | +0.00392% | 1% | ok |
| torsion | C3D20 | max_shear_stress | 2 4 8 16 32 | 22473 | 2.0 | 2.12 | +0.0366% | 1% | ok |
| torsion | C3D20 | torque | 2 4 8 16 32 | 22473 | 3.0 | 3.75 | +4.96e-05% | 1% | ok |
| torsion | C3D20R | max_shear_stress | 2 4 8 16 32 | 22473 | 2.0 | 4.22 | -0.00372% | 1% | ok |
| torsion | C3D20R | torque | 2 4 8 16 32 | 22473 | 3.0 | 4.01 | +8.85e-06% | 1% | ok |
| torsion | C3D4 | max_shear_stress | 4 8 16 32 64 128 | 99846 | 1.0 | 1.01 | -0.292% | 1% | ok |
| torsion | C3D4 | torque | 4 8 16 32 64 128 | 99846 | 2.0 | 2.00 | +0.038% | 1% | ok |
| torsion | C3D10 | max_shear_stress | 2 4 8 16 32 | 38025 | 2.0 | 2.01 | +0.00984% | 1% | ok |
| torsion | C3D10 | torque | 2 4 8 16 32 | 38025 | 3.0 | 3.72 | +0.000171% | 1% | ok |
| torsion | C3D6 | max_shear_stress | 4 8 16 32 64 128 | 99846 | 1.0 | 1.00 | -0.901% | 1% | ok |
| torsion | C3D6 | torque | 4 8 16 32 64 128 | 99846 | 2.0 | 2.00 | +0.00427% | 1% | ok |
| torsion | C3D15 | max_shear_stress | 2 4 8 16 32 | 28617 | 2.0 | 3.19 | -0.000974% | 1% | ok |
| torsion | C3D15 | torque | 2 4 8 16 32 | 28617 | 3.0 | 3.73 | +0.000189% | 1% | ok |

934 benchmark/element/quantity series: 681 ok, 87 waived, 166 reported, 0 failed.

### Waivers

- **cantilever C3D8R root_stress** (finest error +6.59%, rate 0.95): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the root top fibre is the stress at (h/2, H/2-h/2): a first-order offset of about h/H (6.6% at n=16; rate 1 as expected)
- **cantilever C3D4 root_stress** (finest error +2.09%, rate 1.68): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **cantilever C3D4 tip_deflection** (finest error -1.32%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **cantilever C3D6 root_stress** (finest error +2.05%, rate 1.68): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **cantilever C3D6 tip_deflection** (finest error -1.33%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **cantilever_sections C3D8R cut_bending_moment** (finest error -1.24%, rate 1.92): one integration point copied to all 8 nodes: the section moment integrates the extrapolated nodal sxx over the cut; the error falls by 4 per level (rate 2) to 1.24% at n=16 (70k DOF, the finest linear level), 1% needs n of about 18. The shear force meets both criteria
- **cantilever_sections C3D4 cut_bending_moment** (finest error -2.32%, rate 1.90): linear tetrahedra lock in bending (shear locking): the section moment integrates the extrapolated nodal sxx over the cut; the error falls by 4 per level (rate 2) to 2.32% at n=16 (70k DOF, the finest linear level), 1% needs n of about 25. The shear force meets both criteria
- **cantilever_sections C3D6 cut_bending_moment** (finest error -2.46%, rate 1.91): linear wedges lock in bending (shear locking): the section moment integrates the extrapolated nodal sxx over the cut; the error falls by 4 per level (rate 2) to 2.46% at n=16 (70k DOF, the finest linear level), 1% needs n of about 26. The shear force meets both criteria
- **concentric_cylinders C3D8 contact_pressure** (finest error +227%, rate 1.09): linear C3D8: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 227% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders C3D8R contact_pressure** (finest error +189%, rate 1.44): linear C3D8R: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 188% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders C3D4 contact_pressure** (finest error +230%, rate 1.19): linear C3D4: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 230% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders C3D6 contact_pressure** (finest error +227%, rate 1.24): linear C3D6: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 227% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders_outer_slave C3D8 contact_pressure** (finest error +227%, rate 1.09): linear C3D8: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 227% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders_outer_slave C3D8R contact_pressure** (finest error +188%, rate 1.44): linear C3D8R: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 188% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders_outer_slave C3D4 contact_pressure** (finest error +230%, rate 1.19): linear C3D4: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 230% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **concentric_cylinders_outer_slave C3D6 contact_pressure** (finest error +227%, rate 1.24): linear C3D6: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near the corners only. The contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure: their mean is 227% high at n=64 (220k DOF, the finest level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **coupled_cantilever C3D8R root_stress** (finest error +6.59%, rate 0.95): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the root top fibre is the stress at (h/2, H/2-h/2): a first-order offset of about h/H (6.6% at n=16; rate 1 as expected)
- **coupled_cantilever C3D4 root_stress** (finest error +2.09%, rate 1.68): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupled_cantilever C3D4 tip_deflection** (finest error -1.32%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupled_cantilever C3D6 root_stress** (finest error +2.05%, rate 1.68): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupled_cantilever C3D6 tip_deflection** (finest error -1.33%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D8 fibre_stress** (finest error -0.845%, rate 0.55): the error of the nodal stress at the top fibre of the root changes its sign between the levels (+4.7%, -0.7%, -1.2%, -0.8% at n=2, 4, 8, 16), so it has no rate; it meets the 1% limit at n=16. The rotation and the deflection meet both criteria
- **coupling_end_moment C3D8R fibre_stress** (finest error +6%, rate 0.95): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both criteria
- **coupling_end_moment C3D4 end_deflection** (finest error -1.62%, rate 1.91): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D4 end_rotation** (finest error -1.65%, rate 1.91): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D4 fibre_stress** (finest error +1.58%, rate 1.78): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D6 end_deflection** (finest error -1.51%, rate 1.93): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D6 end_rotation** (finest error -1.51%, rate 1.93): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **coupling_end_moment C3D6 fibre_stress** (finest error +1.52%, rate 1.77): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **creep_cylinder C3D8 bore_hoop_stress** (finest error +96.4%, rate 0.92): C3D8: creep flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: st - sr at the bore, which is free of the pressure, meets the limit, and the error of the hoop stress falls with the mesh at the rate given. ccx 2.24 gives the same values, and C3D20R meets the limit
- **creep_cylinder C3D8 outer_hoop_stress** (finest error -7.03%, rate 1.03): C3D8: creep flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: st - sr at the bore, which is free of the pressure, meets the limit, and the error of the hoop stress falls with the mesh at the rate given. ccx 2.24 gives the same values, and C3D20R meets the limit
- **creep_cylinder C3D20 bore_hoop_stress** (finest error +5.64%, rate 1.85): C3D20: creep flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: st - sr at the bore, which is free of the pressure, meets the limit, and the error of the hoop stress falls with the mesh at the rate given. ccx 2.24 gives the same values, and C3D20R meets the limit
- **creep_cylinder C3D4 bore_hoop_stress** (finest error +22.9%, rate 0.80): C3D4: creep flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: st - sr at the bore, which is free of the pressure, meets the limit, and the error of the hoop stress falls with the mesh at the rate given. ccx 2.24 gives the same values, and C3D20R meets the limit
- **creep_cylinder C3D6 bore_hoop_stress** (finest error +32.3%, rate 0.80): C3D6: creep flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: st - sr at the bore, which is free of the pressure, meets the limit, and the error of the hoop stress falls with the mesh at the rate given. ccx 2.24 gives the same values, and C3D20R meets the limit
- **distributing_end_moment C3D8 fibre_stress** (finest error -0.845%, rate 0.55): the error of the nodal stress at the top fibre of the root changes its sign between the levels (+4.7%, -0.7%, -1.2%, -0.8% at n=2, 4, 8, 16), so it has no rate; it meets the 1% limit at n=16. The rotation and the deflection meet both criteria
- **distributing_end_moment C3D8R fibre_stress** (finest error +6%, rate 0.95): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both criteria
- **distributing_end_moment C3D4 fibre_stress** (finest error +1.58%, rate 1.78): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **distributing_end_moment C3D4 section_deflection** (finest error -1.61%, rate 1.91): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **distributing_end_moment C3D4 section_rotation** (finest error -1.63%, rate 1.91): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **distributing_end_moment C3D6 fibre_stress** (finest error +1.52%, rate 1.77): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **distributing_end_moment C3D6 section_deflection** (finest error -1.5%, rate 1.93): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **distributing_end_moment C3D6 section_rotation** (finest error -1.49%, rate 1.93): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **gravity_bar C3D8 support_stress** (finest error -1.06%, rate 1.00): first-order nodal stress on the supported face, error 0.169/n exactly halving: 1.06% at n=16, below 1% from n=17
- **gravity_bar C3D8 tip_displacement** (finest error -0.0156%, rate 1.58): pre-asymptotic at a section corner: successive rates 1.10, 1.42, 1.58 rising toward 2; error already 0.016% at n=16
- **hertz C3D8 contact_radius** (finest error +5.72%, rate 4.04): linear C3D8: both quantities are read from the nodal stress on the contact surface, a first-order value that scatters from node to node where the two meshes do not match; the radius is +1.2, +18.9, +5.7% off at n=8, 12, 16 without settling (30k DOF, the finest level). ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **hertz C3D8 peak_pressure** (finest error +5.32%, rate -0.64): linear C3D8: both quantities are read from the nodal stress on the contact surface, a first-order value that scatters from node to node where the two meshes do not match; the peak pressure stays +5.8, +4.4, +5.3% high at n=8, 12, 16 (30k DOF, the finest level). ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **hertz C3D4 contact_radius** (finest error -13.9%, rate 1.06): linear C3D4: both quantities are read from the nodal stress on the contact surface, a first-order value that scatters from node to node where the two meshes do not match; the radius is -28.5, -19.0, -13.9% off at n=8, 12, 16 (rate about 1) (30k DOF, the finest level). ccx 2.24 gives the same values, and the quadratic elements meet the limit
- **kirsch C3D8R hoop_stress_at_0** (finest error +2.67%, rate 0.98): linear C3D8R: the hoop stress on the hole is a first-order nodal value at one node of a field that falls from 3 S to -S along a quarter of the hole; the error halves every level (rate 0.98) to 2.67% at n=128 (200k DOF, the finest level), 1% needs n of about 340. u_r at the hole meets both criteria
- **kirsch C3D8R hoop_stress_at_90** (finest error -1.25%, rate 0.98): linear C3D8R: the hoop stress on the hole is a first-order nodal value at one node of a field that falls from 3 S to -S along a quarter of the hole; the error halves every level (rate 0.98) to 1.25% at n=128 (200k DOF, the finest level), 1% needs n of about 160. u_r at the hole meets both criteria
- **kirsch C3D4 hoop_stress_at_0** (finest error +2.32%, rate 1.02): linear C3D4: the hoop stress on the hole is a first-order nodal value at one node of a field that falls from 3 S to -S along a quarter of the hole; the error halves every level (rate 1.02) to 2.32% at n=128 (200k DOF, the finest level), 1% needs n of about 300. u_r at the hole meets both criteria
- **kirsch C3D4 hoop_stress_at_90** (finest error +0.105%, rate 0.54): pre-asymptotic at one node: the error changes sign, -17.5, -5.5, -1.0, +0.04, +0.15, +0.11% at n=4..128, so the last two levels give rate 0.54; it is 0.11% at n=128
- **kirsch C3D6 hoop_stress_at_0** (finest error +2.28%, rate 1.02): linear C3D6: the hoop stress on the hole is a first-order nodal value at one node of a field that falls from 3 S to -S along a quarter of the hole; the error halves every level (rate 1.02) to 2.28% at n=128 (200k DOF, the finest level), 1% needs n of about 290. u_r at the hole meets both criteria
- **lame C3D8 bore_radial_stress** (finest error +1.81%, rate 0.99): linear C3D8: the radial stress at the loaded bore is a first-order nodal value of a field with gradient 2B/a^3 = 2.7 p per unit radius; the error halves every level (rate 1.0) to 1.81% at n=128 (200k DOF, the finest level), 1% needs n of about 230. Hoop stress and u_r at the same nodes meet both criteria
- **lame C3D8R bore_radial_stress** (finest error +1.04%, rate 0.99): linear C3D8R: the radial stress at the loaded bore is a first-order nodal value of a field with gradient 2B/a^3 = 2.7 p per unit radius; the error halves every level (rate 1.0) to 1.04% at n=128 (200k DOF, the finest level), 1% needs n of about 135. Hoop stress and u_r at the same nodes meet both criteria
- **lame C3D4 bore_radial_stress** (finest error +1.17%, rate 1.00): linear C3D4: the radial stress at the loaded bore is a first-order nodal value of a field with gradient 2B/a^3 = 2.7 p per unit radius; the error halves every level (rate 1.0) to 1.17% at n=128 (200k DOF, the finest level), 1% needs n of about 150. Hoop stress and u_r at the same nodes meet both criteria
- **lame C3D6 bore_radial_stress** (finest error +1.3%, rate 1.00): linear C3D6: the radial stress at the loaded bore is a first-order nodal value of a field with gradient 2B/a^3 = 2.7 p per unit radius; the error halves every level (rate 1.0) to 1.30% at n=128 (200k DOF, the finest level), 1% needs n of about 170. Hoop stress and u_r at the same nodes meet both criteria
- **lame_sphere C3D8 bore_hoop_stress** (finest error +5.27%, rate 0.91): linear C3D8: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.91) to 5.27% at n=32 (108k DOF, the finest level), 1% needs n of about 170. u_r at the same nodes meets both criteria
- **lame_sphere C3D8 bore_radial_stress** (finest error +9.06%, rate 0.95): linear C3D8: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.95) to 9.06% at n=32 (108k DOF, the finest level), 1% needs n of about 290. u_r at the same nodes meets both criteria
- **lame_sphere C3D8R bore_hoop_stress** (finest error -3.64%, rate 0.96): linear C3D8R: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.96) to 3.64% at n=32 (108k DOF, the finest level), 1% needs n of about 120. u_r at the same nodes meets both criteria
- **lame_sphere C3D8R bore_radial_stress** (finest error +5.22%, rate 0.96): linear C3D8R: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.96) to 5.22% at n=32 (108k DOF, the finest level), 1% needs n of about 170. u_r at the same nodes meets both criteria
- **lame_sphere C3D4 bore_radial_stress** (finest error +6.57%, rate 0.97): linear C3D4: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.97) to 6.57% at n=32 (108k DOF, the finest level), 1% needs n of about 210. u_r at the same nodes meets both criteria
- **lame_sphere C3D6 bore_hoop_stress** (finest error -1.56%, rate 0.91): linear C3D6: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.91) to 1.56% at n=32 (108k DOF, the finest level), 1% needs n of about 50. u_r at the same nodes meets both criteria
- **lame_sphere C3D6 bore_radial_stress** (finest error +6.12%, rate 0.97): linear C3D6: the stress at the loaded bore is a first-order nodal value of a field with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves every level (rate 0.97) to 6.12% at n=32 (108k DOF, the finest level), 1% needs n of about 200. u_r at the same nodes meets both criteria
- **mean_rotation_bending C3D4 section_rotation** (finest error -1.35%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **mean_rotation_bending C3D6 section_rotation** (finest error -1.35%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **nafems_le10 C3D4 syy_at_D** (finest error +2.3%, rate 1.79): linear tetrahedra in plate bending (constant strain through each element, shear locking): error +48.7, +23.3, +7.9, +2.3% at n=2..16 with the rate rising to 1.8; under 2% needs n=32 (~620k DOF), beyond the finest linear level (82k DOF)
- **nafems_r0031_1 C3D4 szx_shear_span** (finest error +14.7%, rate 1.03): linear tetrahedra: the interlaminar shear stress on the interface is a first-order nodal value of a stress that rises from zero at the bottom face to 4.1 MPa across the 0.1 mm of the first ply; the magnitude is 54.0, 30.1, 14.7% low at n=2, 4, 8 (rate 1.03; 177k DOF, the finest level), 5% needs n of about 24. sxx and uz meet the limit
- **nafems_r0031_1 C3D6 szx_shear_span** (finest error +5.25%, rate 0.72): linear wedges: the interlaminar shear stress on the interface is a first-order nodal value of a stress that rises from zero at the bottom face to 4.1 MPa across the 0.1 mm of the first ply; the magnitude is 16.8, 8.7, 5.25% low at n=2, 4, 8 (rate 0.72; 177k DOF, the finest level), 5% needs n of about 9. sxx and uz meet the limit
- **plastic_sphere C3D8 bore_hoop_stress** (finest error +161%, rate 0.83): C3D8: plastic flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the error is one of the pressure alone, and it is measured against Y - p = -0.27 Y. ccx 2.24 gives the same values, and C3D20R meets the limit
- **plastic_sphere C3D8R bore_hoop_stress** (finest error +24.3%, rate 1.04): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the bore is the stress half an element inside the wall, where the radial stress has risen by Y h / r: a first-order offset that halves every level, measured against Y - p = -0.27 Y
- **plastic_sphere C3D20 bore_hoop_stress** (finest error +22.6%, rate 1.69): C3D20: plastic flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the error is one of the pressure alone, and it is measured against Y - p = -0.27 Y. ccx 2.24 gives the same values, and C3D20R meets the limit
- **plastic_sphere C3D4 bore_hoop_stress** (finest error +65.2%, rate 0.73): C3D4: plastic flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the error is one of the pressure alone, and it is measured against Y - p = -0.27 Y. ccx 2.24 gives the same values, and C3D20R meets the limit
- **plastic_sphere C3D10 bore_hoop_stress** (finest error +5.75%, rate 1.41): C3D10: plastic flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the error is one of the pressure alone, and it is measured against Y - p = -0.27 Y. ccx 2.24 gives the same values, and C3D20R meets the limit
- **plastic_sphere C3D6 bore_hoop_stress** (finest error +53.3%, rate 0.80): C3D6: plastic flow keeps the volume, which the element cannot follow at every integration point (volumetric locking). It answers with a pressure that alternates from point to point, and the extrapolation to a surface node, with elements on one side only, keeps it: the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the error is one of the pressure alone, and it is measured against Y - p = -0.27 Y. ccx 2.24 gives the same values, and C3D20R meets the limit
- **rigid_end_moment C3D8R fibre_stress** (finest error +6.02%, rate 0.95): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both criteria
- **rigid_end_moment C3D4 end_deflection** (finest error -1.35%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rigid_end_moment C3D4 end_rotation** (finest error -1.35%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rigid_end_moment C3D4 fibre_stress** (finest error +1.39%, rate 1.94): linear tetrahedra: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rigid_end_moment C3D6 end_deflection** (finest error -1.35%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rigid_end_moment C3D6 end_rotation** (finest error -1.35%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rigid_end_moment C3D6 fibre_stress** (finest error +1.35%, rate 1.94): linear wedges: constant strain in the bending plane locks in bending (shear locking); converges at the expected rate but reaches 1% only beyond n=16 (70k DOF, the finest linear level)
- **rotating_disk C3D20R bore_hoop_stress** (finest error -0.0209%, rate 1.69): pre-asymptotic at the bore: successive rates 1.30, 1.63, 1.76, 1.69. The last one dips because ccx's 4-digit a8 extrapolation literals (2.549, -0.683, 0.183, -0.04904; each row sums to 0.99996) put every nodal stress 4e-5 low, a fifth of the 0.021% error left at n=32. With unrounded literals the rates are 1.31, 1.64, 1.82, 1.91 rising toward 2 and the error at n=32 is 0.017%
- **tied_cylinders C3D8 interface_radial_stress** (finest error -2.12%, rate 1.01): linear C3D8: the radial stress at the tied interface is a first-order nodal value of a stress with the gradient 2 B / b^3 = 0.8 p per unit radius; the error halves every level (rate 1.01) to 2.12% at n=64 (the finest level), 1% needs n of about 140. ccx 2.24 gives the same values; the hoop stress at the bore and the displacement of the outer surface meet the limit
- **tied_cylinders C3D8R interface_radial_stress** (finest error -1.2%, rate 1.00): linear C3D8R: the radial stress at the tied interface is a first-order nodal value of a stress with the gradient 2 B / b^3 = 0.8 p per unit radius; the error halves every level (rate 1.00) to 1.20% at n=64 (the finest level), 1% needs n of about 80. ccx 2.24 gives the same values; the hoop stress at the bore and the displacement of the outer surface meet the limit
- **tied_cylinders C3D4 interface_radial_stress** (finest error -1.53%, rate 1.00): linear C3D4: the radial stress at the tied interface is a first-order nodal value of a stress with the gradient 2 B / b^3 = 0.8 p per unit radius; the error halves every level (rate 1.00) to 1.53% at n=64 (the finest level), 1% needs n of about 100. ccx 2.24 gives the same values; the hoop stress at the bore and the displacement of the outer surface meet the limit
- **tied_cylinders C3D6 interface_radial_stress** (finest error -1.5%, rate 1.00): linear C3D6: the radial stress at the tied interface is a first-order nodal value of a stress with the gradient 2 B / b^3 = 0.8 p per unit radius; the error halves every level (rate 1.00) to 1.50% at n=64 (the finest level), 1% needs n of about 100. ccx 2.24 gives the same values; the hoop stress at the bore and the displacement of the outer surface meet the limit
- **torsion C3D8R max_shear_stress** (finest error -1.15%, rate 0.99): one integration point at the element centre and ccx copies it to all 8 nodes, so the nodal stress at the middle of a side is the stress half an element inside the section: the error halves every level (rate 0.99) to 1.15% at n=128 (100k DOF, the finest level), 1% needs n of about 150. The torque meets both criteria

### Differences from the closed form that ccx 2.24 shares on every mesh

- **creep_relaxation**: the error is the one of the time integration, the same on every mesh: ccx integrates the creep law implicitly, first order in the increment, in increments sized by CETOL. It falls with the square root of CETOL: 0.85% at 1e-6, 0.26% at 1e-7 and 0.08% at the 1e-8 of the deck.
- **cyclic_bar_combined**: the steps run under NLGEOM, because without it ccx 2.24 moves the back stress against the plastic flow and has no Bauschinger effect (docs/ccx-notes.toml, *PLASTIC). The law is then multiplicative plasticity with a neo-Hookean elastic part, and the closed form is the small-strain one, taken at the logarithmic strain and the Cauchy stress: the two differ by terms of the order of the strain (0.3%), which leaves 0.03% to 0.05% on every mesh.
- **cyclic_bar_kinematic**: the steps run under NLGEOM, because without it ccx 2.24 moves the back stress against the plastic flow and has no Bauschinger effect (docs/ccx-notes.toml, *PLASTIC). The law is then multiplicative plasticity with a neo-Hookean elastic part, and the closed form is the small-strain one, taken at the logarithmic strain and the Cauchy stress: the two differ by terms of the order of the strain (0.3%), which leaves 0.03% to 0.05% on every mesh.
- **hyperelastic_neo_hooke**: the state is homogeneous, so every mesh has the error of the output alone: up to 0.004% on the elements whose nodal stress ccx extrapolates from the integration points with literals of 4 to 5 digits (C3D8, C3D20, C3D20R, C3D10, C3D15), and print precision on those with one point or a constant stress (C3D8R, C3D4, C3D6).
- **hyperelastic_ogden**: the state is homogeneous, so every mesh has the error of the output alone: up to 0.004% on the elements whose nodal stress ccx extrapolates from the integration points with literals of 4 to 5 digits (C3D8, C3D20, C3D20R, C3D10, C3D15), and print precision on those with one point or a constant stress (C3D8R, C3D4, C3D6).
- **hyperfoam**: the state is homogeneous, so every mesh has the error of the output alone: up to 0.004% on the elements whose nodal stress ccx extrapolates from the integration points with literals of 4 to 5 digits (C3D8, C3D20, C3D20R, C3D10, C3D15), and print precision on those with one point or a constant stress (C3D8R, C3D4, C3D6).

### Convergence plots

![model of cantilever](plots/model_cantilever.png) ![deformation of cantilever](plots/deform_cantilever.gif) ![mesh refinement of cantilever](plots/refine_cantilever.gif)

*Model: C3D8, level 4, 525 nodes, 320 elements, 1575 DOF.*

![convergence of cantilever](plots/convergence_cantilever.png)

![convergence of cantilever_beam](plots/convergence_cantilever_beam.png)

![deformation of cantilever_circle](plots/deform_cantilever_circle.gif)

![convergence of cantilever_circle](plots/convergence_cantilever_circle.png)

![convergence of cantilever_sections](plots/convergence_cantilever_sections.png)

![convergence of concentric_cylinders](plots/convergence_concentric_cylinders.png)

![convergence of concentric_cylinders_outer_slave](plots/convergence_concentric_cylinders_outer_slave.png)

![convergence of cooks_membrane](plots/convergence_cooks_membrane.png)

![convergence of cooks_membrane_plane_stress](plots/convergence_cooks_membrane_plane_stress.png)

![convergence of coupled_cantilever](plots/convergence_coupled_cantilever.png)

![convergence of coupling_end_moment](plots/convergence_coupling_end_moment.png)

![model of creep_cylinder](plots/model_creep_cylinder.png) ![deformation of creep_cylinder](plots/deform_creep_cylinder.gif) ![mesh refinement of creep_cylinder](plots/refine_creep_cylinder.gif)

*Model: C3D8, level 8, 306 nodes, 128 elements, 918 DOF.*

![convergence of creep_cylinder](plots/convergence_creep_cylinder.png)

![convergence of creep_relaxation](plots/convergence_creep_relaxation.png)

![convergence of cyclic_bar_combined](plots/convergence_cyclic_bar_combined.png)

![convergence of cyclic_bar_kinematic](plots/convergence_cyclic_bar_kinematic.png)

![convergence of distributing_end_moment](plots/convergence_distributing_end_moment.png)

![convergence of elastica_cantilever](plots/convergence_elastica_cantilever.png)

![model of gravity_bar](plots/model_gravity_bar.png) ![deformation of gravity_bar](plots/deform_gravity_bar.gif) ![mesh refinement of gravity_bar](plots/refine_gravity_bar.gif)

*Model: C3D8, level 4, 425 nodes, 256 elements, 1275 DOF; gravity 9810 along -x.*

![convergence of gravity_bar](plots/convergence_gravity_bar.png)

![convergence of hertz](plots/convergence_hertz.png)

![convergence of hyperelastic_neo_hooke](plots/convergence_hyperelastic_neo_hooke.png)

![convergence of hyperelastic_ogden](plots/convergence_hyperelastic_ogden.png)

![convergence of hyperfoam](plots/convergence_hyperfoam.png)

![convergence of inflated_cylinder](plots/convergence_inflated_cylinder.png)

![model of kirsch](plots/model_kirsch.png) ![deformation of kirsch](plots/deform_kirsch.gif) ![mesh refinement of kirsch](plots/refine_kirsch.gif)

*Model: C3D8, level 8, 306 nodes, 128 elements, 918 DOF.*

![convergence of kirsch](plots/convergence_kirsch.png)

![model of lame](plots/model_lame.png) ![deformation of lame](plots/deform_lame.gif) ![mesh refinement of lame](plots/refine_lame.gif)

*Model: C3D8, level 8, 306 nodes, 128 elements, 918 DOF.*

![convergence of lame](plots/convergence_lame.png)

![convergence of lame_axisymmetric](plots/convergence_lame_axisymmetric.png)

![model of lame_sphere](plots/model_lame_sphere.png) ![deformation of lame_sphere](plots/deform_lame_sphere.gif) ![mesh refinement of lame_sphere](plots/refine_lame_sphere.gif)

*Model: C3D8, level 8, 729 nodes, 512 elements, 2187 DOF.*

![convergence of lame_sphere](plots/convergence_lame_sphere.png)

![convergence of limited_bar](plots/convergence_limited_bar.png)

![convergence of linked_bar](plots/convergence_linked_bar.png)

![convergence of mean_rotation_bending](plots/convergence_mean_rotation_bending.png)

![convergence of mean_rotation_roll](plots/convergence_mean_rotation_roll.png)

![convergence of mohr_coulomb_compression](plots/convergence_mohr_coulomb_compression.png)

![model of nafems_le1](plots/model_nafems_le1.png) ![deformation of nafems_le1](plots/deform_nafems_le1.gif) ![mesh refinement of nafems_le1](plots/refine_nafems_le1.gif)

*Model: C3D8, level 4, 90 nodes, 32 elements, 270 DOF.*

![convergence of nafems_le1](plots/convergence_nafems_le1.png)

![model of nafems_le10](plots/model_nafems_le10.png) ![deformation of nafems_le10](plots/deform_nafems_le10.gif) ![mesh refinement of nafems_le10](plots/refine_nafems_le10.gif)

*Model: C3D8, level 4, 585 nodes, 384 elements, 1755 DOF.*

![convergence of nafems_le10](plots/convergence_nafems_le10.png)

![convergence of nafems_le1_plane_stress](plots/convergence_nafems_le1_plane_stress.png)

![model of nafems_r0031_1](plots/model_nafems_r0031_1.png) ![deformation of nafems_r0031_1](plots/deform_nafems_r0031_1.gif) ![mesh refinement of nafems_r0031_1](plots/refine_nafems_r0031_1.gif)

*Model: C3D8, level 4, 8405 nodes, 6400 elements, 25215 DOF.*

![convergence of nafems_r0031_1](plots/convergence_nafems_r0031_1.png)

![convergence of pinched_cylinder](plots/convergence_pinched_cylinder.png)

![model of plastic_sphere](plots/model_plastic_sphere.png) ![deformation of plastic_sphere](plots/deform_plastic_sphere.gif) ![mesh refinement of plastic_sphere](plots/refine_plastic_sphere.gif)

*Model: C3D8, level 8, 729 nodes, 512 elements, 2187 DOF.*

![convergence of plastic_sphere](plots/convergence_plastic_sphere.png)

![convergence of rigid_end_moment](plots/convergence_rigid_end_moment.png)

![convergence of rigid_end_roll](plots/convergence_rigid_end_roll.png)

![model of rotating_bar](plots/model_rotating_bar.png) ![deformation of rotating_bar](plots/deform_rotating_bar.gif) ![mesh refinement of rotating_bar](plots/refine_rotating_bar.gif)

*Model: C3D8, level 4, 425 nodes, 256 elements, 1275 DOF; rotation omega^2 = 10000 about the z axis.*

![convergence of rotating_bar](plots/convergence_rotating_bar.png)

![model of rotating_disk](plots/model_rotating_disk.png) ![deformation of rotating_disk](plots/deform_rotating_disk.gif) ![mesh refinement of rotating_disk](plots/refine_rotating_disk.gif)

*Model: C3D8, level 8, 306 nodes, 128 elements, 918 DOF; rotation omega^2 = 10000 about the z axis.*

![convergence of rotating_disk](plots/convergence_rotating_disk.png)

![convergence of scordelis_lo_roof](plots/convergence_scordelis_lo_roof.png)

![convergence of tied_cylinders](plots/convergence_tied_cylinders.png)

![model of torsion](plots/model_torsion.png) ![deformation of torsion](plots/deform_torsion.gif) ![mesh refinement of torsion](plots/refine_torsion.gif)

*Model: C3D8, level 8, 162 nodes, 64 elements, 486 DOF.*

![convergence of torsion](plots/convergence_torsion.png)


Back to [the report](REPORT.md).
