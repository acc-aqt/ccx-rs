# ccx-rs v1 benchmark report: Distorted meshes and locking

Part of the [benchmark report](REPORT.md).

## Distorted meshes and locking

The solid-element problems of MacNeal and Harder (A proposed standard set of problems to test finite element accuracy, Finite Elements in Analysis and Design 1, 1985) and Cook's membrane, each on the coarse meshes of its paper (bench/benchmarks.py). Element types the papers do not have split each brick into six tetrahedra or two wedges. The tables give the ratio of the computed displacement to the reference value; a ratio below 1 is a model that is too stiff. A poor ratio is a property of the element on that mesh, shared by ccx 2.24 (its line is under each ccx-rs line), and not a failure: these series have no criterion and the verdict `reported`. `-` = the element does not run on the case. The Scordelis-Lo roof and the pinched cylinder do the same for the shell elements, and the cantilever for the beam elements, on successively finer meshes.

![ratio to the reference](plots/locking_ratios.png)

### MacNeal-Harder straight beam (6 x 1 x 1 cells)

![model of mh_straight_beam_rectangular](plots/model_mh_straight_beam_rectangular.png)

*Model, rectangular: C3D8, level 1, 28 nodes, 6 elements, 84 DOF; step 1 extension, step 2 in_plane_shear, step 3 out_of_plane_shear.*

![model of mh_straight_beam_trapezoidal](plots/model_mh_straight_beam_trapezoidal.png)

*Model, trapezoidal: C3D8, level 1, 28 nodes, 6 elements, 84 DOF; step 1 extension, step 2 in_plane_shear, step 3 out_of_plane_shear.*

![model of mh_straight_beam_parallelogram](plots/model_mh_straight_beam_parallelogram.png)

*Model, parallelogram: C3D8, level 1, 28 nodes, 6 elements, 84 DOF; step 1 extension, step 2 in_plane_shear, step 3 out_of_plane_shear.*

| case | quantity | solver | C3D8 | C3D8I | C3D8R | C3D4 | C3D6 | C3D20 | C3D20R | C3D10 | C3D15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| rectangular | extension | ccx-rs | 0.986 | 0.988 | 0.994 | 0.978 | 0.989 | 0.994 | - | 0.993 | 0.996 |
| rectangular | extension | ccx 2.24 | 0.986 | 0.988 | 0.994 | 0.978 | 0.989 | 0.994 | - | 0.993 | 0.996 |
| rectangular | in_plane_shear | ccx-rs | 0.093 | 0.978 | 0.066 | 0.031 | 0.031 | 0.970 | - | 0.962 | 0.973 |
| rectangular | in_plane_shear | ccx 2.24 | 0.093 | 0.978 | 0.066 | 0.031 | 0.031 | 0.970 | - | 0.962 | 0.973 |
| rectangular | out_of_plane_shear | ccx-rs | 0.025 | 0.973 | 0.066 | 0.009 | 0.136 | 0.961 | - | 0.957 | 0.966 |
| rectangular | out_of_plane_shear | ccx 2.24 | 0.025 | 0.973 | 0.066 | 0.009 | 0.136 | 0.961 | - | 0.957 | 0.966 |
| trapezoidal | extension | ccx-rs | 0.986 | 0.994 | 0.995 | 0.980 | 0.990 | 0.994 | - | 0.994 | 0.997 |
| trapezoidal | extension | ccx 2.24 | 0.986 | 0.994 | 0.995 | 0.980 | 0.990 | 0.994 | - | 0.994 | 0.997 |
| trapezoidal | in_plane_shear | ccx-rs | 0.026 | 0.047 | 0.024 | 0.019 | 0.019 | 0.886 | - | 0.312 | 0.355 |
| trapezoidal | in_plane_shear | ccx 2.24 | 0.026 | 0.047 | 0.024 | 0.019 | 0.019 | 0.886 | - | 0.312 | 0.355 |
| trapezoidal | out_of_plane_shear | ccx-rs | 0.010 | 0.030 | 0.018 | 0.006 | 0.027 | 0.920 | - | 0.373 | 0.582 |
| trapezoidal | out_of_plane_shear | ccx 2.24 | 0.010 | 0.030 | 0.018 | 0.006 | 0.027 | 0.920 | - | 0.373 | 0.582 |
| parallelogram | extension | ccx-rs | 0.986 | 0.994 | 0.995 | 0.977 | 0.988 | 0.994 | - | 0.994 | 0.997 |
| parallelogram | extension | ccx 2.24 | 0.986 | 0.994 | 0.995 | 0.977 | 0.988 | 0.994 | - | 0.994 | 0.997 |
| parallelogram | in_plane_shear | ccx-rs | 0.032 | 0.624 | 0.037 | 0.011 | 0.011 | 0.967 | - | 0.685 | 0.707 |
| parallelogram | in_plane_shear | ccx 2.24 | 0.032 | 0.624 | 0.037 | 0.011 | 0.011 | 0.967 | - | 0.685 | 0.707 |
| parallelogram | out_of_plane_shear | ccx-rs | 0.014 | 0.528 | 0.036 | 0.006 | 0.248 | 0.941 | - | 0.730 | 0.845 |
| parallelogram | out_of_plane_shear | ccx 2.24 | 0.014 | 0.528 | 0.036 | 0.006 | 0.248 | 0.941 | - | 0.730 | 0.845 |

### MacNeal-Harder curved and twisted beam (6 x 1 x 1 and 12 x 2 x 1 cells)

![model of mh_curved_beam](plots/model_mh_curved_beam.png)

*Model, curved: C3D8, level 1, 28 nodes, 6 elements, 84 DOF; step 1 in_plane_shear, step 2 out_of_plane_shear.*

![model of mh_twisted_beam](plots/model_mh_twisted_beam.png)

*Model, twisted: C3D8, level 1, 78 nodes, 24 elements, 234 DOF; step 1 in_plane_shear, step 2 out_of_plane_shear.*

| case | quantity | solver | C3D8 | C3D8I | C3D8R | C3D4 | C3D6 | C3D20 | C3D20R | C3D10 | C3D15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| curved | in_plane_shear | ccx-rs | 0.073 | 0.880 | 0.054 | 0.026 | 0.025 | 0.875 | 1.006 | 0.903 | 0.947 |
| curved | in_plane_shear | ccx 2.24 | 0.073 | 0.880 | 0.054 | 0.026 | 0.025 | 0.875 | 1.006 | 0.903 | 0.947 |
| curved | out_of_plane_shear | ccx-rs | 0.231 | 0.809 | 0.041 | 0.007 | 0.089 | 0.930 | 0.943 | 0.897 | 0.920 |
| curved | out_of_plane_shear | ccx 2.24 | 0.231 | 0.809 | 0.041 | 0.007 | 0.089 | 0.930 | 0.943 | 0.897 | 0.920 |
| twisted | in_plane_shear | ccx-rs | 0.206 | 0.992 | 0.597 | 0.073 | 0.474 | 0.990 | 0.993 | 0.987 | 0.990 |
| twisted | in_plane_shear | ccx 2.24 | 0.206 | 0.992 | 0.597 | 0.073 | 0.474 | 0.990 | 0.993 | 0.987 | 0.990 |
| twisted | out_of_plane_shear | ccx-rs | 0.332 | 0.986 | 0.653 | 0.159 | 0.448 | 0.996 | 0.999 | 0.991 | 0.996 |
| twisted | out_of_plane_shear | ccx 2.24 | 0.332 | 0.986 | 0.653 | 0.159 | 0.448 | 0.996 | 0.999 | 0.991 | 0.996 |

### MacNeal-Harder thick cylinder (5 cells along the radius)

![model of mh_cylinder_nu49](plots/model_mh_cylinder_nu49.png)

*Model, nu = 0.49: C3D8, level 1, 120 nodes, 45 elements, 360 DOF.*

| case | quantity | solver | C3D8 | C3D8I | C3D8R | C3D4 | C3D6 | C3D20 | C3D20R | C3D10 | C3D15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| nu = 0.49 | bore_radial_displacement | ccx-rs | 0.845 | 0.986 | 0.997 | 0.793 | 0.775 | 0.999 | 1.000 | 0.999 | 0.999 |
| nu = 0.49 | bore_radial_displacement | ccx 2.24 | 0.845 | 0.986 | 0.997 | 0.793 | 0.775 | 0.999 | 1.000 | 0.999 | 0.999 |
| nu = 0.499 | bore_radial_displacement | ccx-rs | 0.359 | 0.986 | 0.997 | 0.652 | 0.642 | 0.986 | 1.000 | 0.998 | 0.997 |
| nu = 0.499 | bore_radial_displacement | ccx 2.24 | 0.359 | 0.986 | 0.997 | 0.652 | 0.642 | 0.986 | 1.000 | 0.998 | 0.997 |
| nu = 0.4999 | bore_radial_displacement | ccx-rs | 0.053 | 0.986 | 0.997 | 0.619 | 0.618 | 0.879 | 1.000 | 0.997 | 0.997 |
| nu = 0.4999 | bore_radial_displacement | ccx 2.24 | 0.053 | 0.986 | 0.997 | 0.619 | 0.618 | 0.879 | 1.000 | 0.997 | 0.997 |

### Cook's membrane (n x n cells)

![model of cooks_membrane](plots/model_cooks_membrane.png)

*Model, cooks_membrane: C3D8, level 4, 50 nodes, 16 elements, 150 DOF.*

| case | quantity | solver | C3D8 | C3D8I | C3D8R | C3D4 | C3D6 | C3D20 | C3D20R | C3D10 | C3D15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| n = 2 | tip_deflection | ccx-rs | 0.478 | 0.875 | 0.196 | 0.267 | 0.274 | 0.947 | 0.967 | 0.896 | 0.901 |
| n = 2 | tip_deflection | ccx 2.24 | 0.478 | 0.875 | 0.196 | 0.267 | 0.274 | 0.947 | 0.967 | 0.896 | 0.901 |
| n = 4 | tip_deflection | ccx-rs | 0.742 | 0.959 | 0.288 | 0.435 | 0.443 | 0.989 | 0.990 | 0.978 | 0.979 |
| n = 4 | tip_deflection | ccx 2.24 | 0.742 | 0.959 | 0.288 | 0.435 | 0.443 | 0.989 | 0.990 | 0.978 | 0.979 |
| n = 8 | tip_deflection | ccx-rs | 0.911 | 0.988 | 0.702 | 0.684 | 0.690 | 0.997 | 0.997 | 0.995 | 0.996 |
| n = 8 | tip_deflection | ccx 2.24 | 0.911 | 0.988 | 0.702 | 0.684 | 0.690 | 0.997 | 0.997 | 0.995 | 0.996 |
| n = 16 | tip_deflection | ccx-rs | 0.974 | 0.997 | 0.966 | 0.881 | 0.883 | 0.999 | 0.999 | 0.999 | 0.999 |
| n = 16 | tip_deflection | ccx 2.24 | 0.974 | 0.997 | 0.966 | 0.881 | 0.883 | 0.999 | 0.999 | 0.999 | 0.999 |
| n = 32 | tip_deflection | ccx-rs | 0.993 | 0.999 | 0.997 | 0.965 | 0.965 | 1.000 | 1.000 | 1.000 | 1.000 |
| n = 32 | tip_deflection | ccx 2.24 | 0.993 | 0.999 | 0.997 | 0.965 | 0.965 | 1.000 | 1.000 | 1.000 | 1.000 |

### Cook's membrane with plane stress elements (n x n cells)

| case | quantity | solver | CPS4 | CPS4R | CPS3 | CPS8 | CPS8R | CPS6 |
|---|---|---|---|---|---|---|---|---|
| n = 2 | tip_deflection | ccx-rs | 0.478 | 0.216 | 0.274 | 0.947 | 0.967 | 0.901 |
| n = 2 | tip_deflection | ccx 2.24 | 0.478 | 0.216 | 0.274 | 0.947 | 0.967 | 0.901 |
| n = 4 | tip_deflection | ccx-rs | 0.742 | 0.448 | 0.443 | 0.989 | 0.990 | 0.979 |
| n = 4 | tip_deflection | ccx 2.24 | 0.742 | 0.448 | 0.443 | 0.989 | 0.990 | 0.979 |
| n = 8 | tip_deflection | ccx-rs | 0.911 | 0.885 | 0.690 | 0.997 | 0.997 | 0.996 |
| n = 8 | tip_deflection | ccx 2.24 | 0.911 | 0.885 | 0.690 | 0.997 | 0.997 | 0.996 |
| n = 16 | tip_deflection | ccx-rs | 0.974 | 0.989 | 0.883 | 0.999 | 0.999 | 0.998 |
| n = 16 | tip_deflection | ccx 2.24 | 0.974 | 0.989 | 0.883 | 0.999 | 0.999 | 0.998 |
| n = 32 | tip_deflection | ccx-rs | 0.993 | 0.999 | 0.965 | 1.000 | 1.000 | 1.000 |
| n = 32 | tip_deflection | ccx 2.24 | 0.993 | 0.999 | 0.965 | 1.000 | 1.000 | 1.000 |

### Scordelis-Lo roof with shell elements (n x n cells on a quarter)

| case | quantity | solver | S4 | S4R | S3 | S8 | S8R | S6 |
|---|---|---|---|---|---|---|---|---|
| n = 2 | edge_deflection | ccx-rs | - | - | - | 0.258 | 0.986 | 0.462 |
| n = 2 | edge_deflection | ccx 2.24 | - | - | - | 0.258 | 0.986 | 0.462 |
| n = 4 | edge_deflection | ccx-rs | 0.542 | 0.023 | 0.056 | 0.812 | 1.003 | 0.855 |
| n = 4 | edge_deflection | ccx 2.24 | 0.542 | 0.023 | 0.056 | 0.812 | 1.003 | 0.855 |
| n = 8 | edge_deflection | ccx-rs | 0.949 | 0.071 | 0.101 | 0.981 | 0.999 | 0.977 |
| n = 8 | edge_deflection | ccx 2.24 | 0.949 | 0.071 | 0.101 | 0.981 | 0.999 | 0.977 |
| n = 16 | edge_deflection | ccx-rs | 0.994 | 0.135 | 0.202 | 0.995 | 0.998 | 0.995 |
| n = 16 | edge_deflection | ccx 2.24 | 0.994 | 0.135 | 0.202 | 0.995 | 0.998 | 0.995 |
| n = 32 | edge_deflection | ccx-rs | 0.996 | 0.487 | 0.420 | 0.997 | 0.998 | 0.998 |
| n = 32 | edge_deflection | ccx 2.24 | 0.996 | 0.487 | 0.420 | 0.997 | 0.998 | 0.998 |
| n = 64 | edge_deflection | ccx-rs | 0.997 | 1.383 | 0.709 | - | - | - |
| n = 64 | edge_deflection | ccx 2.24 | 0.997 | 1.383 | 0.709 | - | - | - |

### Pinched cylinder with shell elements (n x n cells on an octant)

| case | quantity | solver | S4 | S4R | S3 | S8 | S8R | S6 |
|---|---|---|---|---|---|---|---|---|
| n = 4 | load_deflection | ccx-rs | - | - | - | 0.140 | 0.870 | 0.361 |
| n = 4 | load_deflection | ccx 2.24 | - | - | - | 0.140 | 0.870 | 0.361 |
| n = 8 | load_deflection | ccx-rs | 0.450 | 0.017 | 0.099 | 0.524 | 0.973 | 0.701 |
| n = 8 | load_deflection | ccx 2.24 | 0.450 | 0.017 | 0.099 | 0.524 | 0.973 | 0.701 |
| n = 16 | load_deflection | ccx-rs | 0.845 | 0.089 | 0.229 | 0.890 | 1.004 | 0.939 |
| n = 16 | load_deflection | ccx 2.24 | 0.845 | 0.089 | 0.229 | 0.890 | 1.004 | 0.939 |
| n = 32 | load_deflection | ccx-rs | 0.973 | 0.367 | 0.458 | 0.993 | 1.014 | 1.005 |
| n = 32 | load_deflection | ccx 2.24 | 0.973 | 0.367 | 0.458 | 0.993 | 1.014 | 1.005 |
| n = 64 | load_deflection | ccx-rs | 1.003 | 0.939 | 0.696 | - | - | - |
| n = 64 | load_deflection | ccx 2.24 | 1.003 | 0.939 | 0.696 | - | - | - |

### Cantilever with beam elements (5n elements along the length)

| case | quantity | solver | B31 | B31R | B32 | B32R |
|---|---|---|---|---|---|---|
| n = 1 | tip_deflection | ccx-rs | - | - | 0.997 | 0.998 |
| n = 1 | tip_deflection | ccx 2.24 | - | - | 0.997 | 0.998 |
| n = 2 | tip_deflection | ccx-rs | 0.994 | 5.431 | 0.999 | 0.999 |
| n = 2 | tip_deflection | ccx 2.24 | 0.994 | 5.431 | 0.999 | 0.999 |
| n = 4 | tip_deflection | ccx-rs | 0.995 | 7.249 | 1.000 | 1.000 |
| n = 4 | tip_deflection | ccx 2.24 | 0.995 | 7.249 | 1.000 | 1.000 |
| n = 8 | tip_deflection | ccx-rs | 0.996 | 7.910 | 1.001 | 1.001 |
| n = 8 | tip_deflection | ccx 2.24 | 0.996 | 7.910 | 1.001 | 1.001 |
| n = 16 | tip_deflection | ccx-rs | 0.996 | 8.094 | - | - |
| n = 16 | tip_deflection | ccx 2.24 | 0.996 | 8.094 | - | - |

### Elements more than 10% from the reference

Worst ratio of ccx-rs on the coarsest mesh each element runs on (the tables have the finer ones):

- **cantilever_beam**: B31R (5.431 tip_deflection)
- **cooks_membrane**: C3D8 (0.478 tip_deflection), C3D8I (0.875 tip_deflection), C3D8R (0.196 tip_deflection), C3D4 (0.267 tip_deflection), C3D6 (0.274 tip_deflection), C3D10 (0.896 tip_deflection)
- **cooks_membrane_plane_stress**: CPS4 (0.478 tip_deflection), CPS4R (0.216 tip_deflection), CPS3 (0.274 tip_deflection)
- **mh_curved_beam**: C3D8 (0.073 in_plane_shear), C3D8I (0.809 out_of_plane_shear), C3D8R (0.041 out_of_plane_shear), C3D4 (0.007 out_of_plane_shear), C3D6 (0.025 in_plane_shear), C3D20 (0.875 in_plane_shear), C3D10 (0.897 out_of_plane_shear)
- **mh_cylinder_nu49**: C3D8 (0.845 bore_radial_displacement), C3D4 (0.793 bore_radial_displacement), C3D6 (0.775 bore_radial_displacement)
- **mh_cylinder_nu499**: C3D8 (0.359 bore_radial_displacement), C3D4 (0.652 bore_radial_displacement), C3D6 (0.642 bore_radial_displacement)
- **mh_cylinder_nu4999**: C3D8 (0.053 bore_radial_displacement), C3D4 (0.619 bore_radial_displacement), C3D6 (0.618 bore_radial_displacement), C3D20 (0.879 bore_radial_displacement)
- **mh_straight_beam_parallelogram**: C3D8 (0.014 out_of_plane_shear), C3D8I (0.528 out_of_plane_shear), C3D8R (0.036 out_of_plane_shear), C3D4 (0.006 out_of_plane_shear), C3D6 (0.011 in_plane_shear), C3D10 (0.685 in_plane_shear), C3D15 (0.707 in_plane_shear)
- **mh_straight_beam_rectangular**: C3D8 (0.025 out_of_plane_shear), C3D8R (0.066 out_of_plane_shear), C3D4 (0.009 out_of_plane_shear), C3D6 (0.031 in_plane_shear)
- **mh_straight_beam_trapezoidal**: C3D8 (0.010 out_of_plane_shear), C3D8I (0.030 out_of_plane_shear), C3D8R (0.018 out_of_plane_shear), C3D4 (0.006 out_of_plane_shear), C3D6 (0.019 in_plane_shear), C3D20 (0.886 in_plane_shear), C3D10 (0.312 in_plane_shear), C3D15 (0.355 in_plane_shear)
- **mh_twisted_beam**: C3D8 (0.206 in_plane_shear), C3D8R (0.597 in_plane_shear), C3D4 (0.073 in_plane_shear), C3D6 (0.448 out_of_plane_shear)
- **pinched_cylinder**: S4 (0.450 load_deflection), S4R (0.017 load_deflection), S3 (0.099 load_deflection), S8 (0.140 load_deflection), S8R (0.870 load_deflection), S6 (0.361 load_deflection)
- **scordelis_lo_roof**: S4 (0.542 edge_deflection), S4R (0.023 edge_deflection), S3 (0.056 edge_deflection), S8 (0.258 edge_deflection), S6 (0.462 edge_deflection)

### Why

- **Linear elements in bending (C3D8, C3D4, C3D6).** With one element across the section they reach 0.6 to 25% of the tip displacement of the straight and the curved beam, on the rectangular mesh as on the distorted ones, and 7 to 47% on the twisted beam: constant or fully integrated linear strain cannot bend without shear (shear locking). ccx's C3D8 is the plain isoparametric brick; the HEXA(8) of the paper (0.981 on the rectangular beam, 0.069 on the trapezoidal one) is another formulation.
- **C3D8I** adds incompatible modes to C3D8 for bending. On the rectangular beam it reaches 0.97 to 0.98 where C3D8 has 0.025 and 0.093, and 0.99 on the twisted beam. The modes need cells close to rectangular: 0.53 to 0.62 on the parallelogram mesh, 0.03 to 0.05 on the trapezoidal one. They also cure the locking in volume (0.986 on the cylinder at every Poisson ratio), and on Cook's membrane it starts at 0.875 against 0.478 for C3D8.
- **C3D8R in bending.** One integration point at the centre sees no bending strain when the section is one element deep, so the stiffness is that of ccx's hourglass control: 2 to 7% of the tip displacement on the straight and curved beam, 60 to 65% on the twisted beam (two elements across the width). On Cook's membrane it needs n = 16 to come within 4%.
- **C3D20** reproduces the HEX20 of the paper to its three printed digits on the straight beam (in-plane / out-of-plane 0.970 / 0.961 rectangular, 0.886 / 0.920 trapezoidal, 0.967 / 0.941 parallelogram) and the curved beam in plane (0.875), and is within 0.001 of it on the twisted beam (0.991 / 0.995); out of plane the curved beam is at 0.930 against 0.946 in the paper. The trapezoidal mesh costs it 4 to 9% against the rectangular one.
- **C3D20R** is not run on the straight beam: a row of single elements with 2 x 2 x 2 integration has a zero-energy mode, the stiffness matrix is singular, and ccx-rs stops (see "Singular models" in [Deliberate behavioural differences](REPORT.md#deliberate-behavioural-differences-from-ccx-224); the paper notes the same singularity for its HEX20(R)). Where it runs it is the most accurate element of every case.
- **Quadratic tetrahedra and wedges (C3D10, C3D15)** match C3D20 on the rectangular beam (0.96 to 0.97) but lose most of it when the cells they split are distorted: 0.31 to 0.58 on the trapezoidal mesh and 0.69 to 0.85 on the parallelogram mesh. On the curved and twisted beam, where their curved edges follow the geometry, they stay within 11%.
- **Nearly incompressible material.** C3D8 locks in volume: 0.845, 0.359 and 0.053 of the bore displacement at nu = 0.49, 0.499 and 0.4999. C3D4 and C3D6 are at 0.62 to 0.79. C3D20 holds 0.999 and 0.986 and falls to 0.879 at nu = 0.4999. The elements with reduced integration (C3D8R 0.997, C3D20R 1.000) do not depend on the Poisson ratio, C3D10 and C3D15 (0.999 falling to 0.997) hardly.
- **Cook's membrane: skewed and tapered cells.** The quadratic elements are within 6% on 2 x 2 cells (the tetrahedra and wedges within 11%) and within 1.1% (2.2%) on 4 x 4. The linear elements start at 0.20 to 0.48: C3D8 comes within 10% at n = 8, C3D8R at n = 16, C3D4 and C3D6 only at n = 32.
- **Cook's membrane: solid slab against plane stress.** The reference 23.96 is the converged value in plane stress. The slab of solid elements (half the thickness of 1, one element through it, free to contract at the clamped edge) converges to about 23.967: C3D20R gives 23.9560, 23.9629 and 23.9656 at n = 32, 64 and 128 (the last two outside this series). That is 0.03% above the reference, so a ratio within that of 1 is as close as the model gets.
- **Cook's membrane: plane stress elements.** ccx expands them into one layer of solid elements, which is the slab above: CPS4, CPS8, CPS8R, CPS3 and CPS6 give the ratios of C3D8, C3D20, C3D20R, C3D6 and C3D15 to 0.001. CPS4R is the exception: it is softer than C3D8R on every mesh (0.448 against 0.288 at n = 4).
- **Shells: the meshes.** A roof (a quarter of it) and a cylinder (an octant) of MacNeal and Harder, held by diaphragms, each with symmetry planes. ccx makes a knot where the normals of two shells at a node are more than 20 degrees apart, and ccx-rs stops there. The flat elements S3, S4 and S4R would need one on 2 x 2 cells of the roof and on 4 x 4 of the cylinder, so their series leave these levels out.
- **Shells: S8R** is the best shell element of ccx: within 1.5% on the roof from n = 2, and 0.870, 0.973 and 1.004 on the cylinder at n = 4, 8 and 16. Beyond that the deflection under the point force keeps rising (1.014 at n = 32): the reference is that of thin shells, while a solid, also the one ccx makes of a shell, has no finite deflection under a point force.
- **Shells: S4, S8 and S6** lock on coarse meshes and converge. All three need n = 8 on the roof and n = 32 on the cylinder to come within 6%, the quadratic S8 and S6 with more nodes for little gain over S4 (0.524 and 0.701 against 0.450 on the cylinder at n = 8).
- **Shells: S3** becomes one layer of the linear wedge C3D6, which locks in bending: it reaches 0.71 (roof) and 0.70 (cylinder) at n = 64.
- **Shells: S4R does not converge.** It becomes one layer of C3D8R, whose one integration point sees no bending, so that the bending stiffness is that of ccx's hourglass control and falls with the mesh size. From far too stiff (0.02 on the coarsest meshes) the deflection of the roof passes the reference and reaches 1.38 at n = 64; at n = 128, outside this series, ccx-rs has 2.04 and, on the cylinder, 1.55.
- **Beams.** The Timoshenko cantilever of the [convergence section](REPORT-accuracy.md) with beam elements, held at the root node and loaded at the tip node: ccx makes one solid element across the section of each beam. B32 and B32R (C3D20 and C3D20R) are within 0.3% from n = 1, and B31 (C3D8I) within 0.7%: its incompatible modes bend. B31R becomes C3D8R, whose one integration point sees no bending: the beam is 5.4 times too soft at n = 2 and 8.1 times at n = 16, held only by ccx's hourglass control.
