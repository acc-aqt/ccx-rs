# Structural elements are expanded into solids, as in ccx

ccx has no native shell, beam, membrane, truss or 2D element: before solving it replaces each one
by a solid element plus MPCs, and maps the results back to the original nodes. ccx-rs copies this
expansion instead of using native formulations, which would be cheaper to solve and often more
accurate. Agreement with ccx 2.24 (ADR 0003) is out of reach for any other formulation, and the
3D output shows the expanded nodes by number, so their numbering is copied as well. The price is
that ccx-rs inherits the weaknesses of ccx's structural elements; benchmarks report them.
