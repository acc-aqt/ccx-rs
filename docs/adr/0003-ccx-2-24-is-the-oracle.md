# ccx 2.24 is the oracle; formulations follow the development source

Agreement is judged against output of the released ccx 2.24 binary, because it is the version
users run and the one we can regenerate output from. The suite's own `.ref` files come from the
development branch and are not used: every reference output is regenerated with ccx 2.24. The
formulations, and the inventory of items, follow the development source, which is the readable
code. Where the two disagree, the benchmark report lists the difference and which one ccx-rs
follows; a case where ccx-rs follows the development source against ccx 2.24 output is a
behaviour difference.
