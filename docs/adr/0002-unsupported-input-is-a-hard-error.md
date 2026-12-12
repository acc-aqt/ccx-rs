# Unsupported input is a hard error, and keywords match exactly

ccx skips cards it does not know and matches keywords by prefix, so a misspelt or unsupported
card can silently change what is computed. ccx-rs instead stops with an error naming the card and
its line for any keyword, parameter or element type it does not handle, and matches keyword and
parameter names exactly (`*STATICXYZ` is an error, not `*STATIC`). A run therefore either computes
what the deck asks for or fails, and check mode can decide from the input alone whether a suite
deck is in scope, which is what coverage is counted from. Keywords that change nothing in what
ccx-rs computes are listed explicitly as Accepted (no effect) rather than skipped by a general rule.

## Amendment: iterative solvers

`*STATIC, SOLVER=ITERATIVE SCALING` and `SOLVER=ITERATIVE CHOLESKY` were the first exception: as
decided in spec #54, ccx-rs accepts them and solves with its direct Cholesky, with a warning that
results differ from ccx within ccx's iterative tolerance. The parameter changes only how exactly
the same system is solved, not what is computed, so a warning is enough. Unknown `SOLVER=` values
are still hard errors.

## Amendment: output requests without effect

Spec #194 adds two exceptions, both about output only. `NT` on `*NODE PRINT` and `*NODE FILE` in a
run without temperatures gives a warning and is dropped, as in ccx. `OUTPUT=2D` or `OUTPUT=3D` on a
file card after the first step gives a warning and has no effect, as in ccx, where only the first
step counts. Neither changes what is computed.

## Amendment: rotations about the normal of a shell

Spec #208 adds an exception for rotations about a shell's normal, which have no effect in ccx
away from a knot. A `*CLOAD` moment exactly about the normal gives a warning and is dropped; a
moment even slightly off it acts. A `*BOUNDARY` on a rotation within 2.6 degrees of the normal
(a dot product above 0.999) is dropped without a warning; at a larger angle its part across the
normal acts. A hard error is not possible: `1,1,6` is the usual way to clamp a shell, and decks
such as `shell5` load moments about the normal. DOFs 4-6 at a node without rotations, which ccx
skips, stay a hard error.
