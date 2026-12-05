# Unsupported input is a hard error, and keywords match exactly

ccx skips cards it does not know and matches keywords by prefix, so a misspelt or unsupported
card can silently change what is computed. ccx-rs instead stops with an error naming the card and
its line for any keyword, parameter or element type it does not handle, and matches keyword and
parameter names exactly (`*STATICXYZ` is an error, not `*STATIC`). A run therefore either computes
what the deck asks for or fails, and check mode can decide from the input alone whether a suite
deck is in scope, which is what coverage is counted from. Keywords that change nothing in what
ccx-rs computes are listed explicitly as Accepted (no effect) rather than skipped by a general rule.
