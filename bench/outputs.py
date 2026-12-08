"""Read .dat/.frd result blocks and compare two solvers' outputs with the spec accuracy gate:
per block, max|a-b| <= 1e-6*max|b| + 1e-12 (+ 1e-9 in the .frd ERROR block; per component in an
SDV block; relative displacements and stresses apart in the .frd CONTACT block), plus structural
equality (same blocks, same rows).
.frd values carry 6 significant digits, so one unit in the last printed digit is also allowed
(same rule as tests/common/frd.rs). The status file (.sta) is read only to explain a failure: it
is not gated."""

import math
import re
from dataclasses import dataclass, field

REL, ABS = 1e-6, 1e-12
# The .frd stress error estimate (in percent) under uniform stress is what the iterations left
# of the spread of a principal stress, which no two solvers share: its block may differ by this.
ERROR_NOISE = 1e-9


def _absolute(title):
    return ABS + (ERROR_NOISE if title.endswith(" ERROR") else 0.0)


def _tolerances(block, rel, error_rel=None):
    """What each column of the reference `block` may differ by, before the last-digit unit:
    rel times the largest value of the block (error_rel, if given, in the .frd ERROR block: a
    tolerance decision for a benchmark). In an SDV block (.frd SDV, .dat internal state
    variables) the columns are the state variables of the material laws, quantities of
    different size (a hardening stress next to a slip), so each is gated against its own
    largest value. The .frd CONTACT block has the relative displacements (COPEN, CSLIP1,
    CSLIP2) and the stresses (CPRESS, CSHEAR1, CSHEAR2), which the .dat file has in two blocks:
    each triple is gated against its own largest value."""
    width = max((len(row) for row in block.rows), default=0)
    if error_rel is not None and block.title.endswith(" ERROR"):
        rel = error_rel
    if block.title.endswith(" SDV") or block.title.startswith("internal state variables"):
        columns_per_scale = 1
    elif block.title.endswith(" CONTACT"):
        columns_per_scale = 3
    else:
        columns_per_scale = max(width, 1)
    scales = [
        max(abs(v) for row in block.rows for v in row[first : first + columns_per_scale])
        for first in range(0, width, columns_per_scale)
    ]
    return [
        rel * scales[column // columns_per_scale] + _absolute(block.title)
        for column in range(width)
    ]


@dataclass
class Block:
    title: str
    ids: list = field(default_factory=list)
    rows: list = field(default_factory=list)  # lists of floats
    last_digit: list = field(default_factory=list)  # per row: one unit of the last printed digit


def read_dat(path):
    """Blocks in file order. Title = header line without the 'and time ...' tail ('for time
    ...' in the total of the contact spring energy, which names no set); each part of a
    *SECTION PRINT section is a block titled 'statistics for surface set S: <part>', each part
    of the *CONTACT PRINT CF statistics of a contact pair one titled 'statistics for slave set
    S, master set M: <part>'."""
    blocks = []
    statistics = None
    for line in open(path):
        text = line.strip()
        if not text or text.startswith(("S T E P", "INCREMENT")):
            continue
        tokens = text.split()
        # *EL PRINT in an orientation system appends the orientation name (a20).
        label = ()
        if (
            blocks
            and len(tokens) > 2
            and re.fullmatch(r"\d+", tokens[0])
            and not _is_number(tokens[-1])
        ):
            label, tokens = (tokens[-1],), tokens[:-1]
        try:
            values = [float(t) for t in tokens]
        except ValueError:
            title = re.sub(r"\s+(and|for) time.*$", "", text)
            if title != text:
                statistics = title if title.startswith(STATISTICS_HEADERS) else None
            elif statistics:
                # A part of a statistics section: one row under a subheading without set or
                # time.
                title = f"{statistics}: {title}"
            blocks.append(Block(title))
            continue
        block = blocks[-1]
        if re.fullmatch(r"\d+", tokens[0]) and len(tokens) > 1:
            block.ids.append(
                tuple(int(t) for t in tokens[: _id_columns(block.title, tokens)]) + label
            )
            values = values[len(block.ids[-1]) - len(label) :]
        else:
            block.ids.append(())
        block.rows.append(values)
        block.last_digit.append([0.0] * len(values))
    return blocks


# The headers of the statistics sections of *SECTION PRINT and of *CONTACT PRINT CF.
STATISTICS_HEADERS = ("statistics for surface set", "statistics for slave set")


def _is_number(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


def _id_columns(title, tokens):
    # Integration-point blocks (stresses, strains, equivalent plastic strain, state variables)
    # print "element point value...", the contact spring energy of a slave face "element face
    # value..."; the others "node value..." or "element value...".
    if ("integ.pnt." in title or "element+face" in title) and re.fullmatch(r"\d+", tokens[1]):
        return 2
    return 1


def read_frd(path):
    blocks, block = [], None
    step = 0
    for line in open(path):
        if line.startswith("    1PSTEP"):
            step = int(line.split()[-1])
        elif line.startswith(" -4"):
            block = Block(f"step {step} {line.split()[1]}")
            blocks.append(block)
        elif line.startswith(" -1") and block is not None:
            block.ids.append((int(line[3:13]),))
            fields = [line[i : i + 12] for i in range(13, len(line.rstrip("\n")), 12)]
            block.rows.append([float(f) for f in fields])
            block.last_digit.append([_ulp(f) for f in fields])
        elif line.startswith(" -2") and block is not None and block.rows:
            # A block of more than six components continues its row on -2 lines.
            fields = [line[i : i + 12] for i in range(13, len(line.rstrip("\n")), 12)]
            block.rows[-1].extend(float(f) for f in fields)
            block.last_digit[-1].extend(_ulp(f) for f in fields)
        elif line.startswith(" -3"):
            block = None
    return blocks


def _ulp(text):
    mantissa, exponent = text.strip().upper().split("E")
    decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
    return 10.0 ** (int(exponent) - decimals)


def compare(actual, reference, error_rel=None):
    """None if equal within the gate, else a message naming the first offending block.
    `error_rel` is the relative part of the gate in the .frd ERROR block, if not the plain one."""
    if [b.title for b in actual] != [b.title for b in reference]:
        return f"block structure differs: {[b.title for b in actual]} vs {[b.title for b in reference]}"
    for a, b in zip(actual, reference, strict=True):
        if a.ids != b.ids or [len(r) for r in a.rows] != [len(r) for r in b.rows]:
            return f"{a.title}: rows differ"
        tolerances = _tolerances(b, REL, error_rel)
        for ident, ra, rb, ua, ub in zip(
            a.ids, a.rows, b.rows, a.last_digit, b.last_digit, strict=True
        ):
            for tol, va, vb, da, db in zip(tolerances, ra, rb, ua, ub, strict=False):
                if not math.isfinite(va) or abs(va - vb) > tol + max(da, db):
                    return f"{a.title}: row {ident}: {va} vs {vb} (tolerance {tol:.3g})"
    return None


def gate_ratio(actual, reference, rel=REL, error_rel=None):
    """Worst |a-b| over its allowed difference (tolerance plus last-digit unit) across all
    blocks: <= 1 passes the gate; inf if the structure differs or a value is not finite.
    `rel` is the gate's relative part, loosened only by a tolerance decision for a deck;
    `error_rel` the one of the .frd ERROR block, as in compare()."""
    if [b.title for b in actual] != [b.title for b in reference]:
        return math.inf
    worst = 0.0
    for a, b in zip(actual, reference, strict=True):
        if a.ids != b.ids or [len(r) for r in a.rows] != [len(r) for r in b.rows]:
            return math.inf
        tolerances = _tolerances(b, rel, error_rel)
        for ra, rb, ua, ub in zip(a.rows, b.rows, a.last_digit, b.last_digit, strict=True):
            for tol, va, vb, da, db in zip(tolerances, ra, rb, ua, ub, strict=False):
                if not math.isfinite(va):
                    return math.inf
                worst = max(worst, abs(va - vb) / (tol + max(da, db)))
    return worst


def read_sta(path):
    """The attempts of a status file in file order, each (step, increment, attempt, converged,
    iterations). ccx marks an abandoned attempt (a cutback, or the one that stops the run) with
    a U after the attempt number."""
    attempts = []
    for line in open(path).read().splitlines()[2:]:
        fields = line.split()
        if fields:
            step, increment, attempt, iterations = fields[:4]
            attempts.append(
                (
                    int(step),
                    int(increment),
                    int(attempt.rstrip("U")),
                    not attempt.endswith("U"),
                    int(iterations),
                )
            )
    return attempts


def iteration_table(actual, reference):
    """The attempts of both solvers (from read_sta) side by side with the first row that differs
    marked, or one line saying that all rows match. None if neither run has a nonlinear step: a
    linear step is one attempt of one iteration. Same text as tests/common/sta.rs."""
    if all(a[1:] == (1, 1, True, 1) for a in actual + reference):
        return None
    if actual == reference:
        return (
            f"attempts and iterations (.sta): all {len(reference)} rows equal ccx 2.24's, "
            "so the difference is not in the iterations"
        )

    def cell(row):
        if row is None:
            return f"{'-':>19}"
        step, increment, attempt, converged, iterations = row
        return f"{step:>4} {increment:>5} {attempt:>3}{' ' if converged else 'U'} {iterations:>4}"

    heading = "step   inc att  itrs"
    lines = [
        "attempts and iterations (.sta; U: attempt abandoned):",
        f"  {'ccx-rs':<19} | {'ccx 2.24':<19}",
        f"  {heading:<19} | {heading:<19}",
    ]
    marked = False
    for index in range(max(len(actual), len(reference))):
        a = actual[index] if index < len(actual) else None
        r = reference[index] if index < len(reference) else None
        mark = ""
        if a != r and not marked:
            marked, mark = True, "  <-- first difference"
        lines.append(f"  {cell(a)} | {cell(r)}{mark}")
    return "\n".join(lines)


def frd_field(blocks, name, step=1):
    """{node: row} of the result block `name` (e.g. 'STRESS') in `step`."""
    for block in blocks:
        if block.title == f"step {step} {name}":
            return {i[0]: row for i, row in zip(block.ids, block.rows, strict=True)}
    raise KeyError(f"no {name} block for step {step}")


def dat_blocks(blocks, prefix):
    """The .dat blocks whose title starts with `prefix`, in file order (one per written
    increment)."""
    return [b for b in blocks if b.title.startswith(prefix)]


def dat_block(blocks, prefix):
    hits = dat_blocks(blocks, prefix)
    if len(hits) != 1:
        raise KeyError(f"expected one .dat block starting with {prefix!r}, found {len(hits)}")
    return hits[0]
