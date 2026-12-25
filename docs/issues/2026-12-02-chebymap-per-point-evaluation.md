# ChebyMap still evaluates one point at a time

Noted on 2026-12-02 while taking the blocked PolyMap and MatrixMap loops of
pull request 51 into the default build (branch `polymap-speed-up`, design
note `docs/superpowers/specs/2026-12-02-polymap-speed-up-design.md`).

## Symptom

`perf/bench_transform` on an EPYC 7713P with GCC 14.4 at `-O3`:

| transform | before | after blocking |
| --- | --- | --- |
| degree-5 PolyMap, 16384 points | 25 Mpx/s | 91 Mpx/s |
| degree-3 ChebyMap, 16384 points | 20.5 Mpx/s | 20.6 Mpx/s |

A ChebyMap has fewer terms than the degree-5 PolyMap and is now four times
slower than it.

## Why

`Transform` in `src/polymap.c` uses `TransformLoopBlocked` only when the
`PolyPowers` slot of the virtual function table is PolyMap's own function.
ChebyMap overrides it (`PolyPowers` in `src/chebymap.c`): instead of plain
powers it fills the rows of the work array with Chebyshev polynomials of
the first kind of the input scaled into [-1, 1], by the recurrence
T(k+1) = 2x'T(k) - T(k-1), and marks every power bad for a point outside
the domain.
The blocked loop forms plain powers inline, each row as the previous row
times the input, and never calls the method, so it would evaluate a
ChebyMap as an ordinary polynomial in the unscaled input.
A ChebyMap therefore takes `TransformLoopScalar`, which evaluates one point
at a time through the virtual `astPolyPowers` call.

## What blocking it would take

A block-wise version of the hook: a protected virtual method that is given
a block of points and fills each row of the work buffer across the block.
PolyMap's version is the row-times-input loop that `TransformLoopBlocked`
has now; ChebyMap's scales the block, sets T(0) to 1 and T(1) to x', then
forms each further row from the previous two, each a loop over points.
The scaling and the recurrence are the same arithmetic in the same order as
the per-point method, so the bits are unchanged.
A point outside the domain is handled as a bad input is now: its block
results are discarded and it is evaluated again by `TransformLoopScalar`.
The term accumulation, which dominates the cost, is shared, so a gain like
PolyMap's three to four times is expected.
The change is a slot in `AstPolyMapVtab` (`src/polymap.h`), the PolyMap
implementation, a ChebyMap override, and a block-versus-per-point test like
`ast_tester/testpolymapblock.c` for ChebyMap, including points outside the
domain at block edges and a legacy ChebyMap whose coefficients describe an
ordinary polynomial (`scale_f` NULL), which already takes PolyMap's powers.

Pull request 81 (ChebyMap iterative inverse) touches the same table: it adds
`GetJacobian`, `LinearGuess` and `IterInverse` slots, and its Newton
updates apply the forward ChebyMap to every point of a batch at once, so a
blocked ChebyMap would speed up that inverse as the blocked PolyMap sped
up PolyMap's (1.9x).
The two changes are independent in logic and meet only in the struct and
in the prologue histories.

## Related: the power branch in the per-point loop

For every term and every input, `TransformLoopScalar` tests `pow > 0` and
then whether the power value is `AST__BAD`.
For a point whose powers are all good neither test is needed: multiplying
by the stored zeroth power, which is exactly 1.0, leaves the term
unchanged bit for bit.
The Rust port made this change (`eval_term_with_table` in
`crates/starlink-ast/src/mappings/polymap.rs`) and measured the per-point
evaluation of the degree-5 PolyMap about a quarter faster, from 53 to 38 ns
per point.
In C it would be one test per point after `astPolyPowers`, of the first
power of each input, then a branch-free term loop, with the present loop
kept for a point with a bad power.
It only affects the per-point path: fewer than sixteen points, where the
fixed cost of about 0.7 microseconds per `astTransform` call dominates;
ChebyMap at every size, until it is blocked; and the re-evaluation of
points with bad inputs.
