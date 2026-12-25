# 0004 — Correct rounding is the accuracy target

**Status**: Accepted; amended 2026-12-24 (2.1.0): the primitives are ganita's
**Date**: 2026-11-11

## Context

The oracle's transcendentals come from glibc 2.44 through Rust std: `powf` (29 calls), `ln`
(23), `exp` (14), `atan` (11), `tanh` (2) and `exp_m1` (2). glibc is not correctly rounded
everywhere. The Cyrius stdlib offers:
- the `f64_exp`/`f64_ln`/`f64_atan` builtins: x87 on x86 and a polyfill on aarch64, so the bits
  differ by target. The open `exp-polyfill-double-rounds-subnormal-results` issue measures up to
  39 ulp on aarch64 subnormals, and about 5 % misrounding on x87;
- `_f64_exp_polyfill`, `_f64_ln_polyfill` and `_f64_atan_polyfill`: ≤ 1 ulp, the same bits
  everywhere;
- `ganita_f64_pow`, `ganita_f64_tanh` and `ganita_f64_cbrt` (correctly rounded);
- **no expm1**.

The maintainer's standing policy, set in kimiya (its ADRs 0005 and 0006), is to be better than
glibc. Primitives are correctly rounded, and parity with the oracle is functional, not
bit-copying glibc's errors.

## Decision

1. **Every transcendental primitive ushma calls is correctly rounded** and target-independent:
   exp, expm1, ln, pow, atan (as atan2(x, 1), which equals atan exactly) and tanh. They live in
   `src/mathx.cyr` as private `_us_cr_*` fns, vendored from kimiya's `src/mathx.cyr` (Ziv
   strategy: a fast path with a proven bound and a rounding test, then an accurate path).
   `ganita_f64_cbrt` is used directly, since it is already correctly rounded. `ganita_f64_tanh`
   is used only if M0 step 8 shows it correctly rounded; otherwise `_us_cr_tanh`.
2. **The class-C reference is the corrected oracle.** Rust's operation sequence evaluated with
   correctly rounded primitives (MPFR via `mpfr_ref.py`). Rows where glibc misrounds are
   generated into `tests/golden/<module>.cr.tsv` and counted "accepted under ADR 0004" per
   function. A port value equal to glibc's misrounded value on such a row is a failure.
3. **Class C is compared exactly** once a function is on the `_us_cr_*` primitives: 0 ulp
   expected.
4. **Functional parity is unchanged.** The port keeps the oracle's results, `Err` codes, check
   order and branches. A corrected primitive that changes a branch makes the corrected oracle
   follow the other branch, and the port must too.
5. **Range edges and exact constants are swept per milestone (P2)**, not in a library-wide
   audit afterwards. That covers spurious overflow or underflow of products and quotients, and
   exact rationals Rust misrepresents (`1.0/3.0`, `1.0/6.0` exponents). Each family gets an
   ADR 0002 row.

## Amendment, 2026-11-11 (M0 part 2c-3): tanh

Step 8 measured `ganita_f64_tanh` against the corrected oracle. It is off by 1 ulp on 52 of the 860 golden rows,
where glibc is correctly rounded, so it is not used. `_us_cr_tanh` is ushma's own correctly rounded tanh, in
`src/mathx.cyr` after the vendored code. It computes tanh a = E/(E + 2) with E = expm1(2a), on the vendored expm1's
arithmetic. The fast path is a double-double with a proven bound and a rounding test (the map's relative
sensitivity 2/(E + 2) ≤ 1 keeps E's error from growing). The accurate path is a triple-double to 2^-149, then RN3.
- **Below 2^-27:** x itself.
- **Above `TANH_ONE`:** ±1. 19.061547465398494, from MPFR, generated into `src/mathx_data.cyr`.

tanh is transcendental at every nonzero algebraic argument, so there are no exact cases or ties.
`scripts/oracle/cr_verify.py` checks it against MPFR on 1,082,051 arguments per target, the accurate path forced on
100,045; the fast path falls back on 1.3·10^-5 of them.

## Amendment, 2026-12-08 (2.0.1): the vendored set follows kimiya's tags

kimiya 2.0.2 made its correctly rounded set a versioned contract (its `docs/architecture/001-vendored-mathx.md`) for
the libraries that copy it. From ushma 2.0.1:
- **Vendored by script, from a tag.** `scripts/vendor_mathx.py` regenerates `src/mathx.cyr`'s vendored part from
  kimiya's tag (2.0.2): the closure of ushma's roots, each item renamed only. ushma's own tanh is kept as it is. The
  script also holds every data item to the tag. Its `--check` is a gate, so a later kimiya release re-vendors
  mechanically and a drift fails the gates. 2.0.0's copy was a hand extraction from kimiya commit `5b14c85`; the
  script reproduces it byte for byte from that commit.
- **Tables are `const` string literals.** `scripts/oracle/mathx_tables.py` still computes them from MPFR, and writes
  them in kimiya 2.0.2's form, byte for byte apart from the name. They count as no static data, and identical literals
  are stored once, so a program holding ushma's and kimiya's or another vendor's copy stores the bytes once. They are
  read without `&`.
- **A NaN argument gives a quiet NaN** (x + x, or x + y for two operands), in the vendored code and in `_us_cr_tanh`
  alike. glibc and IEEE 754-2019 §6.2 do the same, so the oracle's results are unchanged: no golden row changes, and
  every non-NaN result keeps its bits.

## Amendment, 2026-12-24 (2.1.0): the primitives are ganita's

ganita now has a correctly rounded tier, `ganita_f64_exp_cr`, `_expm1_cr`, `_ln_cr`, `_pow_cr`, `_atan_cr` and
`_tanh_cr`, seeded from the same kimiya and ushma code this ADR vendored. ushma calls it, and `src/mathx.cyr`,
`src/mathx_data.cyr`, `scripts/vendor_mathx.py` and `scripts/oracle/mathx_tables.py` are gone.
- **The target is unchanged:** every class-C golden row is still compared at 0 ulp against the corrected oracle, and
  every one passes.
- **The check moved to ganita's functions.** `scripts/oracle/cr_verify.py` compares them with MPFR on 6.7·10⁶ arguments
  and finds no mismatch.
- **ushma holds its own evidence.** `tests/rounding.tcyr` replays 87 hard-to-round arguments (`tests/rounding_data.cyr`,
  computed from MPFR by `scripts/oracle/rounding_cases.py`) and what a NaN argument gives, so a toolchain whose tier
  lost a bit on one of them fails ushma's suite.
- **`max`, `min`, the finite test, NaN and ε** are the stdlib's too (`f64_max`, `f64_min`, `f64_is_finite`, `F64_NAN`,
  `F64_EPSILON`), which drop a NaN operand on either side, as Rust does, since cyrius 6.7.21.

## Consequences

- **Positive** — results are the best a double can hold, and identical on x86_64 ELF, PE and
  aarch64.
- **Negative** — until 2.1.0, ushma owned a third private copy of the correctly rounded primitives (after
  impetus `crmath.cyr` and kimiya `mathx.cyr`). Since then the accuracy of a release is the pinned toolchain's.
- **Neutral** — step 8 measures the stdlib alternatives against MPFR too, recording what this
  ADR buys.

## Alternatives considered

- **The stdlib polyfills and ganita (≤ 1 ulp, same bits).** Rejected: not correctly rounded,
  so the port would be no better than glibc. There is also no expm1.
- **Extract the shared primitives upstream first.** Rejected for now: kimiya's open audit batches
  still change `mathx.cyr`. Filed as a request instead (plan §8).
