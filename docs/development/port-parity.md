# ushma port parity — measured baselines

Measurements the port plan's parity policy (§5) rests on, recorded as they are taken. Each
section names the probe or step that produced it and how to reproduce it.

## 1. Math counterparts and their semantics (M0 step 4, 2026-11-11)

Probe: `scripts/probes/p0_math.cyr`
(`cyrius build scripts/probes/p0_math.cyr build/p0_math && ./build/p0_math`; the same with
`--aarch64` under `qemu-aarch64`). Rust's side: `tests/golden/math.tsv`.

### Every Rust method has a Cyrius 6.7.18 counterpart

| Rust | Cyrius present and called | Note |
|---|---|---|
| `sqrt`, `abs`, `ceil` | `f64_sqrt`, `f64_abs`, `f64_ceil` (builtins) | exact |
| `exp`, `ln` | `f64_exp`, `f64_ln` (builtins); `_f64_exp_polyfill`, `_f64_ln_polyfill` | same bits as each other at the probed point; the port uses correctly rounded `_us_cr_*` (ADR 0004) |
| `atan` | `f64_atan` (builtin), `_f64_atan_polyfill`, `ganita_f64_atan2(x, 1)` | the three agree at the probed point |
| `powf` | `ganita_f64_pow` | **not correctly rounded**: `pow(2, 0.5)` = `0x3ff6a09e667f3bcc`, while √2 correctly rounded (`f64_sqrt(2)`) is `…bcd`. One ulp off on a trivial input, more evidence for ADR 0004 |
| `tanh` | `ganita_f64_tanh` | `tanh(0.5)` = `0x3fdd9353d7568af3`; correct rounding is measured against MPFR in step 8 |
| `exp_m1` | none in math or ganita | the port's `_us_cr_expm1` (ADR 0004) |
| `powi` | none | repeated multiplication in `__powidf2`'s order |
| `max`, `min`, `clamp` | `f64_max`, `f64_min`, `f64_clamp` (math.cyr) | semantics below |
| `is_nan`, `is_finite` | none; the idioms `x != x` and `f64_eq(x - x, 0.0)` | both give the right answer on NaN, ±∞ and finite values |

### min / max / clamp: where the stdlib and Rust differ

| Case | Cyrius 6.7.18 (x86_64) | Rust 1.99 (golden rows) | Port |
|---|---|---|---|
| `max(NaN, 1)` / `min(NaN, 1)` | 1 | 1 | — |
| `max(1, NaN)` / `min(1, NaN)` | **NaN** | **1** | `_us_max`/`_us_min` wrappers ignore a NaN in either slot |
| `max(+0, −0)` / `min(+0, −0)` | −0 (the second operand) | −0 (the second operand, `maxsd`/`minsd`) | same |
| `max(−0, +0)` / `min(−0, +0)` | +0 (the second operand) | +0 | same |
| `clamp(NaN, 0, 1)` | NaN | NaN | same |
| `clamp(−0, +0, 1)` | −0 | −0 | same |

On aarch64 the probe's output is identical except for the sign of the NaNs:
`0x7ff8000000000000` there, `0xfff8000000000000` on x86_64. Class A treats any NaN as
matching any NaN, so this doesn't affect parity.

`validate.py` independently confirms Rust's semantics on all 600 `f64::max` and 600 `f64::min`
golden rows: a NaN operand is ignored, and (±0, ∓0) gives the second operand.

## 1b. Generated tables on three targets (M0 step 6, 2026-11-11)

`python3 -I -B scripts/oracle/probe_tables.py . --all-targets` compiles all 1,052 generated
values with the Cyrius compiler: the constants, the four public tables, steam's private
tables and the other private constants. Each value is checked against the golden rows or an
independent Python parse of the Rust literals. The output is byte-identical on x86_64 ELF,
aarch64 (qemu) and x86_64 PE (wine). Decimal literals convert to the same bits on every
target.

## 2. Baselines on three targets (M0 step 8)

### 2a. The stdlib against glibc (2026-11-11, `tests/parity.tcyr`)

The parity harness dispatches each class-C math row to its stdlib counterpart and records the
ulp distance from the oracle (glibc 2.44) without gating it. These numbers measure how far the
stdlib is from **glibc**, not from the correct result. Which side is right on each differing
row comes from the corrected oracle (ADR 0004, MPFR, M0 part 2c), and the port replaces every
one of these with a correctly rounded `_us_cr_*` primitive.

Rows at 1 ulp from glibc (none is further, except the one `pow` row below):

| Function (rows) | Counterpart | x86_64 ELF | x86_64 PE | aarch64 |
|---|---|---|---|---|
| exp (1,140) | `f64_exp` builtin | 45 | 45 | 99 |
| | `_f64_exp_polyfill` | 99 | 99 | 99 |
| ln (1,587) | `f64_ln` builtin | 1 | 1 | 28 |
| | `_f64_ln_polyfill` | 28 | 28 | 28 |
| powf (3,615) | `ganita_f64_pow` | 375 + 1 non-finite | same | same |
| atan (1,624) | `f64_atan` builtin | 0 | 0 | 11 |
| | `_f64_atan_polyfill` | 11 | 11 | 11 |
| | `ganita_f64_atan2(x, 1)` | 0 | 0 | 11 |
| tanh (860) | `ganita_f64_tanh` | 52 | 52 | 52 |
| exp_m1 (1,010) | none | — | — | — |

- **Builtins vs polyfills.** On aarch64 the builtins are the polyfills, so the builtins'
  bits differ by target. The polyfills are target-independent but further from glibc. No
  stdlib option is both target-independent and as close to glibc as the x87 builtins: ADR
  0004's case.
- **The non-finite `pow` row** is `pow(−1, DBL_MAX)`. glibc gives 1 and `ganita_f64_pow`
  gives +∞: ganita's known defect (tanmatra ADR 0007, kimiya ADR 0004).
- **Class A.** `f64_sqrt`, `f64_abs`, `f64_ceil` and `f64_clamp` match Rust on every golden
  row (1,074 / 374 / 1,258 / 617), so `f64_clamp` has Rust's semantics for valid bounds.
  `f64_max` / `f64_min` differ on 59 of 600 rows each, every one a NaN second operand (the
  shadow lines). M1's `_us_max` / `_us_min` fix that.

The harness's summary is identical on x86_64 ELF, `--bounds`, PE (wine) and aarch64 (qemu):
`6 modules, 0 failing | rows: 3374 ok, 0 failed, 8826 measured, 3538 pending`.

### 2b. The corrected oracle (ADR 0004, 2026-11-11)

`python3 -I -B scripts/oracle/validate.py . --write-corrections` recomputes every class-C math row
correctly rounded with MPFR 4.2.2 (`scripts/oracle/mpfr_ref.py`: 53 bits, binary64's exponent
range, subnormalized). It writes `tests/golden/math.cr.tsv` for the rows where glibc 2.44's result
differs: **26 of 9,836**.

| Function | Rows | glibc misrounds | So the stdlib's differences from glibc (§2a) are |
|---|---|---|---|
| exp | 1,140 | 0 | the builtin's and polyfill's own errors (45 / 99 rows on x86) |
| exp_m1 | 1,010 | **23** | — (no stdlib function) |
| ln | 1,587 | 1 | the x87 builtin is correctly rounded on every row, the one glibc misrounds included; the polyfill is off on 29 |
| powf | 3,615 | 2 | ganita's own errors (373 of its 375), plus `pow(−1, DBL_MAX)`; on the 2 corrected rows it matches the correct value once and glibc's error once |
| atan | 1,624 | 0 | the polyfill's own errors (11); the x87 builtin and `ganita_f64_atan2(x, 1)` are correct on every row on x86 |
| tanh | 860 | 0 | **ganita's own errors (52 rows)**: `ganita_f64_tanh` is not correctly rounded, so the port needs `_us_cr_tanh` (M0 part 2c-3) |

The harness loads the file and compares each corrected row against the corrected outputs. While
the class-C rows are measured, it reports per function how many corrected rows the counterpart
gets right (`port = corrected`) and how many repeat glibc's error (`= glibc's`).

### 2c. The correctly rounded primitives on the corpus (M0 part 2c-2b, 2026-11-11)

`src/mathx.cyr` is vendored from kimiya (commit 5b14c85): 55 functions, the closure of ushma's 11 roots and their
fast and accurate entry points. `src/mathx_data.cyr` holds its 46 tables and constants, regenerated by
`scripts/oracle/mathx_tables.py` from MPFR with kimiya's assertions; `--check-kimiya` confirms every value is
bit-identical to kimiya's. The harness now compares them at **0 ulp** against the corrected oracle:

| Function (rows) | Port | Result |
|---|---|---|
| exp (1,140) | `_us_cr_exp` | 1,140 ok |
| exp_m1 (1,010) | `_us_cr_expm1` | 987 ok + 23 accepted (ADR 4): correct on every row glibc misrounds |
| ln (1,587) | `_us_cr_ln` | 1,586 ok + 1 accepted (ADR 4) |
| powf (3,615) | `_us_cr_pow` | 3,613 ok + 2 accepted (ADR 4); `pow(−1, DBL_MAX)` = 1, as C99 and glibc |
| atan (1,624) | `_us_cr_atan2(x, 1)` | 1,624 ok |
| max, min (600 each), is_finite, is_nan (34 each), powi (1,260) | `_us_max`, `_us_min`, `_us_is_finite`, `_us_is_nan`, `_us_powi` | all ok (class A / B, 0 ulp) |

No row matches glibc's misrounding instead of the correct value. The gated lines, and the summary
`14852 ok, 0 failed, 860 measured (tanh), 0 pending, 26 accepted`, are byte-identical on x86_64 ELF, `--bounds`,
PE and aarch64. The corpus is about 9,000 transcendental arguments. The dense MPFR sweep (kimiya's
`cr_verify.py`: ≥ 10⁶ arguments per primitive, hard cases, the accurate path forced, on every target) comes with
the correctly rounded tanh in M0 part 2c-3.

### 2d. tanh, and the dense MPFR sweep (M0 part 2c-3, 2026-11-11)

`_us_cr_tanh` (ADR 0004 amendment) is exact on all 860 golden rows, where `ganita_f64_tanh` is off on 52. With it,
every golden row is gated: `15712 ok, 0 failed, 0 measured, 0 pending, 26 accepted (ADR 4: 26)`.

`python3 -I -B scripts/oracle/cr_verify.py` (vendored from kimiya, plus ushma's tanh family) checks every
primitive against MPFR on about 10^6 seeded arguments per target, with the accurate path forced on 100,000 of
them. It also checks that the fast path agrees with the full result wherever its test passes, and that every target
gives the same bits and flags. The results are in §2e.

### 2e. The MPFR sweep on three targets (2026-11-11)

`python3 -I -B scripts/oracle/cr_verify.py` (MPFR 4.2.2; x86_64 ELF, x86_64 PE under wine, aarch64 under qemu):

| Primitive | Arguments | Mismatches | Accurate path forced | Fast path falls back on |
|---|---|---|---|---|
| exp | 1,096,454 | 0 | 100,045, 0 mismatches | 2.86·10⁻⁴ (mostly tiny \|x\|) |
| expm1 | 1,099,052 | 0 | 100,045, 0 | 5.78·10⁻³ (mostly the overflow end, which the fast path leaves to the accurate one) |
| ln | 1,001,201 | 0 | 100,039, 0 | 6.19·10⁻⁵ (mostly near 1) |
| pow | 1,306,099 | 0 | 100,537, 0 | 1.91·10⁻⁴ |
| atan2 | 1,014,417 | 0 | 100,411, 0 | 1.87·10⁻⁵ |
| tanh | 1,082,051 | 0 | 100,045, 0 | 1.29·10⁻⁵ (8 of the 14 at the 1 end) |

- **Fast path vs full result:** wherever the fast path's test passes, its result equals the full one, on every
  argument.
- **Across targets:** bits and flags are identical on all three.
- **x^2.5 (Redlich–Kwong's Tc^2.5):** 300,007 arguments, 0 mismatches.
- **Special values:** pow 537, atan2 361 and tanh 31, all equal to MPFR's. glibc and MPFR differ on two of the
  published hard pow cases (`pow(0.5951224589825083, 0.8256884680195185)`,
  `pow(2.6430276526426257, 0.46875)`), where glibc misrounds and the port matches MPFR.

So every class-C function ushma calls is correctly rounded and target-independent: exp, exp_m1, ln, powf, atan
(through atan2) and tanh. The class-C bound is therefore 0 ulp against the corrected oracle everywhere (ADR 0004).

## 3. Probes (M0 step 9)

Each probe is a small program in `scripts/probes/`, run on 6.7.18 (x86_64) on 2026-11-11. Batch 3a holds probes
2, 3, 4, 5, 6, 8 and 12. Batch 3b holds probes 1, 7, 9, 10 and 11. Their Rust halves are binaries of the oracle crate
(`scripts/oracle/src/bin/`: `probe_hisab`, `probe_ai`, `probe_json`), which drive the frozen 1.4.0 and Rust hisab 1.4.0
read-only.

### Probe 12: f64 hygiene and the field-store miscompile (`p12_f64_hygiene.cyr`)

| Trap | Diagnosed |
|---|---|
| `0 - x`, `2 * x` | yes: *integer arithmetic with an f64 right operand* |
| an integer argument to an f64 parameter (`f(3)`) | yes: *an integer stored into an f64/f32 slot keeps its integer bits* |
| an integer stored into an f64 local | yes, the same |
| an untyped builtin result compared as an f64 | yes: *comparison mixes f64 and integer operands* |
| an f64 compared with an integer | yes, the same |
| `if (x)` on an f64 (true for −0.0) | **no**: CLAUDE.md now forbids it |

So the warning-free `cyrius test` gate catches six of the seven. The open
`field-store-of-struct-call-copies-a-field-argument` miscompile still reproduces at the pin (7 of 12 forms wrong, no
diagnostic). The workaround (bind the call to a local, then store) is a CLAUDE.md rule.

### Probe 6: names (`p6_names/`)

- **`mod us;` is unusable for a bundle.** Its scope runs to the end of the compilation unit, past the included file,
  so it mangled the consumer's own `main` into `us_main` and the build failed. No form ends it, and the compiler's
  own tests only ever use it at the end of a file. Inside the module a bare call to another of its fns doesn't
  resolve without a `use`, and globals aren't mangled (`us_GLOBALV` is undefined).
- **A collision with kimiya's bundle** (`include "../kimiya/dist/kimiya.cyr"` plus a ushma-style
  `ideal_gas_pressure`): *duplicate fn 'ideal_gas_pressure' (last definition wins)*, and here a hard error because
  kimiya's returns a `Result` and this one an f64. With matching signatures it would have compiled, and the last
  definition would silently have won.
- **The stdlib shares the namespace too.** cr_verify's probe had to rename its `run`, which collided with
  `lib/process.cyr`'s `run` (pulled in by sandhi's dependencies).

So P6 is a **written `us_` prefix** on every public function, with `US_` on constants, enum members and error codes
(ADR 0001 amendment).

### Probe 8: span cost (`p8_span_cost.bcyr`)

`sakshi_span_enter` / `_exit` have **no level check**: they read the clock, push the span stack and emit every call
(by default a formatted line to stderr). Around `n·R·T/P`:

| Variant | ns per call |
|---|---|
| plain | 8.1 (Rust 1.4.0's `state/ideal_gas_volume`: 3.7) |
| level-gated span (`if (level >= SK_DEBUG)` around enter and exit), DEBUG filtered out | 9.7 |
| sakshi span into its ring buffer (its cheapest output) | 192 |

So ushma's spans go through a level-gated `_us_span_enter` / `_us_span_exit`, the Cyrius form of Rust's filtered
`#[tracing::instrument(level = "debug")]`: about 1.6 ns when DEBUG is off.

### Probe 3: wide results (`p3_wide_results.bcyr`)

A CycleResult-shaped record (a kind and six f64s), 10^6 calls:

| Shape | ns per call | heap per call | error channel |
|---|---|---|---|
| `fn f(…, out: *R): Result`, Ok(0) / Err(code) | 14 | 0 | yes |
| `fn f(…): Result`, Ok(a fresh record) | 25–29 | **56 B, never freed** | yes |
| `fn f(…): R` by value | 13–14 | 0 | no |

So results come back through a caller's out-pointer with a value-form `Result`. All three gave correct values. (An
untyped word becomes a typed pointer through a one-line cast helper, impetus's idiom; a bare assignment warns.)

### Probe 4: point lists (`p4_point_lists.bcyr`)

A 200-point diagram, built 10^4 times:

| Shape | µs per diagram | heap per diagram |
|---|---|---|
| vec of 16-byte point records | 7.0 | 7,192 B |
| two f64 vecs, fresh | 6.6 | 7,984 B |
| two f64 vecs, reused (`vec_truncate(v, 0)`) | 5.3 | 0 |
| caller's flat f64 buffer, count returned | 2.0 | 0 |

So `cycle_ts_diagram` / `cycle_pv_diagram` take a caller buffer (with a too-small error) or caller vecs they
refill; a fresh allocation per call leaks about 8 KB.

### Probe 2: memory (`p2_memory.cyr`)

| Per call | Heap |
|---|---|
| hisab `calc_integral_simpson`, 200 steps (debye_cv's integral) | 0 B |
| hisab `calc_lerp` | 0 B |
| a 100-node explicit grid step, fresh scratch | 800 B, never freed |
| the same, a growable arena reset each step | 0 B |
| the same, scratch allocated once | 0 B |

So the open `no-scoped-allocator-for-alloc` issue (hisab allocating per call) doesn't reach ushma's two hisab calls,
which are scalar. Stepped state keeps its scratch in the object, or in an arena it resets each step.

### Probe 5: steam lookups (`p5_table_lookup.bcyr`)

On the generated column tables, the search and interpolation alone: saturated by T (binary search over 42 rows, 9
lerps) 77 ns; superheated by (T, P) (tier and row search, 3 lerps) 43 ns. Rust's whole functions take 18.2 ns and
31.4 ns. Cyrius doesn't inline, so the lerp calls dominate; this is M3's optimisation target (inline the lerps,
read each row pair once). Speed is measured, not gated.

### Probe 1: Simpson against Rust hisab (`p1_p9_hisab.cyr`, `probe_hisab`)

hisab 3.4.1's `calc_integral_simpson`, called through a function pointer, against `hisab::calc::integral_simpson` 1.4.0
on 3,000 seeded intervals. The integrand is x⁴/(1 + x)², with + − × ÷ only, so any difference is the integrator's:

| Rows | Bit-identical |
|---|---|
| all, 3,000 | 1,942 |
| n = 200 (debye_cv's), 1,152 | 763 |
| odd n, 371 | 248 |

The worst distance is 5 ulp. The two integrators sum in a different order, so `debye_cv` is **class D** (relative
≤ 1e-12, port plan §5), not B. The callback form works, and probe 2 measured it at 0 B per call.

### Probe 9: network solves (`p1_p9_hisab.cyr`, `probe_hisab`)

The probe generated 2,178 seeded connected networks: a chain through every node plus extra edges, R log-uniform over
1e-3 … 1e14, and one to three fixed nodes. Each system was built and row-scaled as 1.4.0's `ThermalNetwork::solve`
builds it, and the copy was asserted bit-identical to `solve()` itself:

| Systems | hisab 1.4.0 | `ganita_mat_gaussian_elim` | `ganita_mat_lu` + `_lu_solve` |
|---|---|---|---|
| 2,000 that 1.4.0 solves | solved | 1,741 bit-identical, **259 refused** | **2,000 bit-identical** (37,424 unknowns, 0 ulp) |
| 178 that 1.4.0 refuses | `SingularPivot` | 178 refused | **178 refused** |

So LU reproduces 1.4.0's answers and its singularity decisions on every system:
- **Why LU agrees.** LU refuses when |pivot| ≤ 1e-12 · max|aᵢⱼ|, and 1.4.0 when |pivot| < 1e-12 (`EPSILON_F64`). After
  row scaling, every diagonal is exactly 1 and every other entry is at most 1 in magnitude. So on ushma's matrices the
  two are the same test, apart from a pivot of exactly 1e-12.
- **Why elimination refuses more.** Its scale also spans the right-hand side, temperatures up to 1,000 K, so it refuses
  259 systems that 1.4.0 solves.
- **The leak.** `ganita_mat_lu_solve` allocates its forward-substitution vector on every call (`alloc(n * 8)`: 320 B at
  n = 40, never freed), even when the factors, pivots and solution are reused.
- **The decision.** P4 moves to LU, class B (ADR 0003 amendment). The scratch allocation is filed upstream as an `_a`
  variant (§8).

### Probe 7: the daimon registration on sandhi (`p7_sandhi_post.cyr`, `p7_daimon_stub.py`, `probe_ai`)

Both clients ran against a loopback stub that answers as daimon 2.5.6 does and records each raw request. The oracle's
`DaimonClient::register_agent` (`probe_ai`) and sandhi 1.13.7 compare like this:

| | Rust 1.4.0 (reqwest) | sandhi |
|---|---|---|
| request line | `POST /v1/agents/register` (the P8 defect: the stub's 404) | `POST /v1/agents` (P8) |
| body | 96 B, `{"capabilities":[…],"name":"ushma"}` (`json!` sorts the keys) | the same bytes, once the port writes serde's key order |
| host, content-type, content-length, authorization (`Bearer …`), accept (`*/*`) | sent | the same values; Accept is set explicitly |
| other headers | none | `User-Agent: sandhi/1.13.7`, `Accept-Encoding: identity`, `TE: trailers`, `Connection: close` |

Header names differ only in case (reqwest lowercases them). A 201 comes back with its body. A refused connection is
status 0 with `err_kind` 2.

**Timeouts.** The test server accepts the connection, then sends nothing for 3 s:

| Options | Result |
|---|---|
| `total_ms` 1000 | 200 after 3 s: the deadline doesn't bound a read that is blocked waiting for the first byte |
| `total_ms` + `read_ms` 1000 | `err_kind` 4 (timeout) after 1 s |
| `total_ms` + `idle_ms` 1000 | 200 after 3 s |

So the client sets `read_ms` as well as `total_ms`, both 30 s (reqwest's `timeout(30 s)`), and the gap is filed
upstream (§8). The results are the same on x86_64, PE (wine) and aarch64 (qemu).

### Probe 10: the manifest and both bundles (`p10_manifest.sh`)

The probe ran in a scratch copy (`build/p10/`):
- `[lib]` holds the generated `src/` modules plus a stand-in that calls hisab (Simpson, lerp), ganita (LU), sakshi, log
  and bayan.
- `[lib.ai]` holds the same, plus the sandhi client.

**sakshi twice.** Every resolve warns `refusing to overwrite stdlib leaf 'sakshi'`: ushma's `cyrius deps`, `distlib
--all` and `distlib --check`, and every consumer's own `cyrius deps`. The cause is hisab 3.4.1's `[deps.sakshi]` package,
which arrives beside the stdlib leaf that log and sandhi need.
- The three copies are byte-identical (sha256 `8a819554…`), and the stdlib copy wins: the vendored leaf, the 6.7.18
  snapshot and the 2.5.10 package.
- hisab is a production dependency here (debye_cv, the steam lerps), so prakash's way out (`scope = "test"`) doesn't
  apply. Only hisab can retire it (§8).

**The bundles.** `distlib --all` writes both, each with its compile-verified requires block, and `--check` reads both
as current:

| Bundle | Size | Sidecar leaves |
|---|---|---|
| `dist/ushma.cyr` | 235,305 B | `log bayan` |
| `dist/ushma-ai.cyr` | 236,341 B | `log bayan sandhi` |

The sidecars list only ushma's own leaves. math, ganita, sakshi and the rest come with hisab, which a consumer gets
through ushma's `[deps.hisab]` without declaring it (vendored as `lib/hisab.cyr`, commit-pinned).

**Consumers.** A consumer project declares `[deps.ushma]` with the bundle as its module, and either the sidecar's
leaves or `stdlib = []`. Both forms build and run on x86_64, PE and aarch64:
- the core consumer: all 7 dependency calls answer;
- the ai consumer: its POST gets a 201 (6 of 6 at the stub).

One PE warning comes with `[lib.ai]`, from the vendored stdlib: `lib/dynlib.cyr:674: syscall 5 … is not routed on
CYRIUS_TARGET_WIN=1`. The gates already filter `^warning:lib/`, and it is noted upstream.

| Consumer (DCE) | x86_64 | PE | aarch64 |
|---|---|---|---|
| `[lib]` | 786,920 B | 3,457,024 B | 3,588,240 B |
| `[lib.ai]` | 1,617,096 B | 5,151,744 B | 5,290,744 B |

### Probe 11: JSON (`p11_json.cyr`, `p11_json.sh`, `probe_json`)

serde_json 1.0.154 wrote 1,148 documents over the 28 types:
- 131 base documents: every preset, every cycle, grids, networks, steam entries, both configs and every enum variant;
- 1,017 variants of one value per type, in 71 kinds: malformed, duplicate, unknown and missing fields, numbers,
  strings, shapes and enum forms.

Each document carries serde_json's verdict and the value it read. bayan 1.11.1's `bayan_json_v_parse_buf` read every
one, and its tree was flattened into the oracle's token stream: keys in order, decoded strings, every float's bits.

**Where both read a document, bayan's tree is serde_json's**, with one exception: bayan reads the integer `-0` as +0,
where serde_json reads −0.0 into an f64 (20 documents). Their verdicts on what is JSON differ in six cases:

| Document | serde_json | bayan |
|---|---|---|
| a duplicate key in an unknown field, or nested inside one | ignored | refused: `duplicate key` |
| nesting past 128 levels inside an unknown field | read | refused: `nesting too deep` |
| an integer ≥ 2^63 (an f64 field, or a usize up to u64::MAX) | read | refused: `integer is out of range for i64` |
| a raw control character in a string | refused | parsed |
| invalid UTF-8 in a string | refused (typed) | parsed |
| `1e400` | refused: `number out of range` | parsed as +inf |

Everything else agrees:
- **Both refuse:** a truncated document, trailing data, two documents, a BOM, trailing commas, leading zeros, `+1.5`,
  `.5`, `1.`, NaN, Infinity, bad escapes and lone surrogates.
- **Both read:** whitespace, unknown fields, 100-deep nesting, exponent forms, underflow to 0 and `-0.0`.
- **The semantic cases parse in bayan,** and the decoders apply serde's rules to them: missing fields, `null`, wrong
  types, enum and array shapes, and a struct written as an array (serde's sequence form, which serde accepts).

**Floats** (160,378 doubles: every f64 in the base documents, every power of two, the powers of ten and their
neighbours, the printers' form thresholds, small integers, 100,000 random bit patterns and 50,000 short decimals):

| | Differs on |
|---|---|
| impetus's `fmtf.cyr` (sha256 `1d925be3…`), serde_json form vs serde_json's text | 0 |
| `fmtf.cyr`, Display form vs Rust's `{}` | 0 |
| bayan's own printer (Grisu2) vs serde_json's text | 6,276 (1,402 of them longer than shortest) |
| `bayan_f64_parse(serde_json's text)` vs the bits written | 0 |
| serde_json's own default parse of its text vs the bits written | **35,970 of 160,320**, by 1–2 ulp |

serde_json's default float parse is best-effort, so the oracle crate enables `float_roundtrip`, as impetus's does. All
160,320 texts and all 130 encodable base documents then read back exactly. Writing is the same in both modes.

**`#derive(Serialize)`** (P7's alternative), on StatePoint, ThermalMaterial and Phase:
- **It accepts what serde refuses** (49 of its 51 disagreements): truncated documents, trailing data, a BOM, trailing
  commas, duplicate fields, missing fields (read as 0), `{}`, `null`, NaN and Infinity (read as NaN), `1e400`, leading
  zeros, `+1.5`, `.5`, `1.`, and a string or a bool for an f64 (0).
- **It refuses** serde's sequence form (`[300.0,…]` returns 0).
- **Its f64 text is bayan's printer:** `9223372036854776000.0`, where serde writes `9.223372036854776e+18`.
- **It faults on missing strings.** A document without a `Str` field leaves the field 0, and the derived writer then
  faults on it.
- **Enum names are the constants'.** An enum writes `"US_PHASE_SOLID"` where serde writes `"Solid"`, and it can't read
  `"Solid"`. A variant name over 31 bytes is a compile error (`#derive field name too long`).

So P7 stands: hand-written codecs on bayan's tree, with the ADR 0005 amendment's rules. The summaries are identical on
x86_64, PE and aarch64.

## 4. M1 (2026-11-11 to 2026-11-12)

The harness's summary at the end of M1, identical on x86_64 ELF, `--bounds`, PE (wine) and aarch64 (qemu):
`8 modules, 0 failing | rows: 59803 ok, 0 failed, 0 measured, 0 pending, 39 accepted (ADR 4: 34)`.

- **fmtf** (M1a): 26,088 rows, every one ok. The vendored printer writes Rust's `{}` and serde_json's text for 13,044
  doubles. `validate.py` checks each row independently (read-back, shortest digits, closest, form).
- **material** (M1b): 2,927 rows.
  - The presets: 11.
  - `diffusivity` and `volumetric_heat_capacity`: 1,410 each, 0 ulp.
  - `to_json`: 19 documents, byte for byte.
  - `from_json`: 77 documents. 72 are ok, and 5 are accepted under ADR 5, which are exactly its mapped divergences:
    - a duplicate key inside an unknown field, and another nested in one: refused, where serde_json reads them;
    - an unknown field nested 200 deep: refused (bayan's cap is 128);
    - an integer ≥ 2^63 for an f64: refused;
    - an integer `-0`: read as +0, where serde_json gives −0.0.

    The harness accepts such a row only when bayan's own error is one of the three mapped refusals, or the document
    holds an integer `-0`.
- **transfer, part 1** (M1c): 7,217 rows over 18 functions.
  - **Class B** (conduction to boundary layers): every row bit-identical, the 233 refusals included (each the same
    Rust variant).
  - **Class C** (lumped capacitance, Dittus–Boelter, Churchill–Chu, the thermal boundary layer): 0 ulp against the
    corrected oracle. glibc 2.44's `pow` misrounds inside 4 rows, 2 in Dittus–Boelter and 2 in Churchill–Chu
    (`transfer.cr.tsv`, each call listed). The port matches MPFR there, and the oracle's own results are 1–2 ulp off.
  - **`validate.py`'s models** recompute every transfer row in Rust's order. With glibc's primitives all 7,217 match;
    with MPFR's, they write the corrections.
- **transfer, part 2** (M1d): 7,883 rows over 14 functions (fins, LMTD, ε-NTU, view factors), so 15,100 in all.
  - **The grid** adds each function's branch switches to the edges: LMTD at ΔT₁ = ΔT₂, 1 and 2 ulps apart, and at
    |ΔT₁/ΔT₂ − 1| = 1e-10 and its neighbours; ε-NTU over NTU 0…100 × C_r 0…1, with C_r at 1e-30 and 1 − 1e-10 and
    their neighbours; the parallel-plate factor across max(X, Y) = 0.01; fin efficiency at m·L = 1e-30; the
    perpendicular factor at aspect ratios where its clamp acts.
  - **Class B** (fin parameter, fin effectiveness, the two heat rates, NTU, coaxial disks): every row bit-identical,
    the 99 refusals included.
  - **Class C** (the fin heat and efficiency, both LMTDs, both effectivenesses, the parallel and perpendicular
    factors): 0 ulp against the corrected oracle, the 209 refusals included. glibc misrounds inside 4 rows, 3 `exp`
    (two in parallel-flow effectiveness, one in counter-flow) and 1 `atan` (the parallel-plate factor), so
    `transfer.cr.tsv` has 8 rows. The port matches MPFR there.
  - **`validate.py`** models all 32 functions: 15,100 rows reproduced with glibc's primitives.
- **The review** (M1d) changed two things, and every row above is unchanged by them:
  - `_us_finite_gt` / `_us_finite_ge` are one branch-free expression, `(x > bound) & (x < +∞)`, which `#inline` takes
    (three checks: 21 → 6 ns);
  - Rust's `powi(2)` and `powi(4)` are written as the products `__powidf2` forms, x·x and (x·x)·(x·x).

  The numbers are in `docs/benchmarks-rust-v-cyrius.md`.
- **Surface parity** (`scripts/surface_parity.py`): every public item of error (19), logging (2), material (16) and
  transfer (34) has its Cyrius name, and the 7 public constants of later modules have theirs. A missing name fails
  it, as checked by renaming one.
- **Tests** (`scripts/rust_test_ledger.py`, `docs/development/rust-test-ledger.md`): all 96 unit tests of error,
  validate, logging, material and transfer are ported, and the 6 integration tests that call only transfer and
  material (`tests/integration.tcyr`). The other 377 are counted under their milestones.

## 5. M2 (2026-11-12)

The harness's summary at the end of M2 is `9 modules, 0 failing | rows: 74377 ok, 0 failed, 0 measured, 0 pending, 46
accepted (ADR 4: 36)`, identical on x86_64 ELF, `--bounds`, PE and aarch64.

- **state, part 1** (M2a): 4,250 rows.
  - The presets and `ALL_GASES`: 9.
  - **Class B** (the ideal gas law three ways, van der Waals, isobaric work, Z, the reduced coordinates): every row
    bit-identical, refusals included. Van der Waals runs V across nb ± 3 ulps, so the V − nb > 0 refusal switches
    on the row where Rust's does.
  - **Class C** (isothermal work's ln, the adiabatic temperature's pow): 0 ulp against MPFR, and glibc misrounds
    none of these rows, so there is no `state.cr.tsv`.
  - **`GasData`'s JSON:** 18 `to_json` documents byte for byte; 78 `from_json` documents, 73 ok and 5 accepted under
    ADR 5, the same mapped divergences as material's (two duplicate keys in an unknown field, deep nesting, an
    integer `-0`, an integer ≥ 2^63).
  - **`validate.py`** reproduces all 4,145 function rows with glibc's primitives.
- **state, part 2** (M2b): 6,886 more rows, 11,136 in all.
  - **The cubic equations:** each gas at 11 temperatures from 0.3 T_c to 10 T_c (0.99, 1.0, 1.01 T_c among them) ×
    molar volumes from the co-volume b ± 2 ulps to 1 m³/mol, so the V_m > b refusal switches on the row where Rust's
    does. Redlich–Kwong is class C (T_c^2.5), Peng–Robinson class B (√ only): all 3,350 rows of the two pass, and so
    do their parameter rows (Redlich–Kwong's pair, Peng–Robinson's triple).
  - **Pitzer–Abbott Z** over T_r 0.3…5 × P_r 0…10 × five ω, out to where the correlation gives Z ≤ 0 and refuses:
    0 ulp against MPFR. glibc's `pow` misrounds T_r^4.2 inside one row, the first entry of `state.cr.tsv`; the port
    matches MPFR there.
  - **Kay's rules:** 233 mixtures × 3 rules, class B, every row bit-identical, the refusals included (unequal and
    empty lists, NaN, negative and out-of-range fractions, sums across the 1e-10 tolerance, non-finite values).
  - **Surface parity:** state 36 of 36.
- **entropy** (M2c): 3,454 rows over 9 functions (class A 115, B 1,970, C 1,369; 661 refusals).
  - **Class B and A** (heat transfer's entropy, both Carnot limits, Helmholtz, Gibbs, the Clausius check):
    bit-identical. The Carnot rows put T_cold at T_hot and 1–2 ulps either side at 300 K, 1 K, 1e-300 and 1e300, so
    the T_cold < T_hot refusal switches where Rust's does.
  - **Class C** (the ideal-gas and isothermal changes, mixing): 0 ulp against MPFR. glibc's `log` misrounds inside
    one ideal-gas row, `entropy.cr.tsv`'s only entry; the port matches MPFR there. Mixing runs 344 lists, subnormal
    fractions and sums across the 1e-10 tolerance among them.
  - **Surface parity:** entropy 9 of 9. **Tests:** all 23 of entropy's and the 2 entropy integration tests; every
    test due at M2 is ported (ledger: 180 of 479).

## 6. M3 (2026-11-12)

The harness's summary at the end of M3 is `10 modules, 0 failing | rows: 132784 ok, 0 failed, 0 measured, 0 pending,
76 accepted (ADR 4: 46)`, identical on x86_64 ELF, `--bounds`, PE and aarch64.

- **phase** (M3a): 27,333 rows (class A 232, B 2,389, C 24,712; 6,054 refusals).
  - **The substances:** the 8 presets and 106 edge substances: each of Water's and CO₂'s ten properties at 0, −1,
    NaN, ±∞, a boiling point above the critical point or below the triple point, a sublimer whose boiling point is
    above or at its triple point, and a triple point at and above 1 atm.
  - **The curves** (vapor and sublimation pressure, the sublimation latent heat): each substance at temperatures
    across every join, the triple, melting, boiling and critical points ± 1 ulp, and past both ends. 0 ulp against
    MPFR; glibc misrounds none of these rows.
  - **`phase_at`:** 10,797 points. At every join temperature each preset is asked at the pressure Rust's own curve
    gives there and 1 ulp either side, so each boundary decision (solid or gas, liquid or gas, supercritical) is
    tested on the row where it flips. Every row matches.
  - **The heats:** `heat_for_phase_change` runs every substance over ranges that start, end and cross on the
    melting and boiling points ± 1 ulp, both ways.
  - **JSON:** `Phase` as serde writes it (a string) and reads it (a string, or `{"Variant":null}`): 26 rows.
    `SubstanceData`: 15 `to_json` and 68 `from_json` documents, 5 accepted under ADR 5's mapped divergences.
  - **A predicate found in porting:** `vapor_pressure` checks T against the substance's own triple point, which a
    caller can set to −∞. The fast `_us_finite_ge` answers 1 for x = bound = −∞ where Rust's `finite_ge` answers
    false, so a data-dependent bound uses `_us_finite_ge_any`, exact for every bound.
  - **Surface parity:** phase 29 of 29, its enum members included.
- **steam, Region 4 and the saturated table** (M3b): 14,025 rows (class B 13,880, A 145; 2,478 refusals).
  - **Region 4:** the pressure equation over 273.15 … 647.096 K (1,500 seeded points, every table row's temperature
    ± 1 ulp, the limits ± 2 ulps) and the backward equation at each resulting pressure ± 1 ulp, at the range's ends ± 2
    ulps and at every row's pressure. Bit-identical: it is algebraic with √.
  - **The lookups:** by temperature and by pressure at every table row ± 1 ulp and midway between rows, seeded points,
    and the edges. Bit-identical, hisab's `calc_lerp` included.
  - **Quality:** each of 74 saturated states (the critical row among them, where v_g = v_f and h_fg = 0 refuse) at
    its liquid and vapor values, midway, past them by the 1e-9 round-off ± 2 ulps and at x = 1 + 2e-16. Wet steam at
    x across [0, 1] and just outside. Bit-identical.
  - **JSON:** `SaturatedEntry` and `WetSteamProperties`, 145 rows, 10 accepted under ADR 5's mapped divergences.
- **steam, superheated** (M3c): 17,088 rows more, 31,113 in all.
  - **The lookup** (10,999 rows) at every tier pressure ± 1 ulp, between tiers (the geometric midpoint and a
    quarter of the way), and the range's ends; at every table temperature ± 1 ulp, the midpoints between rows, and
    around each pressure's saturation temperature, where the tier's saturated-vapor anchor takes over. 0 ulp against
    MPFR; glibc misrounds a ln or an exp inside 6 rows.
  - **`superheated_by_entropy`** (6,037 rows) at each of those pressures over the entropy of every breakpoint ± 1 ulp,
    the midpoints, and below s_g (wet) and above the range. 0 ulp against MPFR; 4 rows inherit a glibc misround from
    an intermediate lookup. The breakpoints are sorted by insertion, the same order as Rust's `sort_unstable_by
    (total_cmp)` for these finite positive temperatures.
  - **`steam.cr.tsv`:** 10 rows (log 5, exp 5). **Surface parity:** steam 19 of 19. **Tests:** all 46 of steam's and
    M3's 5 integration tests (ledger: 275 of 479, every one due).

## 7. M4 (2026-11-12)

At the end of M4 the harness's summary is `11 modules, 0 failing | rows: 138363 ok, 0 failed, 0 measured, 0 pending,
104 accepted (ADR 4: 49)`, identical on x86_64 ELF, `--bounds`, PE and aarch64 (after M4a: 135,612 ok and 87 accepted;
after M4b: 137,941 and 92).

- **cycle, the ideal-gas part** (M4a): 2,839 rows (class A 144, B 747, C 1,948; 395 refusals).
  - **The helpers:** the isochoric and isobaric heats and the adiabatic work, on seeded grids and every argument at
    each edge, are bit-identical. `adiabatic_temp_from_pressure` has 0 ulp against MPFR, each refusal checked in
    Rust's order.
  - **The cycles:** Otto, Diesel and Brayton over grids of r (or r_p), γ, T₁ and the heat input. Diesel's cutoff
    ratio runs at r ± 1 ulp, where `rc >= r` starts refusing. Brayton's T₃ runs at the T₂ it implies ± 1 ulp, where
    `T₃ <= T₂` starts refusing. Each row carries the whole result: its kind, four state points (20 words), four
    processes and six numbers. 0 ulp against MPFR. glibc's `log` misrounds ln(T₃/T₂) inside one Otto row
    (`cycle.cr.tsv`), and the port matches MPFR there.
  - **JSON:** `StatePoint`, `ProcessKind`, `CycleKind` and `CycleResult`, 144 rows. 10 are accepted under ADR 5's
    mapped divergences: 5 for each struct decoder.
  - **The result's shape** (ADR 0002 row 10): the caller owns it, and its vecs are refilled in place. Parity compares
    every word the result holds, so the shape has no mapped rows.
  - **Found in porting:** typed-pointer arithmetic. `out + 8·k` on a `*UsStatePoint` steps 8·k *points*, not bytes.
    The first build wrote past the result, which showed as a SIGSEGV and as wrong state points. The fuzz harness's
    `fz_substance` read past its stack struct the same way, with nothing flagging it, and is fixed. CLAUDE.md now has
    the rule, and every byte offset goes through an untyped copy.
  - **Allocation:** Rust aborts when an allocation is refused. The port returns `Err(US_ERR_OUT_OF_MEMORY)` (code 18,
    appended). `tests/cycle.tcyr` refuses each allocation of the result's init, an analysis's first grow, the two
    push accessors and every decoder allocation in turn. Each refusal is an Err, never an abort.
  - **Surface parity:** cycle is scheduled until M4c. Probed as ported, it has 29 of its 44 items, and the missing
    15 are M4b's and M4c's.
- **cycle, the steam cycles** (M4b): 2,334 rows more, 5,173 in all (M4b's: class A 53, B 213, C 2,068; 1,140
  refusals).
  - **`rankine_cycle`** (1,482 rows): seven condenser pressures, from the table's first to 500 kPa, against every
    tier, every midpoint between tiers, 20 MPa and the critical pressure. Each combination is tried saturated and at
    six superheats. On top of that grid:
    - each tier temperature ± 1 ulp on three tiers, and each tier's saturation temperature ± 1 ulp;
    - the boiler at the condenser pressure ± 1 ulp, and the table's ends ± 1 ulp;
    - the superheat where the turbine exhaust leaves the wet region (s₃ = s_g at the condenser, bisected) ± 2 ulps.
      On four pairs the switch lies inside the table. At 100 kPa it goes from wet to superheated with continuous T₄.
      At 47.39 kPa and 7.384 kPa the superheated side is 1.4.0's `SuperheatOutOfRange`, because that condenser
      pressure lies between tiers or below them;
    - seeded draws, and every argument at the edges, the superheat's `Option` among them (`n:` or `f:`).
    Every row is 0 ulp against MPFR, and glibc misrounds none.
  - **`refrigeration_cycle`** (586 rows): nine evaporator pressures against the tiers and six more condensers, the
    condenser at the evaporator ± 1 ulp, the table's first pressure ± 1 ulp, and, on four condensers, the evaporator
    where the compressor exit enters the superheated table (bisected) ± 2 ulps: two refusals, then three results.
    Plus seeded draws and the edges. 0 ulp against MPFR.
  - **`heat_pump_cop`** (213 rows, class B) and **`RefrigerationResult`'s JSON** (53 rows, 5 accepted under ADR 5's
    mapped divergences).
  - **Found in porting: the sign of zero.** The ulp line puts +0 and −0 at one point, so a class B or C row whose zero
    had the other sign passed as 0 ulp. Six ports of Rust's f64 `sum` started at `0.0 - 0.0`, which is +0.0, while
    Rust's starts at −0.0. That made 5 rows wrong (an empty series resistance; Kay's three rules over a −0.0 product),
    all passing. The harness now compares a zero's sign in every class. The sums start at `_US_NEG_ZERO`, and `_us_neg`
    is Rust's unary minus, which the refrigeration cycle's `net_work: -w_comp` needs.
  - **Found in porting: a stale ADR 5 flag.** It was reset only on the material, state and phase routes, so a failing
    row of another module after a JSON row would have been accepted as ADR 5. The tightened check showed it, by
    accepting the two series rows; the flag is now reset per row.
  - **Surface parity:** probed as ported, cycle has 35 of its 44 items. The missing 9 are M4c's.
- **cycle, comparison and diagrams** (M4c): 434 rows more, 5,607 in all (M4c's: class A 115, B 75, C 244).
  - **`compare_cycles`** (75 rows, bit-identical): every cycle's results between their own hottest and coldest states
    and between 300 and 250 K, plus a result relabelled as refrigeration (its efficiency a COP). Each limit runs at the
    edges and T_H at T_L ± 1 ulp, the switch to the 0 / 0 of non-physical limits, for a heat engine and for a
    refrigeration result. Also a label that differs from the result's kind, no entries, and eight at once.
  - **`cycle_ts_diagram`, `cycle_pv_diagram`** (122 rows each): 19 results at 0, 1, 2, 3, 5 and 10 points a process,
    and the 8 cycles' own at 50. The edited results reach each path's guard:
    - one process code for four states, and none;
    - no states, and one;
    - isothermal and isenthalpic processes;
    - γ 0 (steam's straight T-s lines) and γ NaN;
    - a zero, a NaN and a negative temperature (no exponential T-s path);
    - a zero volume and a negative pressure (no P-v hyperbola, ln V 0);
    - equal volumes and volumes 1 ulp apart, where |ln(V_a/V_b)| ≤ 1e-12 makes the isentrope a straight line;
    - an infinite volume and a NaN pressure.
    Every point is 0 ulp against MPFR. glibc misrounds a pow inside one row of each diagram.
  - **JSON:** `DiagramPoint` 54 rows and `CycleComparisonEntry` 61, 5 each accepted under ADR 5's mapped divergences.
  - **Surface parity:** cycle is PORTED, 44 of 44. **Tests:** all 59 of cycle's and the 3 remaining cycle integration
    tests; the ledger has 339 of 479, every one due through M4.

## 8. M5 (2026-11-12)

At the end of M5 the harness's summary is `12 modules, 0 failing | rows: 144841 ok, 0 failed, 0 measured, 0 pending,
123 accepted (ADR 4: 63)`, identical on x86_64 ELF, `--bounds`, PE and aarch64 (after M5a: 11 modules, 140,682 ok,
112 accepted).

- **chem** (M5a): 2,327 rows after the 13 preset rows, 2,340 in all (class A 113, B 1,563, C 664; 380 refusals).
  - **Hess's law and the Gibbs sum** (290 rows each, bit-identical): eleven named reactions and their reverses
    (methane, hydrogen, propane, CO and ethane combustion, ammonia and NO synthesis, and sides left empty), 200 seeded
    reactions, and each coefficient and each species of methane's combustion at the edges. A species is written by
    value, so NaN, ±∞, −0, f64::MAX and subnormal species sit beside the presets.
  - **ln K, K, Van 't Hoff:** seeded and at the edges, with ΔG° = ±0, where ln K = −ΔG°/(RT) carries the sign the
    tightened harness now checks. K's overflow and underflow and Van 't Hoff's overflow are found by bisection on the
    bit patterns at three temperatures, ± 2 ulps. 0 ulp against MPFR; glibc misrounds an exp inside 3 K rows
    (`chem.cr.tsv`).
  - **The flame temperature** (439 rows, bit-identical): nine named reactions at five initial temperatures and the
    edges; every coefficient of methane-air at the edges, so a bad reactant is reported before a bad product; species
    with zero, negative and NaN C°p and −∞ ΔH°f; an empty product side (C°p sum −0.0: `DivisionByZero`); 200 seeded
    combustions; and, for the reverse of methane's combustion, the initial temperature where T_flame crosses 0
    (bisected) ± 2 ulps.
  - **JSON:** `Species`, 21 `to_json` and 79 `from_json` rows, 5 accepted under ADR 5's mapped divergences.
  - **Surface parity:** chem 24 of 24. **Tests:** all 23 of chem's and its 3 integration tests (ledger: 365 of 479,
    every one due).
- **stat** (M5b): 4,170 rows (class B 1,350, C 2,468, D 352; 219 refusals).
  - **The scalar functions:** each seeded over its physical range and each argument of its base cases at the edges.
    The Boltzmann factor runs at E = ±0, S = k ln W at W = 1 ± 2 ulps, and the symmetry number at 0, 1, 2, 3, 12 and
    u32::MAX. Every class-B row is bit-identical, and every class-C row is 0 ulp against MPFR. glibc misrounds an
    expm1 inside 10 `partition_vibrational` rows and an exp inside 1 `boltzmann_probability` row (`stat.cr.tsv`).
  - **The vibrational partition function** where hν ≪ kT (ν = 1 Hz at 10⁶ K, the 1.4.0 regression) and where hν/(kT)
    underflows to 0, so −expm1(−0) = +0 is no denominator: `DivisionByZero`, as 1.4.0 refuses it.
  - **Einstein:** x at 500 ± 1 ulp, and where (eˣ − 1)² falls below 1e-30 (bisected) ± 2 ulps. Past x ≈ 354.9 the
    squared denominator is already ∞, so the formula gives 0 before the x > 500 cutoff does, in 1.4.0 and in the port.
  - **Debye** (class D, 352 rows): Θ/T at 0.01 and 50 ± 1 ulp, a sweep across the integrated range (0.005 … 1000),
    1.4.0's reference cases, 300 seeded points and the edges. The port's integral is hisab 3.4.1's
    `calc_integral_simpson` with a correctly rounded expm1 per sample. Against 1.4.0, 280 rows are bit-identical, 51
    are 1 ulp off and 7 are 2 ulp off, against the class's bound of 1e-12 relative (about 4,500 ulp). `validate.py`
    reproduces 1.4.0's own bits with its Neumaier Simpson transcribed and glibc's expm1.
  - **Surface parity:** stat 16 of 16. **Tests:** all 33 of stat's, and the last 3 integration tests (all 30 are
    ported; the ledger has 401 of 479, every one due).


## 9. M6 (2026-11-12)

After M6c the harness's summary is `13 modules, 0 failing | rows: 147023 ok, 0 failed, 0 measured, 0 pending, 152
accepted (ADR 4: 63)`, identical on x86_64 ELF, `--bounds`, PE and aarch64 (after M6a: 146,026 ok, 128 accepted;
after M6b: 146,288 ok, 138 accepted).

- **numerical, the 1D grid** (M6a): 1,190 rows (class B 1,073, A 117; 336 refusals). The parity is stateful: a step's
  row holds the grid before the step and the grid after it, so each of a trajectory's steps is checked from the
  oracle's own state, and an error cannot hide by compounding.
  - **Seven setups:** Fixed/Fixed (10 and 50 nodes), Fixed/Insulated, Fixed/Convective (Bi = 0.005), two convective
    ends (Bi = 1.43 and 0.00036), an insulated bar with a sinusoidal start, and the 3-node minimum with an h = 0
    convective end. Each runs 20 explicit steps at half the stable step, 20 Crank–Nicolson steps at 10 times it, and
    10 adaptive steps at 3.7 times it.
  - **The switches:** the explicit stability limit `Fo > Fo_max·(1 + 1e-12)`, bisected on the bit patterns, ± 2 ulps;
    the adaptive step at 1, 2 and 3 stable steps ± 1 ulp (the (1 − 1e-12) guard against a round-off sub-step); and
    its 10⁶ sub-step cap, bisected ± 2 ulps. Only the 10-node setup runs the cap, because `validate.py` recomputes
    every sub-step in Python. Crank–Nicolson at dt = 1e300, where the Thomas pivots stop being finite
    (`DivisionByZero`).
  - **Malformed grids**, built from Rust's public fields as a deserialized grid can be: fewer than 3 nodes, Δx or α
    zero, NaN, negative or infinite, a condition out of range, a NaN or infinite node. A NaN node is not refused, in
    1.4.0 or the port: it propagates.
  - **`new`:** node counts 0–10, each length, diffusivity and initial temperature at the edges, and 13 conditions at
    each end, a convective k of −0 among them.
  - **JSON:** `BoundaryCondition` (externally tagged: `{"Fixed":T}`, `"Insulated"`, `{"Convective":{…}}` or its
    sequence form), `Side`, and `ThermalGrid1D`, 117 rows, 5 under ADR 5's mapped divergences.
- **numerical, the 2D grid** (M6b): 272 rows more, 1,462 in all (M6b's: class B 189, A 83; 157 refusals).
  - **`solve_steady_state`** (106 rows): seven setups (5×5 fixed all round, 7×7 with two fixed sides, the 11×5
    convective slab of 1.4.0's analytic test at 1e-12, a 6×8 grid with Δx ≠ Δy and three kinds of side, the 3×3
    minimum, the 20×20 bench grid at 1e-4, and three convective sides, Bi 0, 0.2 and 1, under a fixed top). Each runs at a generous
    limit, at exactly the sweeps it converges in and one fewer (`Ok(n)` against "did not converge"), at 0 and 1
    sweeps, and, on the small ones, at every tolerance edge. Eleven malformed grids: a missing row, a short last row,
    an extra row, nx = 2, Δx = 0, Δy NaN, three bad conditions, and a NaN and an infinite node, which turn the field
    non-finite in the first sweep.
  - **`set_boundary`** (32 rows): every side × Fixed, Insulated, Convective and Fixed(NaN), on a usable 5×4 grid and on
    one missing a row. 1.4.0 writes nothing onto a mis-shaped grid, and nor does the port; a Fixed(NaN) side is
    written at once and refused at the solve, in both.
  - **The flat grid:** the port's rows are its nodes cut by nx, so a missing, short-last or extra row reads back as
    1.4.0 holds it. A ragged middle row cannot be held, and the oracle generates none. Three documents whose rows are
    not ny × nx are refused at decode, where 1.4.0 decodes them, and are accepted under ADR 2 by name.
  - **JSON:** 7 `to_json` and 76 `from_json` rows. 7 are accepted under ADR 5: the decoder's 5, and two `nx` values of
    2⁶³ and 2⁶⁴ − 1, which serde reads as a `usize` and bayan refuses. The oracle writes a `usize` past i64 as its
    decimal text.
  - **Surface parity:** probed as ported, numerical has 29 of its 36 items; the missing 7 are the network's (M6c).
- **numerical, the thermal network** (M6c): 749 rows more, 2,211 in all (M6c's: class B 476, A 273; 236 refusals).
  - **`solve`** (476 rows): 398 solutions bit for bit (9,202 temperatures at 0 ulp), 69 refusals alike, and 9 accepted
    under ADR 0002 row 16. The networks:
    - **Rust's six tests:** series, parallel, the unanchored triangle and island, R = 1e14 and garbage lists;
    - **every structure edge:** every node fixed (a later entry winning), a lone free node, a free node with no edge,
      self-loops on free and fixed nodes, repeated and reversed edges, an edge between two fixed nodes, and −0 K ends
      (node 1 at +0);
    - **every R and T edge** on the series network;
    - **400 seeded networks** drawn as probe 9 draws them. 100 of them have self-loops and repeated edges, and 50 have
      up to 120 nodes. Some are singular after row scaling, and those are refused alike.
  - **Overflow** (ADR 0002 row 16): a subnormal R overflows 1/R, and a large T overflows g·T. 1.4.0 returns NaN or ±∞
    temperatures for those 9 rows as a success, and the port refuses them. One of them is finite and wrong in 1.4.0:
    R = 2.2e-308 K/W beside 1 K/W should put node 1 at ≈ 400 K, and 1.4.0 says +∞. R = 1e308 and f64::MAX (a subnormal
    conductance) solve, bit for bit.
  - **`add_resistance` and `set_fixed_temperature`** (210 rows): on an empty network, a 3-node one and one with
    entries, every index edge (0, 1, n − 1, n, n + 1, 2⁶³ − 1) and every value edge.
  - **The stopgap** (ADR 0003, second amendment): the substitution over `ganita_mat_lu`'s factors gives
    `ganita_mat_lu_solve`'s bits on 600 seeded networks (537 solved, 10,221 unknowns, 0 bits apart; 63 refused by
    both, `tests/numerical.tcyr`). `validate.py` solves every row by its own transcription of hisab 1.4.0's
    elimination instead, and agrees on all 476.
  - **JSON:** 4 `to_json` and 52 `from_json` rows. 5 are accepted under ADR 5: the decoder's mapped refusals, two of
    them a `num_nodes` past 2⁶³. Malformed tuples (short, long, a float or negative index, a string or null R), both
    serde forms and an unknown field are among them.
  - **Surface parity:** numerical 36 of 36. **Tests:** all 27 of numerical's. The ledger has 428 of 479 ported, and the
    51 left are M7's.


## 10. M7 (2026-11-12)

After M7c the harness's summary is `16 modules, 0 failing | rows: 154256 ok, 0 failed, 0 measured, 0 pending, 192
accepted (ADR 4: 68)`, identical on x86_64 ELF, `--bounds`, PE and aarch64 (after M7a: 153,459 ok, 155 accepted; after
M7b: 154,134 ok, 186 accepted).

- **bridge** (M7a): 6,439 rows (class B 3,676, C 2,763), every one at 0 ulp. The 3 rows where glibc misrounds a
  `pow` (Kleiber's m^0.75) are accepted under ADR 4, the port giving the correctly rounded value. glibc misrounds
  one of the wet bulb's 3,716 `atan` calls, by 1 ulp, and that row's result is the same either way, so it needs no
  correction.
  - **The fallbacks**, each tried on both sides of its switch: m·c_p at 0, negative and under- or overflowing; K =
    1 ± 12 ulps across `|ln K| < 1e-15` (1 + 4 ulps gives 0, 1 + 5 ulps a temperature; below 1 the switch is
    between 9 and 10 ulps); the altitude where T reaches 0, ± 2 ulps; η at 0, at 1 ± 2 ulps, above 1 and NaN; the
    activation at and across 0 and 1; the wet bulb's clamp near saturation over a 13 × 8 grid of temperatures and
    humidities. The signed zeros of `max(−0, 0)` and of `−ΔH·ṅ` at ΔH = +0 are compared bit for bit.
  - **The ranges:** each conversion is seeded over its physical range (Stull's fitted range and 200 draws outside it,
    turbulent pipe flow, human physiology), then each argument of its base cases at every edge value.
  - **Surface parity:** bridge 16 of 16. **Tests:** all 31 of bridge's. The ledger has 459 of 479 ported, and the 20
    left are soorat's 13 and ai's 7 (M7b, M7c).
- **soorat** (M7b): 706 rows (class B 215, C 128, A 363), every one at 0 ulp. The 2 cycle-diagram rows where glibc
  misrounds a `pow` are accepted under ADR 4, as M4c's diagram rows are, and 29 decoder rows under ADR 5.
  - **The heatmap and flux field** (141 rows) run on 39 2D grids: M6b's seven setups before and after their solves,
    and the edits a deserialized grid can hold. Those are a missing last row and two missing rows, a short last row, an
    extra row, all rows gone, ny past, short of or at 0, one-cell-wide x and y axes, the 1 × 1 and empty grids, a NaN
    and a ±∞ node, an all-NaN field, and two signed-zero fields, whose bounds must land on Rust's −0 or +0. The flux
    also runs with Δx at 0, NaN and −0.5, Δy at +∞ and −0, and the conductivity at every edge. `validate.py` reads
    each grid as Rust's rows, so the port's flat cut by nx is checked against Rust's layout, not its own.
  - **The profile** (37 rows): M6a's setups, each also after 5 explicit steps, its 13 malformed grids, and all-NaN,
    signed-zero and ±∞ fields, laid out on three frames (one of NaN, ±∞ and −0 components).
  - **The cycle diagram** (128 rows): M4c's 19 sample results, edited ones among them, and Rust's own Otto test, at 0,
    1, 2, 3, 5 and 20 points a process (and 50 for the first 8).
  - **The network graph** (37 rows): Rust's two test networks, a solved chain, the empty network, resistances with no
    nodes and indices past num_nodes, and every R edge (0, −0, NaN, ±∞, a subnormal, 2.2e-308 whose 1/R overflows,
    f64::MAX). Each runs with its temperature list short, exact, long and empty, with a NaN and ±0 list, and with its
    own solve where it solves.
  - **JSON:** 22 `to_json` and 341 `from_json` rows. The decodes are each type's documents, the shared variants of
    one of them (`json_cases.rs`: malformed, duplicate, unknown and missing fields, number, string and shape forms),
    and documents with arrays of the wrong length for a `[usize; 2]` or `[f64; 3]`, a float or negative
    dimension, a `null` where serde wants an f64 (a NaN bound's own document), a kind needing escapes (a tab, quotes,
    a backslash, U+0001, é, U+1D11E), a lone surrogate, a non-string kind, and both serde forms. The network graph
    has no scalar field for the integer variants to mutate, so its ADR 5 rows are 4: the three structural ones and
    an edge of 2⁶³, which serde reads as a usize and bayan refuses.
  - **Surface parity:** soorat 23 of 23. **Tests:** all 13 of soorat's. The ledger has 472 of 479 ported, and the 7
    left are ai's (M7c).
- **ai** (M7c): 128 rows, class A, every one ok (6 config decodes accepted under ADR 5).
  - **The registrations** (31 rows) are probe 7 made permanent. The generator runs 1.4.0's own `DaimonClient` (reqwest
    on a tokio runtime) against a loopback stub on a thread, and the harness runs the port's against the same stub
    in Cyrius (`tests/daimon_stub.cyr`, on a second thread), so each side's request is the bytes it really put on the
    wire, sandhi's included.
    - **Answers:** 201 and 200 with an id (7, 12, 0, −3, 2⁶³ − 1, and one beside a look-alike field); 401, 404, 405,
      409, 500 and a 302 without a Location; a truncated body, `ok`, an empty body, no id, an id of the wrong type, a
      `null` id, an array, a float id, and trailing bytes.
    - **Endpoints and keys:** an endpoint with one or three trailing slashes, a path prefix with and without them; no
      key, an empty key, a key with a tab, one with é, and the two reqwest refuses before connecting (CR LF, DEL).
      Then a refused connection.
    - **The comparison:** every request is method, path, the five headers by value, the other headers' names and the
      body. The port's path is mapped back to 1.4.0's (ADR 0002 row 6), and sandhi's four transport headers are set
      aside (row 8); nothing else is. The 2⁶³ − 1 id is 1.4.0's string and the port's integer, the same decimal.
  - **The configs** (97 rows): both defaults; five daimon and three hoosh configs written, escapes and an empty key
    among them; 87 decodes. Those are the shared variants and documents with a missing, `null`, numeric or array key,
    a missing or non-string endpoint, an unknown field, a lone surrogate, and both serde forms. A missing key is None,
    as serde reads an Option, but only in the object form: the sequence form needs both elements.
  - **What has no row:** a server that never answers (`read_ms` bounds it, row 7; 1.4.0's 30 s would cost 30 s a
    target), an endpoint holding a control byte (reqwest strips it, the port refuses it), and refused allocations.
    `tests/ai.tcyr` tests each.
  - **Surface parity:** ai 12 of 12. `surface_parity.py` now counts `pub async fn` methods, which it had missed
    (`register_agent`), and the `Default` and hand-written `Debug` impls. **Tests:** all 7 of ai's. The ledger has all
    479 of 479 Rust tests ported.

## 11. M8 (2026-11-12)

The five Rust examples are Cyrius programs in `docs/examples/`, built on `dist/ushma.cyr` as a consumer builds them.
Each one's output is its Rust example's, byte for byte, on x86_64 ELF, PE (wine) and aarch64 (qemu): 142 lines in
all. The lines are the examples' own computations at their printed precision: conduction, convection, radiation, the
ideal gas, every material's diffusivity, cooling curves, three cycles against Carnot, a wall's 4-hour cooling by
explicit steps, a fin array, an exchanger checked by ε-NTU, Dittus–Boelter, latent heats, the phase diagram,
Clausius–Clapeyron by bisection, and the substance table. `scripts/examples.sh --rust` reruns the Rust examples and
checks the committed `.expected` files are their output.

The printing is the examples' own (`docs/examples/print.cyr`), on the stdlib's `fmt_float_buf`. That routine rounds
the fraction in f64 rather than exactly, so a value whose decimal expansion sits on a tie at the printed digit could
print differently from Rust's `{:.N}`. None of the 142 lines does. It also writes a point and a digit at 0 decimals
(`123.0` for `{:.0}`), which the helper cuts.

## 12. 2.1.0 (2026-12-24)

cyrius 6.7.24, hisab 3.6.0. The code ushma carried for gaps upstream gave way to the stdlib's (CHANGELOG `[2.1.0]`), so
what sections 1 to 11 say of `src/mathx.cyr`, `src/fmtf.cyr` and the substitution over ganita's factors is how it was
until 2.0.1.

- **The corpus** is the one 2.0.0 was made with; no row was recorded again. The summary is `154363 ok, 0 failed, 0
  measured, 0 pending, 85 accepted (ADR 4: 68)`, where 2.0.1's was 154,256 and 192. The 107 rows between them are JSON
  documents 2.0.1 refused, or read with the wrong sign of zero, and 2.1.0 reads as serde does. Of ADR 5's 112 accepted
  rows 5 are left, each a count of 2⁶³ or more.
- **The correctly rounded functions** (ganita's `_cr` tier): 0 ulp on every class-C row, and no mismatch with MPFR on
  6,702,905 arguments, with the same bits on ELF, PE and aarch64 (`cr_verify.py`).
- **The f64 text** (`lib/float_text.cyr`): `fmt_float_serde` and `fmt_float_display` give serde_json's and Rust's bytes on
  all 160,378 doubles of probe 11 and all 26,088 rows of `fmtf.tsv`.
- **Networks:** 300,000 random networks through 2.0.1 and 2.1.0. 299,633 agree (199,075 solutions bit for bit, 100,558
  refusals), and the other 367, with temperatures within a few ulps of f64::MAX, are solved now (ADR 0003).
- **hisab 3.6.0** gives 3.4.1's bits on 20,000 seeded `us_debye_cv` and 40,000 seeded steam lookups.
- **Probe 10** (the consumers of each bundle, on ELF, PE and aarch64) and **probe 11** (serde_json's documents) were
  rerun on 6.7.24 and pass, with no warning on any target.
