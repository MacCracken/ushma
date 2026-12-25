# Benchmarks: Rust 1.4.0 against the Cyrius port

Speed is measured, not gated (CLAUDE.md). Each module's benchmarks join this record at its milestone.

- **Rust:** criterion 0.8 on the frozen crate at tag `1.4.0` (`rust-old/bench-history.csv`, commit `2688099`, run
  2026-11-12T02:59Z): 63 benchmarks.
- **Cyrius:** `cyrius bench tests/ushma.bcyr` on cyrius 6.7.18, x86_64 ELF (2.0.x; 2.1.0 has its own section at the end). Each operation runs in a batch of 10⁶
  (10⁵ for the JSON ones) through an indirect call (`fncall1`), so every Cyrius number includes the harness floor
  (the `noop` row) that criterion's inlined loop doesn't have.
- **Machine:** AMD Ryzen 7 5800H, Linux 7.2, both columns.

## M1

The Cyrius column is after M1d's review; "before" is the same benchmark before it (M1c's run for part 1, M1d's
first run for part 2).

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| noop (harness floor) | — | 4 | 4 | an empty fn through `fncall1` |
| material/diffusivity | 0.25 | 7 | 7 | k / (ρ·c_p); Rust inlines it to a constant-time load and divide |
| material/volumetric_cp | 0.25 | 7 | 7 | ρ·c_p |
| material/to_json | — | 4,567 | — | Cyrius only. Five f64 through fmtf's exact bignum printer (ADR 0005) plus the name; printing is off every step path |
| material/from_json | — | 4,351 | — | Cyrius only. bayan's tree on an arena reset per call, then serde's rules |
| span, DEBUG off | — | 11 | 11 | Cyrius only. `_us_span_enter` + `_us_span_exit`: two level tests (M0 probe 8 measured 1.6 ns of span on top of its function) |
| transfer/conduction | 13.1 | 23 | 31 | two finite checks and a level-gated span. Rust's 13 ns includes its own span |
| transfer/convection | 1.24 | 8 | 8 | h·A·ΔT, no checks |
| transfer/radiation | 9.95 | 25 | 50 | three checks, T⁴ twice, a span |
| transfer/resistance_series | 2.19 | 15 | 16 | five terms |
| transfer/resistance_parallel | 9.28 | 31 | 47 | three terms: a check pass, then the reciprocals |
| transfer/heat_stored | 0.99 | 9 | 9 | m·c·ΔT |
| transfer/diffusivity | 4.49 | 16 | 33 | four checks and a division |
| transfer/biot_number | 3.99 | 15 | 29 | |
| transfer/lumped_capacitance | 5.59 | 54 | 54 | correctly rounded exp (ADR 0004); glibc's exp is not correctly rounded |
| transfer/reynolds | 2.57 | 10 | 16 | |
| transfer/nusselt_db | 24.9 | 287 | 297 | two correctly rounded `pow` calls (ADR 0004), about 140 ns each, against glibc's ~12 ns |
| transfer/fin_rect_heat | 89.76 | 157 | 180 | four checks, two √, a correctly rounded tanh, a span |
| transfer/lmtd_counter | 16.64 | 96 | 106 | two checks, a correctly rounded ln, a span |
| transfer/eff_counter | 8.55 | 74 | 84 | the range checks and a correctly rounded exp |
| transfer/view_factor_disks | 8.19 | 44 | 65 | three checks, four divisions, a √ |
| transfer/view_factor_perpendicular | 54.41 | 590 | 608 | three correctly rounded atan and three ln, a span |

**M1d's review.** Two changes, each bit-identical on every golden row:

- **The finite checks.** `_us_finite_gt` / `_us_finite_ge` were an `if` around a call to `_us_is_finite`. Cyrius
  inlines no fn with control flow or a `var`, so each check cost two calls. They are now one branch-free expression,
  `(x > bound) & (x < +∞)`, which is the whole test for a finite bound (NaN and −∞ fail the first comparison, NaN and
  +∞ the second), and `#inline` takes it. Three checks dropped from 21 ns to 6 (harness floor subtracted). Every
  checked function gained: diffusivity 33 → 16 ns, Biot 29 → 15, parallel resistance 47 → 31. The view factors
  test their three dimensions inline and call the reporting helper only to refuse (disks 50 → 44).
- **Rust's `powi(2)` and `powi(4)`** are x·x and (x·x)·(x·x), the products `__powidf2` forms, so they are written
  as those products instead of the loop. Radiation went from 40 to 25 ns.

**What is left.** The rows with a transcendental pay for correct rounding, which is the accuracy target (ADR 0004).
The rest of the gap is the harness floor (4 ns a call) and, in the seven instrumented functions, the level-gated span
(7 ns for the pair with DEBUG off, the span row less the floor).

## M2

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| state/ideal_gas_pressure | 9.58 | 24 | three checks, nRT/V, a level-gated span |
| state/ideal_gas_volume | 3.74 | 16 | three checks, nRT/P |
| state/van_der_waals | 12.54 | 38 | five checks and a refusal test on V − nb, a span |
| state/isothermal_work | 9.42 | 83 | four checks, a correctly rounded ln |
| state/adiabatic_temperature | 17.15 | 155 | four checks, a correctly rounded pow |
| state/compressibility_factor | 4.46 | 21 | five checks, PV/(nRT) |
| state/redlich_kwong | 27.27 | 188 | four checks, a correctly rounded T_c^2.5 (ADR 0004), √T, a span |
| state/peng_robinson | 18.85 | 69 | five checks, √(T/T_c), the attractive denominator's check, a span |
| entropy/carnot_efficiency | 8.69 | 20 | two checks, the T_cold < T_hot test, a span |
| entropy/carnot_cop | 3.30 | 14 | three checks |
| entropy/helmholtz | 0.99 | 9 | U − TS |
| entropy/gibbs | 0.99 | 9 | H − TS |
| entropy/mixing | 25.41 | 233 | three fractions: the range and sum checks, three correctly rounded ln, a span |
| entropy/ideal_gas_ds | 15.97 | 151 | six checks, two correctly rounded ln |

**M2's review.** Every check is the inlined branch-free form from M1d, no state or entropy function allocates (Kay's
rules and mixing read the caller's lists; the JSON readers work on the caller's arena), and the gap to Rust is the
correctly rounded ln and pow (ADR 0004), the harness floor and the spans. Nothing in M2 measured worth changing.

## M3

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| phase/clausius_clapeyron_slope | 3.27 | 19 | three checks, L / (T·Δv) |
| phase/clausius_clapeyron_pressure | 10.62 | 92 | four checks, a correctly rounded exp, the finite check |
| phase/phase_lookup | 22.57 | 205 | water at 300 K, 1 atm: the vapor curve's correctly rounded ln and exp, and the span with its substance field |
| phase/heat_of_fusion | 1.08 | 9 | m·L_fus |
| phase/heat_of_vaporization | 0.99 | 9 | m·L_vap |
| phase/heat_for_phase_change | 11.79 | 49 | four checks, the crossings, the span with its substance field |
| steam/saturated_by_temp | 18.19 | 141 | Region 4, the row search over 42 rows, 8 hisab `calc_lerp` calls (174 before M3b's review) |
| steam/saturated_by_pressure | 43.89 | 159 | the Region 4 backward equation, then as above (189 before) |
| steam/quality_from_enthalpy | 2.18 | 21 | the |h_fg| check, the round-off clamp |
| steam/wet_steam_properties | 1.84 | 17 | the range check, three mixtures, the out-struct |
| steam/saturation_pressure | 6.45 | 59 | Region 4: about 30 flops and a √ (68 before) |
| steam/superheated_lookup | 31.43 | 155 | on a tier: the tier's row search and 3 `calc_lerp` |
| steam/superheated_between_tiers | 63.64 | 483 | two tiers, then four correctly rounded ln and one exp (ADR 0004) |
| steam/superheated_by_entropy | 342.05 | 1,498 | the breakpoints, their sort, and about seven between-tier lookups |

**M3b's review.** Probe 5 named the steam lookups M3's target. Measured on `saturated_by_temp` (174 ns): Region 4
took 49 ns, ten indexed loads of its coefficients 15 of them; the interpolation's per-field helper calls most of the
rest. Two changes, every row unchanged:
- Region 4's coefficients are generated as ten scalar `const`s, which compile to immediates (49 → 36 ns per
  evaluation; `scripts/oracle/src/t_steam.rs`, checked by `probe_tables.py` as before);
- the interpolation reads each column pair directly, with no per-field helper call.

hisab's `calc_lerp` stays (hisab-first): an inlined `a + (b − a)·t` measured only 3 ns faster, and it would not inline
anyway (3 parameters: cyrius's open `#inline` issue).

**M3c.** Between tiers the lookup pays for correct rounding: four ln and one exp are about 285 of its 483 ns. One of
the four, ln(P_hi/P_lo), depends only on the tier pair; caching it would save about 60 ns but adds state or a
generated table, so it is left as measured. `superheated_by_entropy` is about seven of those lookups.

## M4

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| cycle/otto | 64.26 | 510 | six checks; two correctly rounded pow and one ln (about 340 ns, ADR 0004); four state points stored into the reused result; the span |
| cycle/diesel | 77.29 | 513 | seven checks (r_c < r among them), then as Otto |
| cycle/brayton | 60.20 | 516 | seven checks (T₃ > T₂ among them), then as Otto |
| cycle/rankine | 114.63 | 497 | the condenser's saturated state, the boiler exit on the 2 MPa tier, the wet exhaust's quality and properties (M4b; minimum of three runs) |
| cycle/refrigeration | 890.21 | 2,698 | two saturated states, the compressor exit by entropy between the 10 and 50 kPa tiers (about 2.2 µs of it), the throttle's quality (M4b; 5,085 before its review, in the probe's run) |
| cycle/ts_diagram, 200 points (Cyrius only) | — | 16,494 | the Otto result at 50 points a process: 100 correctly rounded pows on the two exponential paths (about 146 ns each), into the caller's buffer, no heap (M4c) |
| cycle/pv_diagram, 200 points (Cyrius only) | — | 17,625 | the same, its 100 isentrope points each a correctly rounded pow, and two ln per process (M4c) |
| cycle/compare, one entry (Cyrius only) | — | 20 | the limits' checks, a division or two (M4c) |

Each analysis fills one result, reused across the batch, as a caller reusing it would. Rust builds and drops two
`Vec`s per call. In the gates' run the three measured 490–501 ns.

**M4a's review.** The first build measured 746 ns for each cycle. Timed in parts (`pow` 146 ns, `ln` 54, the span
11), the result's commit took 300 ns, 266 of them in its 24 `vec_push` calls (about 11 ns each). Staging the points
and copying them was no better: the stdlib `memcpy` copies one byte per iteration, 274 ns for the 160 bytes against
45 ns for a word loop (cyrius's open `memcpy` issue, port plan §8). A word-loop copy brought the commit to 92 ns and
Otto to 557. Then each analysis sized the result's vecs (a truncate, once they are big enough) and stored its points
in place, with no staging at all: 510 ns. Every row is unchanged.

**M4b's review.** Refrigeration's first measurement was about 5.1 µs, 4.6 of it in `superheated_by_entropy` between
tiers: about eight full lookups at 540 ns, each paying the volume's ln, ln and exp and the ln-P weight's two ln (some
285 ns). The bisection compares only entropies, which are linear in that weight, and the weight is constant at one
pressure. So the inversion now computes the weight once and probes with an entropy-only `_us_sh_s_at`, with the same
operands to `calc_lerp` and so the same bits. The final state still comes from the full lookup. Between tiers the
inversion went from 4.6 to 2.2 µs and refrigeration from 5.1 to 2.6 µs, measured back to back in one run. On a tier
there is no ln to save, but the probe skips the lookup's checks and its byte-loop copy: `steam/superheated_by_entropy`
went from 1,498 ns (M3's record) to 1,005. All 6,037 inversion rows, and every steam-cycle row, are unchanged.

The machine was not quiet for M4b's runs: another session's processes were busy. Each Cyrius number here is the
minimum of three runs.

**M4c.** Rust benches neither diagram nor the comparison, so these are Cyrius-only rows. A diagram's cost is its
correctly rounded pows. Each point of T_a·(T_b/T_a)^f or P_a·(V_a/V)^k is the correctly rounded pow (ADR 0004), and a
cheaper exp(f·ln r) would not give those bits. Probe 4 measured 2.0 µs for writing 200 plain points into a
caller buffer; the rest is the pows. The buffer is the caller's, so a diagram allocates nothing.

## M5

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| chem/reaction_enthalpy | 2.57 | 31 | methane's combustion: two two-term sums from −0.0 through the term lists (Rust's are inlined into the loop) |
| chem/equilibrium_constant | 11.92 | 89 | two checks, ln K, a correctly rounded exp (ADR 0004), the finite check, the span |
| chem/adiabatic_flame | 27.59 | 125 | methane in air: the coefficient checks over six terms, three sums, the span |
| stat/rms_speed | 4.01 | 24 | two checks, √(3kT/m) |
| stat/einstein_cv | 8.75 | 75 | two checks, a correctly rounded exp (ADR 0004) |
| stat/debye_cv | 2,057.8 | 20,782 | 201 samples on hisab's Simpson: 87 ns per sample in the integrand (61 of it the correctly rounded expm1), 16 in the integrator |
| stat/debye_cv_low_t | 9.36 | 33 | the T³ law past Θ/T = 50: no integral |

**M5a.** Each function does a few loads and adds per term, plus the harness floor (4 ns) and two calls through the
term list. Nothing measured worth changing.

**M5b.** `debye_cv` is its 201 samples. Each costs a correctly rounded expm1 (61 ns, against glibc's few), the
integrand's arithmetic and call, and hisab's compensated step. That is ADR 0004's price, paid 201 times: the bits are
the target, so the integrand keeps it. The run was on a loaded machine.

## M6

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| numerical/explicit_1d | 45.67 | 591 | 100 nodes, Fo = 0.4: the grid's checks, the stability test, 98 interior updates and two boundary updates, the span (822 before M6a's review) |
| numerical/crank_nicolson_1d | 888.85 | 2,104 | 100 nodes, dt = 1 s: the Thomas sweep and back substitution in the grid's own scratch, no allocation (Rust allocates its two vectors per step; 2,665 before) |
| numerical/adaptive_1d_4substeps | 114.92 | 1,295 | 51 nodes, one convective end, 4 explicit sub-steps (1,739 before) |
| numerical/gauss_seidel_2d_20x20 | 1,411,100 | 3,829,000 | the 20×20 grid (left 400 K, right 300 K) to 1e-4: Rust clones it per solve, the port copies its 400 nodes into a reused grid (no allocation); about 2.5× Rust, the sweeps' arithmetic in Rust's order (M6b) |
| numerical/thermal_network_5 | 194.17 | 829 | the 5-node chain (four 1 K/W resistances, 400 K and 300 K ends): the checks, union-find, the 3 × 3 system row-scaled, `ganita_mat_lu` (about 290 ns of it) and the substitution in the network's scratch, no allocation (Rust allocates its matrix, index vectors and result per solve; 949 before M6c's review) |

**M6a's review.** The first explicit step cost about 8 ns per node, and Crank–Nicolson about 26:
- **Explicit update:** each pass loaded its node and the next one, recomputing both addresses. It now rolls the old
  values forward (`prev`, `cur`, `nxt`) and steps a pointer, so each node is loaded once: 822 → 591 ns.
- **Crank–Nicolson:** the sweep tested for the two boundary rows on every pass and loaded both neighbours. The
  boundary rows now sit outside the interior loop, the interior temperatures roll forward, and the back substitution
  carries its last value: 2,665 → 2,104 ns. Moving the Thomas update into a helper called for every row measured
  slower (2,886 ns), because the call costs more than the branch it removes, so the interior rows keep it inline.
- **The result:** every one of the 844 step rows is unchanged. These are the minimum of the runs on the final code;
  the machine was loaded by other sessions throughout.

**M6b.** Gauss–Seidel is the one stepped kernel within 3× of Rust. Each node's update is four loads, a store and six
flops, and the sweep's cost dominates the call overhead. Nothing measured worth changing.

**M6c's review.** The first network solve cost 949 ns. Timing its parts showed `ganita_mat_lu` at about 290 ns, the
rest of the system at 380, connectivity at 126 and the check at 81:
- **The system:** each matrix and right-hand-side entry was updated through a helper call, and three passes scanned
  the matrix, the right-hand side and the factors for non-finite values. The entries are now updated inline. The
  scans became tests in the back substitution, which give the same refusals (ADR 0003's second amendment), and the
  scratch is resized only when the free-node count changes. This took the system from 663 to 574 ns.
- **The check** tests finiteness on the bits rather than calling the predicates.
- **The result:** 949 → 829 ns, the minimum of the runs; the machine was loaded by other sessions. All 476 solve rows
  and the 600-network comparison with `ganita_mat_lu_solve` are unchanged. The rest is ganita's LU and the port's
  per-statement cost, so it stays about 4× Rust.


## M7

| Benchmark | Rust 1.4.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| bridge/joule_heating_to_temperature_rate (Cyrius only) | — | 8 | a product, two tests, a division |
| bridge/em_absorption_to_heat_source (Cyrius only) | — | 9 | Rust's NaN-ignoring max |
| bridge/reaction_heat_rate (Cyrius only) | — | 10 | the sign flip and a product |
| bridge/equilibrium_temperature (Cyrius only) | — | 83 | a correctly rounded ln (ADR 0004), the threshold, a division, max |
| bridge/temperature_to_thermal_strain (Cyrius only) | — | 9 | a difference and a product |
| bridge/thermal_gradient_to_stress (Cyrius only) | — | 8 | three products |
| bridge/altitude_to_temperature (Cyrius only) | — | 11 | a product, a difference, max |
| bridge/humidity_to_wet_bulb (Cyrius only) | — | 614 | four correctly rounded atans (about 118 ns each, as `_us_cr_atan2(x, 1)`) and a pow (142) |
| bridge/velocity_to_convection_coefficient (Cyrius only) | — | 315 | five finite checks and two correctly rounded pows |
| bridge/tke_to_eddy_thermal_diffusivity (Cyrius only) | — | 12 | a square root, two products, a division |
| bridge/muscle_work_to_heat (Cyrius only) | — | 14 | the η test, a division, max |
| bridge/basal_metabolic_rate (Cyrius only) | — | 150 | one correctly rounded pow |
| bridge/body_surface_area (Cyrius only) | — | 294 | two correctly rounded pows |
| bridge/skin_radiation_loss (Cyrius only) | — | 14 | three tests, the two T⁴ squarings |
| bridge/muscle_activation_heat (Cyrius only) | — | 11 | Rust's clamp, |F| and two products |
| bridge/evaporative_cooling (Cyrius only) | — | 10 | max and a product |
| soorat/heatmap_20x20 (Cyrius only) | — | 3,113 | the solved 20×20 grid's 400 cells copied into the reused heatmap, and the finite bounds (M7b; 7,470 before its review) |
| soorat/heat_flux_20x20 (Cyrius only) | — | 17,733 | 400 cells: five reads, two differences and divisions, −k·∇T, a square root and the largest magnitude each (19,367 before) |
| soorat/profile_100 (Cyrius only) | — | 823 | 100 temperatures copied, the bounds, the frame (1,495 before) |
| soorat/cycle_diagram_otto_50 (Cyrius only) | — | 37,223 | Otto's T-s and P-v diagrams at 50 points a process (M4c's: their correctly rounded pows) and its four state points |
| soorat/network_graph_5 (Cyrius only) | — | 116 | the checks, 5 temperatures, 4 edges and their conductances |
| soorat/heatmap_to_json_20x20 (Cyrius only) | — | 1,297,000 | 400 solved temperatures through fmtf's exact printer, about 3 µs each (ADR 0005) |
| ai/daimon_config_to_json (Cyrius only) | — | 816 | `{"endpoint":…,"api_key":…}`: two strings through serde_json's escapes |
| ai/daimon_config_from_json (Cyrius only) | — | 1,983 | bayan's tree on an arena reset per call, both strings copied onto it |

**M7a.** Rust benches no bridge, so these are Cyrius-only rows, at the 1.4.0 tests' values. Each arithmetic
conversion is the harness floor (the `noop` row, 4 ns) and a few operations. The rest is their correctly rounded
primitives, timed alone in the same run: the wet bulb's 614 ns is its four atans and its pow, to within a nanosecond.
Nothing in bridge's own code is worth changing.

**M7b.** Rust benches no soorat path either, so these are Cyrius-only rows too, and each constructor refills one reused
value, as a renderer would. The first build read each grid cell through a helper call and folded each bound through
`_us_min` / `_us_max`, about 19 ns a heatmap cell and 48 a flux cell. Inlined, the heatmap went from 7.5 to 3.1 µs and
the profile from 1.5 to 0.8 µs. The flux field gained less, 19.4 to 17.7 µs, as its cost is its five reads, two
divisions and square root a cell. Every row is unchanged. The diagram is M4c's two diagrams. The heatmap's document is
fmtf's: its exact bignum printer takes about 3 µs for a full 17-digit double (900 ns for a short one,
`material/to_json`). fmtf is impetus's code, vendored, so its speed is recorded rather than changed here (plan §8).

**M7c.** Rust benches no ai path. The registration itself is a network round trip, so it has no row: its cost is the
server's and the loopback's, not the client's. The configs' JSON is the client's only repeatable work, and is
recorded.

## 2.0.1

`src/mathx.cyr` re-vendored from kimiya 2.0.2 (CHANGELOG `[2.0.1]`). The correctly rounded primitives have no row of
their own in `tests/ushma.bcyr`, so they were timed in one process, 2.0.0's (renamed) and 2.0.1's linked side by side
and alternated in blocks of 10⁶ calls, 14 blocks each, on 1,024 arguments in the library's ranges. Medians, ns per
call (x86_64 ELF, a shared host):

| Primitive | 2.0.0 | 2.0.1 | Notes |
|---|---|---|---|
| exp | 51.3 | 50.8 | unchanged |
| expm1 | 64.3 | 54.5 | −15 %: kimiya 2.0.1 inlines its fast path and exp's core into `_us_cr_expm1` |
| ln | 60.7 | 60.4 | unchanged |
| pow | 152.9 | 145.1 | −5 %: `_us_pow_pos_fast` inlines the ln and exp cores |
| atan2 | 127.0 | 128.0 | unchanged |
| tanh | 126.1 | 127.7 | unchanged (ushma's own; its expm1 double-double is not the inlined path) |

`cyrius bench` on a 2.0.0 copy and on 2.0.1, interleaved three times on the same loaded host, moved every public row
within ±6 %, rows that call no changed code included, so the module tables above are not re-recorded. The pow-heavy
rows lean faster (`cycle/otto` 541 → 522 ns, `cycle/refrigeration` 2,816 → 2,729, `state/adiabatic_temperature`
170 → 160).

## 2.1.0

ushma 2.1.0 on cyrius 6.7.24 against 2.0.1 on 6.7.18, the release each was made for. Between them ushma moved to the
stdlib's correctly rounded functions, f64 printer and LU substitution, and the compiler gained six patch releases; the
two effects are not separated here.

**Method.** Both builds of `tests/ushma.bcyr` ran on one x86_64 host that was busy with other work (load about 60 on 16
threads), so the harness's clock was replaced by the thread's CPU time. The two programs alternated five times, each row
at an eighth of its usual iterations, and the lowest of the five is shown, in ns. A busy host's figures are higher than
the tables above, which came from an idle one: compare the two columns with each other, not with Rust's.

**Result.** All 93 rows are faster. The harness floor (`noop`) is in every number.
- **Formulas** take 12 to 53 % less, about a third at the median.
- **Writing JSON** takes 54 to 84 % less: a material's document went from 9.9 to 1.6 µs and a 20 × 20 heatmap's from 2.2
  to 0.8 ms, with the stdlib's f64 printer in place of `src/fmtf.cyr`. **Reading** takes 39 to 56 % less.
- **A span with DEBUG off** takes 11.8 ns instead of 26.2, 6.4 of them the floor: the pair is inlined now.

| Benchmark | 2.0.1 | 2.1.0 | Change |
|---|---|---|---|
| noop | 6.7 | 6.4 | — |
| material/diffusivity | 15.6 | 12.3 | −21 % |
| material/volumetric_cp | 14.3 | 10.4 | −27 % |
| material/to_json | 9,857 | 1,612 | −84 % |
| material/from_json | 9,883 | 6,011 | −39 % |
| span, DEBUG off | 26.2 | 11.8 | −55 % |
| transfer/conduction | 48.9 | 25.4 | −48 % |
| transfer/convection | 17.6 | 13.0 | −26 % |
| transfer/radiation | 59.1 | 31.9 | −46 % |
| transfer/resistance_series | 33.3 | 29.3 | −12 % |
| transfer/resistance_parallel | 63.1 | 49.8 | −21 % |
| transfer/heat_stored | 15.2 | 12.6 | −17 % |
| transfer/diffusivity | 34.0 | 23.9 | −30 % |
| transfer/biot_number | 32.9 | 20.0 | −39 % |
| transfer/lumped_capacitance | 106 | 74.2 | −30 % |
| transfer/reynolds | 25.1 | 16.0 | −36 % |
| transfer/nusselt_db | 494 | 315 | −36 % |
| transfer/fin_rect_heat | 305 | 199 | −35 % |
| transfer/lmtd_counter | 191 | 122 | −36 % |
| transfer/eff_counter | 135 | 91.4 | −32 % |
| transfer/view_factor_disks | 75.1 | 46.1 | −39 % |
| transfer/view_factor_perpendicular | 1,073 | 668 | −38 % |
| state/ideal_gas_pressure | 47.8 | 25.9 | −46 % |
| state/ideal_gas_volume | 35.3 | 21.4 | −39 % |
| state/van_der_waals | 74.9 | 41.2 | −45 % |
| state/isothermal_work | 145 | 98.7 | −32 % |
| state/adiabatic_temperature | 271 | 172 | −37 % |
| state/compressibility_factor | 50.2 | 26.8 | −47 % |
| state/redlich_kwong | 345 | 194 | −44 % |
| state/peng_robinson | 137 | 67.9 | −50 % |
| entropy/carnot_efficiency | 44.6 | 21.6 | −52 % |
| entropy/carnot_cop | 28.8 | 18.3 | −36 % |
| entropy/helmholtz | 15.1 | 11.5 | −24 % |
| entropy/gibbs | 15.7 | 11.6 | −26 % |
| entropy/mixing | 429 | 281 | −34 % |
| entropy/ideal_gas_ds | 271 | 176 | −35 % |
| phase/clausius_clapeyron_slope | 32.3 | 19.4 | −40 % |
| phase/clausius_clapeyron_pressure | 135 | 92.3 | −32 % |
| phase/phase_lookup | 303 | 208 | −31 % |
| phase/heat_of_fusion | 13.7 | 9.5 | −31 % |
| phase/heat_of_vaporization | 13.1 | 10.3 | −21 % |
| phase/heat_for_phase_change | 80.2 | 49.6 | −38 % |
| steam/saturated_by_temp | 264 | 192 | −27 % |
| steam/saturated_by_pressure | 291 | 211 | −27 % |
| steam/quality_from_enthalpy | 43.7 | 28.9 | −34 % |
| steam/wet_steam_properties | 35.3 | 26.5 | −25 % |
| steam/saturation_pressure | 93.2 | 64.4 | −31 % |
| steam/superheated_lookup | 299 | 164 | −45 % |
| steam/superheated_between_tiers | 870 | 636 | −27 % |
| steam/superheated_by_entropy | 2,083 | 1,470 | −29 % |
| cycle/otto | 911 | 594 | −35 % |
| cycle/diesel | 902 | 584 | −35 % |
| cycle/brayton | 912 | 583 | −36 % |
| cycle/rankine | 1,016 | 642 | −37 % |
| cycle/refrigeration | 5,383 | 3,880 | −28 % |
| cycle/ts_diagram, 200 points | 27,590 | 18,429 | −33 % |
| cycle/pv_diagram, 200 points | 30,549 | 19,765 | −35 % |
| cycle/compare, one entry | 39.2 | 28.0 | −29 % |
| chem/reaction_enthalpy | 60.4 | 49.0 | −19 % |
| chem/equilibrium_constant | 152 | 98.8 | −35 % |
| chem/adiabatic_flame | 270 | 165 | −39 % |
| stat/rms_speed | 48.5 | 28.0 | −42 % |
| stat/einstein_cv | 122 | 83.8 | −31 % |
| stat/debye_cv | 29,110 | 20,992 | −28 % |
| stat/debye_cv_low_t | 52.4 | 30.6 | −42 % |
| numerical/explicit_1d | 1,266 | 597 | −53 % |
| numerical/crank_nicolson_1d | 3,982 | 2,526 | −37 % |
| numerical/adaptive_1d_4substeps | 2,760 | 1,337 | −52 % |
| numerical/gauss_seidel_2d_20x20 | 9,887,000 | 6,119,000 | −38 % |
| numerical/thermal_network_5 | 1,734 | 1,393 | −20 % |
| bridge/joule_heating_to_temperature_rate | 21.0 | 15.7 | −25 % |
| bridge/em_absorption_to_heat_source | 24.4 | 14.7 | −40 % |
| bridge/reaction_heat_rate | 21.0 | 14.3 | −32 % |
| bridge/equilibrium_temperature | 151 | 102 | −32 % |
| bridge/temperature_to_thermal_strain | 16.2 | 12.7 | −22 % |
| bridge/thermal_gradient_to_stress | 19.2 | 13.5 | −30 % |
| bridge/altitude_to_temperature | 26.7 | 18.1 | −32 % |
| bridge/humidity_to_wet_bulb | 1,106 | 699 | −37 % |
| bridge/velocity_to_convection_coefficient | 564 | 334 | −41 % |
| bridge/tke_to_eddy_thermal_diffusivity | 23.2 | 15.6 | −33 % |
| bridge/muscle_work_to_heat | 28.8 | 19.0 | −34 % |
| bridge/basal_metabolic_rate | 244 | 159 | −35 % |
| bridge/body_surface_area | 492 | 309 | −37 % |
| bridge/skin_radiation_loss | 33.6 | 20.1 | −40 % |
| bridge/muscle_activation_heat | 25.3 | 17.4 | −31 % |
| bridge/evaporative_cooling | 21.4 | 13.8 | −36 % |
| soorat/heatmap_20x20 | 6,182 | 4,359 | −29 % |
| soorat/heat_flux_20x20 | 29,825 | 19,752 | −34 % |
| soorat/profile_100 | 1,594 | 1,125 | −29 % |
| soorat/cycle_diagram_otto_50 | 60,420 | 38,851 | −36 % |
| soorat/network_graph_5 | 235 | 158 | −33 % |
| soorat/heatmap_to_json_20x20 | 2,234,000 | 823,613 | −63 % |
| ai/daimon_config_to_json | 1,718 | 790 | −54 % |
| ai/daimon_config_from_json | 4,252 | 1,859 | −56 % |
