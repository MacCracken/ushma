# 0005 — serde-compatible JSON codecs on bayan

**Status**: Accepted; amended 2026-11-11 (probe 11): the decoders' rules; amended 2026-12-24 (2.1.0): bayan's reader and
the stdlib's printer
**Date**: 2026-11-11

## Context

28 ushma types derive serde `Serialize`/`Deserialize`, and the crate has 30 serde round-trip test
sites. soorat consumes the visualization types as JSON, and `ai` sends JSON bodies. Everything
ports (ADR 0001), so the JSON does too.

Cyrius 6.7.18 offers `#derive(Serialize)` on bayan (guide L4548–4660), but its semantics are not
serde's:
- a missing key decodes to 0 instead of an error;
- u64, `Vec<Str>`, tuple and payload-enum fields are refused;
- it prints f64 with bayan's printer, which round-trips but isn't always shortest and formats
  differently from serde_json (zmij).

Its decoder also has three open issues (2026-11-07): it reads past a NUL, memsets a refused
allocation, and hangs on a stray brace. impetus reached the same decision (its ADR 0010).

## Decision

The port reads and writes **the same JSON documents as serde_json 1.0.154**, byte for byte:
- **Readers** work on bayan's value tree (`bayan_json_v_parse_buf`; `bayan_json_parse` is the flat
  parser). serde's semantics apply: required fields, absent `Option` fields, unknown fields
  ignored, duplicate fields refused (bayan 1.11.1 already refuses a duplicate key), an integer
  accepted for an f64, `null` refused for an f64. A malformed document is
  `Err(US_ERR_DESERIALIZE)`.
- **Writers** use `str_builder`.
- **f64 text** comes from a shortest-digit printer, `src/fmtf.cyr`, vendored from impetus, under
  zmij's rules for JSON. It also has Rust's `Display` form, for the f64 text the soorat and log
  output need.
- **Parity.** Every document the oracle writes decodes to the oracle's values bit for bit, and
  the port's document for every golden value is serde_json's text byte for byte. Both are
  class A.
- **Hardening.** Every decoder is fuzzed (`cyrius fuzz --poison --bounds`).

## Amendment, 2026-11-11 (M0 probe 11): what the decoders add to bayan

Probe 11 read serde_json's 1,148 documents for the 28 types through `bayan_json_v_parse_buf` (`port-parity.md` §3).
Wherever both read a document, the tree is serde's, keys, strings and float bits alike, so the readers stay on
bayan's tree. Where the two differ, the decoders do this:
- **They match serde, by their own checks:**
  - a FLOAT that parsed to ±inf (`1e400`) is refused, as serde's `number out of range`;
  - a decoded string that isn't valid UTF-8 is refused (bayan passes raw bytes through);
  - a raw control character (U+0000–U+001F) inside a string is refused. bayan accepts it, and its decoded bytes
    can't tell it from an escape, so each decode pre-scans the text: a local stopgap until bayan refuses them
    (port plan §8).
- **The port refuses what serde reads.** Each document goes to `Err(US_ERR_DESERIALIZE)`, a mapped parity row
  (impetus's S3 and S4):
  - a duplicate key in an unknown field, or nested inside one (serde ignores it);
  - nesting past 128 levels inside an unknown field;
  - an integer ≥ 2^63, whether in an f64 field or a usize up to u64::MAX.
- **One open divergence: the integer `-0`.** serde reads it into an f64 as −0.0, and bayan as +0, a sign the tree
  can't recover. serde_json never writes it (−0.0 is `-0.0`), so only hand-written documents carry it. It is a mapped
  row until bayan keeps the sign (port plan §8).
- **The f64 oracle.** serde_json's default float parse is best-effort: it reads 35,970 of 160,320 of its own shortest
  texts back 1–2 ulp off. The parse precision is the consumer's serde_json choice, not ushma's, which only derives
  `Deserialize`. So the oracle crate builds serde_json with `float_roundtrip` (as impetus's does), and every decode
  agrees with bayan's correctly rounded `bayan_f64_parse`. Writing is the same in both modes.
- **The printer.** `fmtf.cyr` matched serde_json's text and Rust's Display on all 160,378 doubles; bayan's Grisu2
  printer differs on 6,276. `fmtf.cyr` needs one bit-cast helper from impetus's `mathx.cyr`, vendored with it under
  ushma's name.

## Amendment, 2026-12-24 (2.1.0): bayan's reader and the stdlib's printer

bayan 1.11.2 and 1.11.3 fixed or made optional everything probe 11 found, and cyrius 6.7.23 has a printer for
serde_json's f64 text (`lib/float_text.cyr`). ushma's own versions are gone: the pre-scan for raw control bytes, the
UTF-8 check, and `src/fmtf.cyr` with its vendoring script. The documents ushma writes are byte for byte what they were.
- **Documents read now as serde reads them**, which 2.0.1 refused or read differently:
  - a key given twice inside a field the type doesn't have (`JSON_OPT_KEEP_DUPLICATES`). A key given twice in a field it
    does have still refuses the document, by the decoder's own count;
  - nesting in such a field to 512 levels, where it was 128;
  - an integer outside i64: ignored in such a field, and the nearest double in an f64 field;
  - the integer `-0` in an f64 field: −0.0, where 2.0.1 gave +0.
- **`JSON_OPT_KEEP_OUT_OF_RANGE`** keeps what 2.0.1 already did with a number past the largest double (`1e400`): ignored
  in a field the type doesn't have, refused in an f64 field.
- **Documents serde reads and ushma refuses**, besides a 2D grid whose rows aren't ny × nx (ADR 0002 row 2):
  - a count (a Rust `usize`) of 2⁶³ or more, because ushma holds counts as i64 words. 5 golden rows are accepted under
    this ADR, where 2.0.1 had 112;
  - nesting past 512 levels in a field ushma ignores. serde_json skips an unknown field without a depth limit; bayan's
    reader recurses, and 512 levels fit a 512 KiB stack;
  - a lone surrogate escape (`"\ud800"`) in a field ushma ignores, which serde_json skips without decoding;
  - a string, or a nested key, that isn't valid UTF-8 in a field ushma ignores. `serde_json::from_slice` skips it
    without looking at its bytes. bayan checks every string it parses and has no option not to.
- The last three have no golden row. `tests/material.tcyr` tests each, the depth on both sides of its limit.
- **Documents 2.0.1 read and 2.1.0 refuses:**
  - the last kind above. 2.0.1 checked only the strings it decoded;
  - an unknown field whose own name isn't valid UTF-8, which serde refuses too;
  - the integer `-0` as a count or a node index, which serde refuses too, reading it as a float. bayan now does.

  daimon's answer to a registration goes through the same reader: a string in it that isn't UTF-8, or an `id` of `-0`,
  now fails the registration.
- **Measured.** 571,200 documents over the 28 types, serde_json's own and seeded mutations of them, went through
  serde_json 1.0.154 (`from_slice`), 2.0.1 and 2.1.0. 2.1.0 reads none that serde refuses, and every value it reads is
  serde's. Each document that serde reads and 2.1.0 refuses holds one of the kinds in the first list, and each that
  2.0.1 read and 2.1.0 refuses holds one of those in the second.

## Consequences

- **Positive** — Rust consumers' JSON (soorat, stored grids) reads unchanged, and untrusted input
  never reaches the derive scanner's open defects.
- **Negative** — 28 hand-written codecs to own, and until 2.1.0 a second private copy of `fmtf.cyr`.
- **Neutral** — M0 probe 11 records exactly where `#derive(Serialize)` differs, in case a later
  bayan closes the gap: it accepts 49 kinds of document serde refuses, refuses serde's sequence form, writes bayan's
  f64 text, faults re-encoding a struct whose `Str` was missing, and names enum variants by their `US_` constants.

## Alternatives considered

- **`#derive(Serialize)`, compared by parsed value only.** Rejected: its decoder accepts
  documents serde refuses, its text differs, and its open defects are reachable from untrusted
  input.
