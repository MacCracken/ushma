#!/usr/bin/env bash
# Probe 11 (port plan §4 step 9.11): bayan's JSON and the f64 printers against serde_json 1.0.154. It writes the
# oracle's documents (scripts/oracle/src/bin/probe_json.rs -> build/probe-json/), and builds and runs
# scripts/probes/p11_json.cyr. Nothing tracked changes. port-parity.md records the port's own run (cyrius 6.7.18, the
# printer impetus's fmtf.cyr); from 2.1.0 the printer is the stdlib's lib/float_text.cyr.
#
#   OUT=build/p11 bash scripts/probes/p11_json.sh
set -u
here=$(cd "$(dirname "$0")/../.." && pwd)
cd "$here" || exit 1
mkdir -p build/p11
cargo run --release --locked --manifest-path scripts/oracle/Cargo.toml --bin probe_json 2>&1 | tail -1
cyrius build scripts/probes/p11_json.cyr build/p11/p11 2>&1 \
    | grep -v -E 'large static data|^warning:lib/|unreachable fns|dead code eliminated' \
    | grep -E 'warning|error|OK'
timeout 600 ./build/p11/p11
echo "exit $?"
