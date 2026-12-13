#!/usr/bin/env bash
set -euo pipefail

cd engine
tools="$(rustc --print sysroot)/lib/rustlib/$(rustc --print host-tuple)/bin"
mkdir -p target/coverage
# each run needs fresh counters, even when cargo reuses the binary
profiles=$(mktemp -d "$PWD/target/coverage/run.XXXXXX")
export RUSTFLAGS='-C instrument-coverage'
export LLVM_PROFILE_FILE="$profiles/%m-%p.profraw"
cargo test --locked
binary=$(cargo test --locked --lib --no-run --message-format=json |
  jq -er 'select(.profile.test and .executable != null) | .executable')
"$tools/llvm-profdata" merge -sparse "$profiles"/*.profraw -o "$profiles/tests.profdata"
"$tools/llvm-cov" report "$binary" -instr-profile="$profiles/tests.profdata" src
"$tools/llvm-cov" show "$binary" -instr-profile="$profiles/tests.profdata" \
  -format=html -output-dir=target/coverage/html src
"$tools/llvm-cov" export "$binary" -instr-profile="$profiles/tests.profdata" -summary-only src |
  jq -e 'if .data[0].totals.lines.percent >= 90 then "native coverage passed" else error("native line coverage below 90%") end'
