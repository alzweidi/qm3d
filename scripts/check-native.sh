#!/usr/bin/env bash
set -euo pipefail

cd engine
tools="$(rustc --print sysroot)/lib/rustlib/$(rustc --print host-tuple)/bin"
mkdir -p target/coverage
profiles=$(mktemp -d "$PWD/target/coverage/run.XXXXXX")
export RUSTFLAGS='-C instrument-coverage'

# the cli links the library without cfg(test). keep those counters separate
# from the library harness so llvm never mixes two versions of one function.
check_suite() {
  local name=$1 source=$2 binary
  shift 2
  export LLVM_PROFILE_FILE="$profiles/$name-%m-%p.profraw"
  cargo test --locked "$@"
  binary=$(cargo test --locked "$@" --no-run --message-format=json |
    jq -er 'select(.profile.test and .executable != null) | .executable')
  "$tools/llvm-profdata" merge -sparse "$profiles/$name"-*.profraw -o "$profiles/$name.profdata"
  local profile="-instr-profile=$profiles/$name.profdata"
  "$tools/llvm-cov" report "$binary" "$profile" "$source"
  "$tools/llvm-cov" show "$binary" "$profile" -format=html -output-dir="target/coverage/html/$name" "$source"
  "$tools/llvm-cov" export "$binary" "$profile" -summary-only "$source" |
    jq -e 'if .data[0].totals.lines.percent >= 90 then "native coverage passed" else error("native line coverage below 90%") end'
}

check_suite library src --lib
check_suite cli src/main.rs --bin qm3d-cli
cargo test --locked --doc
