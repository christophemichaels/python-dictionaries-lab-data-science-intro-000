#!/usr/bin/env bash
# Replay OpenAI's Lean proof of RH, GRH and ERH (openai/math, family 384) on this machine.
# Usage: bash lean_replay/replay.sh <work_dir> [--kernel]
#   needs git, curl, python3; about 8 GB of disk; about 20 minutes on 4 cores with Mathlib's prebuilt cache.
#   --kernel additionally replays every declaration, including all of Mathlib, through Lean's kernel from scratch.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
W="${1:?usage: replay.sh <work_dir> [--kernel]}"; mkdir -p "$W"; W="$(cd "$W" && pwd)"
COMMIT=25d68c071b4859f800ddbe07a3d51f37830104d2          # the release commit we checked
ROOT=OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures
export ELAN_HOME="$W/elan" PATH="$W/elan/bin:$PATH"
# 1. Lean toolchain (the exact version the proof pins)
if [ ! -x "$ELAN_HOME/bin/elan" ]; then
  curl -sSf https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh -o "$W/elan-init.sh"
  sh "$W/elan-init.sh" -y --default-toolchain none --no-modify-path
fi
elan toolchain install "$(cat "$HERE/lean-toolchain")"
# 2. Their sources at the pinned commit: shallow, blobless, sparse; only the files the proof imports are fetched
if [ ! -d "$W/repo/.git" ]; then
  git init -q "$W/repo"; git -C "$W/repo" remote add origin https://github.com/openai/math.git
  git -C "$W/repo" fetch -q --depth 1 --filter=blob:none origin "$COMMIT"
  git -C "$W/repo" sparse-checkout init --no-cone
  git -C "$W/repo" sparse-checkout set --no-cone /lean/lean-toolchain
  git -C "$W/repo" checkout -q FETCH_HEAD
fi
python3 -I "$HERE/closure.py" "$W/repo" "$ROOT" "$W/closure.txt"
diff -q "$W/closure.txt" "$HERE/closure_modules.txt" && echo "closure matches the recorded 1082 modules"
# 3. A minimal project: Mathlib pinned to their commit, their modules only (not their 60-package lakefile)
P="$W/project"; mkdir -p "$P"
cp "$HERE/lakefile.toml" "$HERE/lean-toolchain" "$HERE/Check.lean" "$P/"
python3 -I - "$W/closure.txt" "$W/repo" "$P" <<'PY'
import sys, os, shutil
mods = open(sys.argv[1]).read().split(); repo, P = sys.argv[2], sys.argv[3]
for m in mods:
    src = os.path.join(repo, 'lean', *m.split('.')) + '.lean'; dst = os.path.join(P, *m.split('.')) + '.lean'
    os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy2(src, dst)
print("copied", len(mods), "modules")
PY
cd "$P"
lake update                      # clones Mathlib at the pinned commit and unpacks its prebuilt cache
lake exe cache get
lake build OAI                   # compiles the 1082 modules; every declaration passes the kernel as it is added
lake env lean Check.lean         # type must be Mathlib's RiemannHypothesis; axioms must be the standard three
if [ "${2:-}" = "--kernel" ]; then
  lake env leanchecker --fresh "$ROOT"   # replays the module and everything it imports through the kernel
fi
