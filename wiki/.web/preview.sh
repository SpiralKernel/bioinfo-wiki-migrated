#!/usr/bin/env bash
# Keep npm's working tree outside the Obsidian vault.
set -euo pipefail
cd "$(dirname "$0")"
export BIO_DEPS="${XDG_CACHE_HOME:-$HOME/.cache}/biowiki/$(sha256sum package-lock.json | cut -c1-16)"
if [[ ! -f "$BIO_DEPS/.ready" ]]; then
  mkdir -p "$BIO_DEPS"
  cp package.json package-lock.json "$BIO_DEPS/"
  npm ci --prefix "$BIO_DEPS" --ignore-scripts --no-audit --no-fund --prefer-offline
  touch "$BIO_DEPS/.ready"
fi
if [[ "${1:-}" == "--build" ]]; then
  exec node build.mjs
fi
exec node build.mjs --dev
