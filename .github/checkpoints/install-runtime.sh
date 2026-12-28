#!/usr/bin/env bash
# No system changes, postinstall scripts, floating browsers or permanent server.
set -euo pipefail
dst=${1:?pass a fresh runtime directory outside the site}
test ! -e "$dst"
mkdir "$dst"
src=$(cd "$(dirname "$0")" && pwd)
get() { node -pe "JSON.parse(require('node:fs').readFileSync(process.argv[1]))[process.argv[2]]" "$src/runtime.json" "$1"; }
test "$(node -p "process.versions.node")" = "$(get node)"
cp "$src/package.json" "$src/package-lock.json" "$dst/"
npm ci --prefix "$dst" --ignore-scripts --omit=optional --no-audit --no-fund
curl --proto '=https' --tlsv1.2 --location --fail --silent --show-error --retry 3 --connect-timeout 12 --max-time 180 "$(get archive)" -o "$dst/chrome.zip"
printf '%s  %s\n' "$(get sha256)" "$dst/chrome.zip" | sha256sum --check --status
unzip -q "$dst/chrome.zip" -d "$dst"
exe="$dst/chrome-headless-shell-linux64/chrome-headless-shell"
test "$("$exe" --version)" = "Google Chrome for Testing $(get chrome)"
test "$(node -p "require(process.argv[1]).version" "$dst/node_modules/playwright/package.json")" = "$(get playwright)"
printf 'Runtime ready: Node %s, Playwright %s, Chrome for Testing %s\n' "$(get node)" "$(get playwright)" "$(get chrome)"
