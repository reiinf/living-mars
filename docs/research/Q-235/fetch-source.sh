#!/usr/bin/env bash
# Fetch exactly one source commit when absent in shallow checkout. No tag/branch writes.
set -euo pipefail
h=${1:?source commit};tag=${2:?durable release tag}
[[ "$h" =~ ^[a-f0-9]{40}$ && "$tag" =~ ^lm09-archive-[a-f0-9]{64}$ ]]
if ! git cat-file -e "$h^{commit}" 2>/dev/null; then
 git fetch --no-tags --depth=1 origin "refs/tags/$tag"
 test "$(git rev-parse 'FETCH_HEAD^{commit}')" = "$h"
fi
test "$(git rev-parse "$h^{commit}")" = "$h"
