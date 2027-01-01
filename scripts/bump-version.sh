#!/bin/bash
# bump-version.sh — Update version strings across all files atomically.
# Usage: bash scripts/bump-version.sh 1.0.13

set -euo pipefail

if [ $# -ne 1 ]; then
    echo "Usage: $0 <version>"
    echo "  e.g. $0 1.0.13"
    exit 1
fi

NEW_VERSION="$1"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Validate version format (major.minor.patch)
if ! [[ "$NEW_VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    echo "ERROR: Version must be in X.Y.Z format (got: $NEW_VERSION)" >&2
    exit 1
fi

# 1. CITATION.cff
sed -i "s/^version: \".*\"/version: \"$NEW_VERSION\"/" "$SCRIPT_DIR/CITATION.cff"

# 2. L3Rseq dispatcher
sed -i "s/^VERSION=\".*\"/VERSION=\"$NEW_VERSION\"/" "$SCRIPT_DIR/L3Rseq"

# 3. CHANGELOG.md — the "[Unreleased]" section becomes this release, and a
#    new empty "[Unreleased]" heading is put above it. Without an
#    "[Unreleased]" section a placeholder section is added at the top.
if ! grep -q "## \[$NEW_VERSION\]" "$SCRIPT_DIR/CHANGELOG.md"; then
    DATE=$(date +%Y-%m-%d)
    HEADER="## [$NEW_VERSION] - $DATE"
    if grep -q '^## \[Unreleased\]' "$SCRIPT_DIR/CHANGELOG.md"; then
        sed -i "0,/^## \[Unreleased\].*/s//## [Unreleased]\n\n$HEADER/" "$SCRIPT_DIR/CHANGELOG.md"
    else
        # Insert before the first line that starts with "## ["
        sed -i "0,/^## \[/s/^## \[/$HEADER\n\n### Changed\n- (describe changes)\n\n## [/" "$SCRIPT_DIR/CHANGELOG.md"
    fi
fi

# Verify
echo "Version bumped to $NEW_VERSION:"
grep "^version:" "$SCRIPT_DIR/CITATION.cff"
grep "^VERSION=" "$SCRIPT_DIR/L3Rseq"
head -8 "$SCRIPT_DIR/CHANGELOG.md" | grep "## \["

# The Bayes container stays on the image named in its devcontainer.json.
echo ""
echo "When the image of v$NEW_VERSION is published and tested, review the pin of the Bayes container"
echo "(.devcontainer/claude-code-bayes/README.md). It is now:"
grep '"L3RSEQ_IMAGE_TAG"' "$SCRIPT_DIR/.devcontainer/claude-code-bayes/devcontainer.json"
