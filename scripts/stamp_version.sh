#!/bin/bash
cd "$(dirname "$0")/.." && cat $(ls scripts/*.sh scripts/*.py data/* src/* | LC_ALL=C sort) | sha1sum | cut -c1-12 > scripts/VERSION && cat scripts/VERSION
