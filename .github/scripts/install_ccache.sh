#!/usr/bin/env bash
# Install ccache on a Linux CI runner without letting a transient network
# failure fail the job.
#
# AMReX's dependencies_ccache.sh fetches the release tarball with one bare
# wget and no error checking, so a single failed download (a GitHub release
# CDN hiccup) fails "Install Ccache" -- and with it the whole build job --
# before anything is compiled.  This fetches the same pinned release with
# retries, checks the archive and the binary, and falls back to the
# distribution's ccache if the release still cannot be had: a different
# ccache version only costs cache hits, while no ccache costs the job.
#
# Usage: install_ccache.sh [version] [install_dir]
set -uo pipefail

# Same version as AMReX's dependencies_ccache.sh (AMReX's mmclt.py may
# depend on it).
CVER="${1:-4.12.2}"
DEST="${2:-/usr/local/bin}"
NAME="ccache-${CVER}-linux-x86_64"
URL="https://github.com/ccache/ccache/releases/download/v${CVER}/${NAME}.tar.xz"

SUDO=""
if [ ! -w "${DEST}" ]; then
  SUDO="sudo"
fi

workdir=$(mktemp -d)
trap 'rm -rf "${workdir}"' EXIT

fetched=0
for attempt in 1 2 3 4 5; do
  # --retry-all-errors also retries on HTTP 5xx and connection resets, which
  # are what the release CDN returns when it fails.
  if curl -fsSL --retry 3 --retry-all-errors --connect-timeout 20 \
       --max-time 300 -o "${workdir}/${NAME}.tar.xz" "${URL}" &&
     tar -xJf "${workdir}/${NAME}.tar.xz" -C "${workdir}" &&
     "${workdir}/${NAME}/ccache" --version > /dev/null; then
    fetched=1
    break
  fi
  echo "install_ccache: attempt ${attempt} to fetch ${URL} failed" >&2
  rm -rf "${workdir:?}/${NAME}" "${workdir:?}/${NAME}.tar.xz"
  sleep $((attempt * 10))
done

if [ "${fetched}" -eq 1 ]; then
  ${SUDO} install -m 0755 "${workdir}/${NAME}/ccache" "${DEST}/ccache"
else
  echo "::warning::install_ccache: could not fetch ccache ${CVER}; using the" \
       "distribution package instead (cache hits may be lower)." >&2
  for attempt in 1 2 3; do
    APT_SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
      APT_SUDO="sudo"
    fi
    if ${APT_SUDO} apt-get update -q &&
       ${APT_SUDO} apt-get install -y -q ccache; then
      break
    fi
    sleep $((attempt * 10))
  done
fi

# Fail only if there is genuinely no ccache to use.
if ! command -v ccache > /dev/null; then
  echo "install_ccache: no ccache available" >&2
  exit 1
fi
ccache --version | head -n 1
