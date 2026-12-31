#!/bin/sh
# Builds GMP 6.3.0. Usage: build_gmp.sh PREFIX [CONFIGURE_ARGS...]
set -e
PREFIX=$1
shift
SHA=a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
for url in https://ftpmirror.gnu.org/gnu/gmp https://gmplib.org/download/gmp https://ftp.gnu.org/gnu/gmp; do
  if curl -fL --retry 2 --connect-timeout 30 --max-time 300 -o gmp-6.3.0.tar.xz "$url/gmp-6.3.0.tar.xz"; then
    # macOS has shasum, manylinux only sha256sum, and the BSD sha256sum of macOS 15 cannot -c from stdin
    got=$(shasum -a 256 gmp-6.3.0.tar.xz 2>/dev/null || sha256sum gmp-6.3.0.tar.xz)
    [ "${got%% *}" = "$SHA" ] && break
    echo "checksum mismatch from $url"
  fi
  rm -f gmp-6.3.0.tar.xz
done
test -f gmp-6.3.0.tar.xz
tar xf gmp-6.3.0.tar.xz
cd gmp-6.3.0
# a GMP tuned for the build machine's CPU crashes on older ones
FAT=
[ "$(uname -m)" = x86_64 ] && FAT=--enable-fat
# with chained fixups (macOS >= 12 targets), libgmp.dylib on x86_64 jumps through unbound pointers
if [ "$(uname -s)" = Darwin ] && [ "$(uname -m)" = x86_64 ]; then
  export MACOSX_DEPLOYMENT_TARGET=${MACOSX_DEPLOYMENT_TARGET:-11.0}
fi
./configure --prefix="$PREFIX" --enable-cxx $FAT "$@"
make -j"$(getconf _NPROCESSORS_ONLN)"
make install
