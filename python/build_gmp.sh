#!/bin/sh
# Builds shared GMP 6.3.0 for the wheels. Usage: build_gmp.sh PREFIX
set -e
PREFIX=$1
SHA=a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
# manylinux has only sha256sum, macOS may have only shasum
SUM=sha256sum
command -v sha256sum > /dev/null || SUM="shasum -a 256"
for url in https://gmplib.org/download/gmp https://ftpmirror.gnu.org/gnu/gmp https://ftp.gnu.org/gnu/gmp; do
  curl -fL --retry 2 --connect-timeout 30 --max-time 300 -o gmp-6.3.0.tar.xz "$url/gmp-6.3.0.tar.xz" &&
    echo "$SHA  gmp-6.3.0.tar.xz" | $SUM -c && break
  rm -f gmp-6.3.0.tar.xz
done
test -f gmp-6.3.0.tar.xz
tar xf gmp-6.3.0.tar.xz
cd gmp-6.3.0
# a GMP tuned for the build machine's CPU crashes on older ones
FAT=
[ "$(uname -m)" = x86_64 ] && FAT=--enable-fat
./configure --prefix="$PREFIX" --enable-cxx --enable-shared --disable-static $FAT
make -j"$(getconf _NPROCESSORS_ONLN)"
make install
