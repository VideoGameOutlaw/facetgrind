#!/bin/sh
# Builds with one compiler call per file and no build system.
#   CXX, CXXFLAGS, LDFLAGS   as usual;  OUT  output directory;  JOBS  parallel compiles
set -e
cd "$(dirname "$0")"
CXX=${CXX:-c++}
OUT=${OUT:-build}
JOBS=${JOBS:-4}
CXXFLAGS=${CXXFLAGS:--O2}
[ "$(uname)" = Darwin ] && LDFLAGS="$LDFLAGS -Wl,-adhoc_codesign"
mkdir -p "$OUT/obj"
compile() {
  o="$OUT/obj/$(echo "$1" | tr / _).o"
  if [ ! -f "$o" ] || [ "$1" -nt "$o" ] || [ -n "$(find src tests -name '*.hpp' -newer "$o" | head -1)" ]; then
    echo "$1"
  fi
}
for f in src/*/*.cpp check/*.cpp tests/*.cpp; do [ -f "$f" ] && compile "$f"; done |
  xargs -P "$JOBS" -I{} sh -c 'o="'"$OUT"'/obj/$(echo {} | tr / _).o"; '"$CXX"' -std=c++20 -ffp-contract=off -Wall -Wextra -Wshadow '"$CXXFLAGS"' -pthread -Isrc -c {} -o "$o" || exit 255'
LIB=$(ls "$OUT"/obj/src_*.o | grep -v src_cli_main)
link() { # name objects...
  n=$1; shift
  $CXX $CXXFLAGS -pthread "$@" $LDFLAGS -o "$OUT/$n"
}
link facetgrind "$OUT/obj/src_cli_main.cpp.o" $LIB
[ -f "$OUT/obj/check_main.cpp.o" ] && link facetgrind-check "$OUT/obj/check_main.cpp.o" $LIB
for t in "$OUT"/obj/tests_test_*.o; do
  [ -f "$t" ] && link "$(basename "$t" .cpp.o | sed 's/^tests_//')" "$t" $LIB
done
echo "built $OUT"
