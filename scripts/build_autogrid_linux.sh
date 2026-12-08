#!/usr/bin/env bash
# Author: Alexander Rahman
# Build AutoGrid 4.2.9 using its original source files and published parameter tables.
set -euo pipefail
: "${AUTOGRID_SOURCE:?Set AUTOGRID_SOURCE to the AutoGrid v4.2.9 source directory}"
: "${AUTOGRID_EXE:?Set AUTOGRID_EXE to the absolute output executable path}"
mkdir -p "$(dirname "$AUTOGRID_EXE")"
build_dir="$(mktemp -d)"
trap 'rm -f "$build_dir/default_parameters.h"; rmdir "$build_dir"' EXIT
cd "$AUTOGRID_SOURCE"
python3 - <<'PY' > "$build_dir/default_parameters.h"
import json
from pathlib import Path

for version, filename in [('4_0', 'AD4_parameters.dat'), ('4_1', 'AD4.1_bound.dat')]:
    print(f'const char *param_string_{version}[MAX_LINES] = {{')
    for line in (Path('ad4_shared') / filename).read_text().splitlines():
        if line and not line.startswith('#'):
            print(json.dumps(line + '\n') + ',')
    print('};')
PY
g++ --version
g++ -std=c++11 -O3 -Wno-write-strings -DUSE_8A_NBCUTOFF -DUSE_DOUBLE \
    -DHAVE_SYSCONF -DHAVE_ROUND -DHAVE_TIMES -DHAVE_GETRUSAGE -DHAVE_GETHOSTNAME \
    '-DPACKAGE_BUGREPORT="autodock@scripps.edu"' '-DVERSION="4.2.9"' \
    -I. -Iad4_shared -I"$build_dir" -include unistd.h \
    main.cpp bondmanager.cpp bhtree.cpp check_size.cpp setflags.cpp \
    ad4_shared/timesys.cc ad4_shared/timesyshms.cc ad4_shared/printhms.cc \
    prHMSfixed.cpp ad4_shared/printdate.cc strindex.cpp banner.cpp gpfparser.cpp \
    parsetypes.cpp atom_parameter_manager.cpp ad4_shared/read_parameter_library.cc \
    ad4_shared/parse_param_line.cc distdepdiel.cpp ad4_shared/memalloc.cc \
    calc_vina_potential.cpp ad4_shared/threadlog.cc ad4_shared/targetfile.cc \
    ad4_shared/stop.cc -lm -o "$AUTOGRID_EXE"
"$AUTOGRID_EXE" --version
