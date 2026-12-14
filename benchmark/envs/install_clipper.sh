#!/usr/bin/env bash
# CLIPper (YeoLab/clipper @ 8bbc3db) into the clips4u-clipper env, with one fix:
# PyInit_peaks() in clipper/src/peaksmodule.cc does not return the module (falls off the end: undefined
# behaviour). Built with a current g++, the call runs into usage() and the process exits with status 8
# ("Usage is ... -L <int> Effective Gene Length ..."). Patch: return PyModule_Create(&peaksmodule).
# The bundled prebuilt peaks.so is removed so the extension is compiled.
set -euo pipefail
src=$(mktemp -d)
git clone -q https://github.com/YeoLab/clipper.git "$src"
git -C "$src" checkout -q 8bbc3db
sed -i 's/^  PyModule_Create(&peaksmodule);/  return PyModule_Create(\&peaksmodule);/' "$src/clipper/src/peaksmodule.cc"
grep -q "return PyModule_Create(&peaksmodule);" "$src/clipper/src/peaksmodule.cc"
rm -f "$src/clipper/src/peaks.so"
conda run -n clips4u-clipper pip install -q --no-deps --force-reinstall "$src"
conda run -n clips4u-clipper python -c "from clipper.src.peaks import shuffle; assert len(shuffle(1000, 3, 0, .05, [30] * 50)) > 0"
rm -rf "$src"
echo "CLIPper installed"
