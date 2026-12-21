# SHARPlib agent guide

`README.md` covers what the library is, installation, and code style. This file holds the owner's standing rules and changes only when the owner asks. Findings go in the bead they came from, or in a comment beside the code they explain.

## Build and test

The Python test dependencies are in the `SHARPlib` conda env; the base env has no pytest.

```bash
PY="$(conda info --base)/envs/SHARPlib/bin/python"
cmake -S . -B build/py -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_PYBIND=ON -DPython_EXECUTABLE="$PY"
cmake --build build/py --target SHARPlib_tests calc
ctest --test-dir build/py
PYTHONPATH=build/py/src/nanobind/Release "$PY" -m pytest
```

- After a C++ change, also build and run `SHARPlib_tests` in two more build directories: one with `-DNO_QC=ON`, which CI doesn't cover, and one with `-DCMAKE_CXX_COMPILER=clang++`, because CI builds with GCC and Clang and warnings are errors.
- After changing a binding's signature or docstring, build the `calc_stub` target. It rewrites the tracked `.pyi` files in `src/nanobind/nwsspc/sharp/calc/`. It also sets `__version_tuple__` from the latest git tag; if that is the only change, restore the file.

## Library rules

- **Coordinates are always valid.** Height and pressure arrays never contain `MISSING` or NaN, so library code doesn't check them and tests don't feed them bad values. Do check data arrays and scalar inputs such as layer bounds, EL and LFC pressures, and query levels.
- **NaN counts as missing.** NaN shouldn't reach the library, but QC code (`#ifndef NO_QC`) treats it like `MISSING`. `is_missing()` in `qc.h` tests for both.
- **Empty profiles are safe.** A routine that takes a profile must not read out of bounds when `N < 1`. Where the check is cheap, return `MISSING` at function entry. Keep that check outside `NO_QC`, because it protects memory, and don't throw from the bindings instead.
- **Headers define only templates and generic code.** Declare everything else in the header and define it in the `.cpp`. Cross-file inlining comes from LTO.

## Working here

- Branch from `develop` and merge back into it. Commit and push only when asked.
- Commit messages and PR descriptions carry no AI attribution or session trailers.
- In a review, list the findings with a recommendation for each and wait for a go-ahead before changing code. Call out any behaviour change.
- Physically unrealistic floating-point cases are out of scope for reviews and tests: pressure levels less than 0.01 Pa apart, signed zero, coordinate spans that overflow a float, data that interpolates to exactly -9999.
- Track work in beads (`bd`). `.beads/PRIME.md` has the commands.
