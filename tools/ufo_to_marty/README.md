# UFO to MARTY

`ufo-to-marty` converts a Universal Feynman Output (UFO) directory into a
standalone C++ class derived from `mty::Model`.

The converter imports vertices directly as pre-computed MARTY Feynman rules.
This avoids trying to reconstruct a non-unique Lagrangian from already-derived
vertices. The generic core helper `mty::AddExternalFeynmanRule` is intentionally
small and independent of the Python importer.

## Architecture

The implementation is split into independent layers:

1. `loader.py` imports the UFO in a separate Python process and creates a
   JSON-compatible snapshot. `legacy_python.py` transparently patches trusted
   Python-2-era UFO code in a disposable copy when required.
2. `ir.py` defines a backend-independent intermediate representation.
3. `validator.py` checks particles, antiparticles, PDGs, references, coupling
   maps and tensor structures.
4. `expressions.py` translates scalar UFO expressions to CSL.
5. `structures.py` translates Lorentz and colour structures.
6. `backend_marty.py` writes the MARTY class, manifest and verifier.
7. `conventions.py` centralises every convention-sensitive choice.

The UFO loader has no MARTY dependency, and the MARTY backend does not import
or execute UFO Python modules. A future backend or convention change can
therefore reuse the same loader and intermediate representation.

## Installation

From the MARTY source tree:

```bash
python3 -m venv .venv-ufo
source .venv-ufo/bin/activate
python -m pip install -e tools/ufo_to_marty
```

Python 3.10 or newer is required. The package has no third-party Python
runtime dependency.

## Usage

Inspect a UFO before conversion:

```bash
ufo-to-marty inspect /path/to/MyModel_UFO --strict
```

Generate a model:

```bash
ufo-to-marty convert /path/to/MyModel_UFO generated/MyModel \
  --model-name MyModel
```

The output directory contains:

- `mymodel.h` and `mymodel.cpp`: generated MARTY model;
- `mymodel.manifest.json`: source counts, active conventions, aliases,
  generated/skipped vertices and diagnostics;
- `verify_mymodel.cpp`: runtime consistency check.

Compile the generated verifier against an installed MARTY:

```bash
g++ -std=c++20 verify_mymodel.cpp mymodel.cpp \
  -I/path/to/marty/include -L/path/to/marty/lib -lmarty -o verify_mymodel
./verify_mymodel
```

A generated model can then be used like any other `mty::Model`:

```cpp
#include "mymodel.h"

mty::ufo::MyModel model;
auto particle = model.getUFOParticle("zp");
auto coupling = model.getUFOCoupling("GC_1");
```

### Runtime rules, amplitudes and diagrams

The generated verifier is also a small interactive physics probe. It can print
or display the imported Feynman rules, construct a tree-level process from UFO
particle aliases, print the analytical amplitude, calculate its square and
save the graph data for headless inspection.

Print and visualize rules containing a given particle:

```bash
./verify_mymodel --dump-rules 20 --particle zp
./verify_mymodel --show-rules 20 --particle zp
./verify_mymodel --save-rules zprime_rules.json --particle zp
```

Construct a process. `--incoming` and `--outgoing` are repeatable and preserve
the UFO particle/antiparticle alias:

```bash
./verify_mymodel \
  --incoming e- --incoming e+ \
  --outgoing mu- --outgoing mu+ \
  --force-particle zp \
  --save-amplitude ee_to_mumu_zp.json
```

The analytical amplitude is printed automatically with `mty::Display`. Add
`--show-amplitude` to launch MARTY's diagram viewer or
`--squared-amplitude` to print the spin/polarization-summed squared amplitude.
`--expect-diagrams N` requires an exact topology count, while
`--expect-min-diagrams N` only imposes a lower bound.  The `Show()` options are
deliberately manual because they require a graphical desktop; the CTest
amplitude checks remain headless.

Rule visualization is reconstructed from the imported rule field product using
one internal vertex and one contracted external insertion per leg.  It does not
re-run the Lagrangian-to-rule derivation, which is intentionally bypassed for
UFO vertices.  Consequently `--show-rules` and `--save-rules` exercise the same
particle/conjugation information as the imported rule while remaining
independent of the bookkeeping interaction term.

## Configurable conventions

A JSON profile can override convention-sensitive choices without modifying the
loader or backend. For example:

```json
{
  "name": "custom-ufo-profile",
  "all_momenta_incoming": true,
  "ufo_leg_numbering_starts_at_one": true,
  "coupling_contains_vertex_i": true,
  "proj_m_is_left": true,
  "conjugate_negative_pdg_member": true
}
```

Use it with either command:

```bash
ufo-to-marty inspect MyModel_UFO --strict --conventions conventions.json
ufo-to-marty convert MyModel_UFO generated/MyModel \
  --model-name MyModel --conventions conventions.json
```

Unknown keys and non-boolean option values fail explicitly.

## Validation

The Python stage checks:

- unique particle, parameter, coupling and Lorentz names;
- particle/antiparticle symmetry and duplicate PDGs;
- supported spins and colour representations;
- every particle, Lorentz and coupling reference used by each vertex;
- coupling matrix indices and Lorentz spin signatures;
- cyclic or blocked parameter/coupling dependency graphs;
- parsability of every Lorentz and colour structure.

The generated C++ model checks at runtime:

- UFO particle alias and imported rule counts;
- that every rule is non-empty and non-zero;
- vertex arity;
- particle identity and particle/antiparticle conjugation for every leg;
- expansion of every imported rule at fresh momenta, exercising MARTY's
  amplitude-construction path.

Strict conversion is the default. `--allow-unsupported` skips only affected
vertices and records each reason in the manifest. The imported rule cache is
marked authoritative, including when all vertices are skipped, so MARTY cannot
silently replace it with unrelated rules from a bookkeeping Lagrangian.

## Supported subset

The current backend supports:

- scalar, Dirac/Majorana fermion and vector fields;
- singlet, triplet, anti-triplet, sextet, anti-sextet and octet colour reps;
- `P`, `PSlash`, `Metric`, `Gamma`, `Gamma5`, `ProjM`, `ProjP`, `Sigma`,
  Lorentz `Identity`, `Epsilon` and charge-conjugation `C`;
- colour `Identity`, `T`, `f`, `d`, `Epsilon` and `EpsilonBar`;
- common scalar functions, complex arithmetic and complex conjugation.

The importer deliberately rejects unsupported spin representations and ghost
fields instead of approximating them with physically different MARTY fields.
UV/R2 counterterm collections, form factors and decay tables are not imported
in this first version; the generated manifest concerns ordinary UFO particles,
parameters, couplings, Lorentz objects and vertices.

## Tests

Run the Python tests directly:

```bash
cd tools/ufo_to_marty
PYTHONPATH=. python3 -m unittest discover -s tests -v
```

The minimal self-contained fixtures cover dark photon, chiral `Z'`, HNL and a
coloured quark-gluon vertex.  Besides the four basic runtime verifiers, CTest
checks rule-diagram reconstruction and the following exact tree-level topology
counts:

- dark photon: two diagrams for `e- e+ -> e- e+`;
- chiral `Z'`: two diagrams for `mu- mu+ -> mu- mu+`;
- HNL: one diagram for `N -> e- W+`;
- QCD: two gluon-mediated diagrams for `q q~ -> q q~`.

The root CMake project generates, compiles and runs these C++ tests:

```bash
cmake --build build
ctest --test-dir build -L ufo-import --output-on-failure
```

Disable these importer integration targets with:

```bash
cmake .. -DMARTY_ENABLE_UFO_IMPORTER_TESTS=OFF
```

## Security note

A UFO is executable Python code. The loader runs it in a fresh isolated Python
process with a timeout, preventing module-state pollution of the converter.
This is not an operating-system sandbox: only convert UFO models from trusted
sources.

Legacy UFOs generated with Python 2 syntax are supported through a conservative
compatibility pass. The source directory is scanned, copied only when a patch is
needed, and never modified in place. The temporary copy converts common legacy
constructs such as `raise Error, message`, `except Error, variable`, print
statements, `xrange`, old dictionary iterators and Python-2 scalar type names.
The applied files and transformation counts are recorded under
`metadata.legacy_python_patch` in the loader snapshot and generated manifest.

## Public real-model integration tests

An opt-in suite downloads public scalar, dark-photon, HeavyN and anomaly-free
Z-prime UFO archives and checks loading, model-specific content, diagnostics,
conversion manifests and optionally generated C++ syntax. It is kept outside
the default offline test run because UFO archives execute third-party Python
code and require network access.

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py
```

See `tools/ufo_to_marty/tests/external/README.md` for the model catalog and all
commands.
