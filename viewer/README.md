# Circuit Player

Open [index.html](index.html) in a browser. The three lessons work offline, including
from a `file://` URL. No packages, server, CDN, or cloud account are required.

Use **Next gate**, **Previous**, and **Reset**, or select a gate in the circuit.
Predict the next transition before revealing it. Compare measurement branches
with the selector: these are conditional outcomes, not randomly sampled shots.
An impossible outcome is never forced (H-Z-H always measures 1).

The views show joint computational-basis probabilities, complex amplitudes with
phase arrows, and each qubit's reduced Bloch vector. A zero amplitude has no
defined phase. Bloch-vector length is not purity: purity is `(1 + length^2) / 2`.
Phase arrows remove global phase using the first nonzero amplitude as reference;
the numeric complex amplitudes retain the simulator's original phase convention.
The center has purity 0.5, not zero. The full Bell state remains pure even though
each local vector is at the center.

## Regenerate From the Simulator

```sh
make visualizations
make test-visualizations
```

Regeneration requires the normal C++17 build tools. The visualization checks use
Python 3 and Node.js (built-in modules only); opening the viewer needs neither.

Or:

```sh
cmake -S . -B build
cmake --build build --target visualizations
ctest --test-dir build -R test-visualizations --output-on-failure
```

`tools/export_visual_lessons.cc` runs the real C++ `State` engine after every gate
and exports both measurement branches to `lessons.js`. That generated file is
included so readers can open the player immediately. The browser renders the
snapshots and does not implement a second quantum simulator. Regenerate the
snapshots when changing the lesson definitions or state engine.

This first version contains curated lessons, not an editor for arbitrary circuits
or a live connection to the CLI. Gates are highlighted after execution. Classical
bits show their initialization until a measurement records an outcome. The CLI
transcript is available below each lesson; CLI measurements are sampled.

Continue with Modules 1-3 of [the course](../examples/course.md) and the
[Bell-state lab](../examples/lab_bell_states.md). Test your predictions with
`DISPLAY`, `BLOCH`, `CHECK BELL PHI+`, and repeated measurements via `SHOTS`.
