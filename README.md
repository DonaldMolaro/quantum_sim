# quantum_sim
Quantum Computing Simulator in C++

This is a quantum computing simulator based on the paper "Quantum Computing without the Linear Algebra" by Aws Albarghouthi.

Aws has an implementation in Python, but this one is in C++.

Much of the code was created by NotebookLM, with subsequent additions and refactors by Codex (OpenAI).

## White Paper

- [WHITE_PAPER.md](WHITE_PAPER.md): system overview, usage guide, and self-training path through the course and examples

## Interactive Circuit Player

Open [viewer/index.html](viewer/index.html) in a browser to step through
superposition, interference, and Bell-state experiments. Probability bars,
phase arrows, and Bloch spheres follow snapshots from the C++ simulator.
Works offline. See [viewer/README.md](viewer/README.md) to regenerate the data.

## Build (CMake)

```bash
cmake -S . -B build
cmake --build build -j
```

## Tests (CMake)

```bash
ctest --test-dir build --output-on-failure
ctest --test-dir build -R test-slow --output-on-failure
ctest --test-dir build -R test-demo --output-on-failure

# Example smoke/lab checks
cmake --build build --target test-examples
cmake --build build --target test-labs
```

## Coverage Gate (CMake)

```bash
cmake -S . -B build-cov -DQSIM_ENABLE_COVERAGE=ON
cmake --build build-cov -j
cmake --build build-cov --target coverage-check
```

## Visual Viewer

Export a session and explore it in the browser (no server, no dependencies):

```
QSIM> INIT 2 0
QSIM> H 0
QSIM> CX 0 1
QSIM> EXPORT bell.json
```

Open [viewer/viewer.html](viewer/viewer.html) in a browser, then load `bell.json` (button or drag-and-drop).
You get the circuit diagram, a step scrubber (arrow keys, play), amplitude bars colored by phase,
and a draggable Bloch sphere per qubit.

`EXPORT` records a snapshot after every gate for registers up to 10 qubits. Algorithm commands are
recorded too (up to 12 qubits), and each export holds the most recent circuit:

| Command | Steps shown |
|---|---|
| `GROVER`, `GROVER AUTO`, `QUBO GROVER`, `QUBO DEMO` | `H⊗n`, then oracle (`Uf`) and diffusion (`Us`) per iteration |
| `LATIN` | the same Grover steps on 12 qubits, then the measurements |
| `QPE` | `X`, `H`, controlled-phase gates, then the inverse QFT block |
| `SHOR` (N up to 15) | `X`, `QFT`, one controlled-`U` per control qubit, `iQFT`, measurements (last attempt) |
| `QCOUNT` | one step per probe: the state after k Grover iterations, with its success probability |
| `DEUTSCH_JOZSA`, `BV`, `QEC`, `QRNG` | every gate and measurement; the oracle is one block for Deutsch-Jozsa |
| `VQA QAOA`, `QAOA`, `VQE` | the final optimized circuit only (the search runs hundreds of circuits) |
| `SIMON`, `ANNEAL`, `TSP`, `QUBO EXACT` | nothing: these are classical in this simulator, so there is no quantum state |

Each snapshot keeps the 256 most probable amplitudes (the omitted probability is recorded) so exports
stay small; Bloch vectors always come from the full state.

### Render every example

```bash
scripts/render_examples.sh              # run all examples, write viewer/exports/
scripts/render_examples.sh --only qpe   # only examples whose name contains "qpe"
```

This builds `quantum_sim`, runs the `examples/*.qsim` files, one representative run of each algorithm,
and the commands in the code blocks of `examples/*.md`, then writes a self-contained HTML page for each
plus `viewer/exports/index.html` linking them all (needs `python3`; the output folder is git-ignored).
The tutorial pages are a best-effort replay titled by the section heading each code block sits under.
A fixed `--seed` (default 7) keeps measurement outcomes reproducible.

## MCP Server

`mcp_server/` exposes the simulator to AI agents (Claude Code, Claude Desktop, IDE agents) as a
[Model Context Protocol](https://modelcontextprotocol.io) server with four tools: `run_commands`
(final state and per-command output), `sample` (measurement histogram over many shots),
`visualize` (a step-by-step viewer page) and `help`. Quick start:

```bash
make quantum_sim mcp-venv
claude mcp add quantum-sim -- "$PWD/.venv/bin/python" "$PWD/mcp_server/server.py"
```

Or run it in Docker with `docker build -t quantum-sim-mcp .`. See `mcp_server/README.md` for
configuration, limits and `make test-mcp`.

## Benchmark CSV

Generate Grover benchmark output in CSV format:

```bash
./scripts/benchmark_csv.sh
```

Default output: `benchmarks/grover_bench.csv`.

## Project Layout

- `state.hh`, `state.cc`: core quantum state and gates
- `display.cc`: state visualization
- `mcp_server/`: MCP server wrapping the CLI for AI agents (`Dockerfile` at the root)
- `viewer/`: browser viewer for `EXPORT` files; `cli/viz_export.*` writes the JSON
- `math/`: bit operations and modular arithmetic helpers
- `algorithms/`: core Grover/Shor routines (no demo output)
- `algorithms/shor_classical.*`: continued fractions + order extraction helpers
- `algorithms/shor_quantum.*`: quantum order-finding routines
- `demos/`: CLI/demo wrappers for Shor and Latin square output
- `tests/`: unit tests and Grover tests
- `cli/`: interactive CLI driver program
- `examples/`: worked CLI transcripts (see `examples/README.md` for the index)

## Style Notes

- Include order: project headers first, then standard library headers.

## Conventions

- Bit ordering uses little-endian indexing: qubit 0 is the least-significant bit.
- Registers are laid out as contiguous ranges; for Shor, target comes first, then control.
- Register ranges are represented by `QubitRange` (`start`, `end`, `size()`), used in `RegisterLayout`.
- QFT has two equivalent simulator paths selected with `QFTMODE`:
  - `DIRECT` (default): direct matrix-style transform, usually faster here.
  - `GATE`: explicit gate decomposition with controlled phase rotations.

## Gate Index (CLI)

Single-qubit:
`H`, `X`, `Y`, `Z`, `S`, `T`, `RX`, `RY`, `RZ`, `RU`

Two-qubit (controlled):
`CX` (`CNOT`), `CZ`, `CY`, `CH`, `CRX`, `CRY`, `CRZ`, `CU`

Three-qubit:
`CCX` (`TOFFOLI`)

Other:
`SWAP`
