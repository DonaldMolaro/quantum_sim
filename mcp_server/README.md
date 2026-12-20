# quantum_sim MCP server

An [MCP](https://modelcontextprotocol.io) server that lets AI agents drive the simulator.
It is a thin Python shim around the unchanged `quantum_sim` binary. Each tool call starts
a fresh simulator process, sends it a command script on stdin, and returns JSON. Calls
share no state, so a call's result depends only on its commands and seed.

## Tools

| Tool | What it does |
| --- | --- |
| `run_commands(commands, seed=7, top_k=16, show_state_tables=false)` | Runs commands in a new session. Returns each command's output, any errors, and `final_state`: the most probable amplitudes, a Bloch vector per qubit, and the classical bits. |
| `sample(commands, shots=1024, seed=7)` | Runs the circuit `shots` times and returns a histogram of the classical register. |
| `visualize(commands, title="circuit", seed=7)` | Writes a standalone HTML page that replays the circuit step by step, using `viewer/viewer.html`. Returns its path. |
| `help(topic="ALL")` | The simulator's command reference: `ALL`, `TOPICS`, `GATES`, `ALGORITHMS` or `UTILITY`. |

`commands` takes one simulator command per item, for example
`["INIT 2 2", "H 0", "CX 0 1", "MEASURE 0 0", "MEASURE 1 1"]`. Qubits are little-endian:
`|001>` means q0 = 1. Histograms and classical bits are written MSB→LSB, so c0 is the
rightmost bit.

The file commands `SAVE`, `LOAD`, `EXPORT` and `SHOTS` are refused because they would let
a caller read or write arbitrary paths. The server runs `SHOTS` and `EXPORT` itself, inside
a private temp directory, for the `sample` and `visualize` tools.

## Run locally (stdio)

```bash
make quantum_sim mcp-venv        # builds the binary; installs the MCP SDK into .venv
```

Register it with Claude Code:

```bash
claude mcp add quantum-sim -- "$PWD/.venv/bin/python" "$PWD/mcp_server/server.py"
```

Other hosts that use an `mcpServers` JSON config, such as Claude Desktop, can use this entry:

```json
{
  "mcpServers": {
    "quantum-sim": {
      "command": "/absolute/path/to/quantum_sim/.venv/bin/python",
      "args": ["/absolute/path/to/quantum_sim/mcp_server/server.py"]
    }
  }
}
```

## Run in Docker (stdio)

```bash
docker build -t quantum-sim-mcp .
mkdir -p viewer/exports/mcp
claude mcp add quantum-sim -- docker run -i --rm \
  --user "$(id -u):$(id -g)" \
  -v "$PWD/viewer/exports/mcp:/output:z" \
  -e QSIM_MCP_OUTPUT_DIR_HOST="$PWD/viewer/exports/mcp" \
  quantum-sim-mcp
```

The host starts one container per session. The pieces of the command:

- The `-v` mount keeps the pages that `visualize` writes. Inside the container they go to
  `/output`, and `QSIM_MCP_OUTPUT_DIR_HOST` makes the tool report the path on your machine.
- `--user` lets the container write to a folder you own.
- `:z` lets it do so on SELinux hosts such as Fedora and RHEL. Other hosts ignore it.
- `run_commands`, `sample` and `help` don't need the mount, the user or the variable.

You can add `--memory` and `--cpus` to cap resources.

## Configuration

| Variable | Default | Meaning |
| --- | --- | --- |
| `QSIM_BINARY` | `<repo>/quantum_sim` | Simulator binary |
| `QSIM_MCP_OUTPUT_DIR` | `<repo>/viewer/exports/mcp` | Where `visualize` writes pages |
| `QSIM_MCP_OUTPUT_DIR_HOST` | (unset) | The output folder as the caller sees it, used in `visualize` replies (Docker) |
| `QSIM_MCP_TIMEOUT` | `60` | Seconds allowed per call; the process is killed after that |
| `QSIM_MCP_MAX_QUBITS` | `20` | Largest `INIT` accepted |
| `QSIM_MCP_MAX_COMMANDS` | `2000` | Commands per call |
| `QSIM_MCP_MAX_SHOTS` | `100000` | Shots per `sample` call |
| `QSIM_MCP_MEMORY_MB` | `4096` | Address-space limit per simulator process (`0` = none) |
| `QSIM_MCP_MAX_CONCURRENCY` | `2` | Simulator processes allowed to run at once |

Algorithm commands such as `GROVER` or `SHOR` create their own registers, so `MAX_QUBITS`
doesn't apply to them. The timeout and the memory limit cover them instead.

## Tests

```bash
make test-mcp
```

The tests start the server over stdio with the official MCP client, the same way an AI host
does, and call every tool.

## Not included (yet)

- **Long jobs.** Every call returns within `QSIM_MCP_TIMEOUT`. There is no
  submit/status/result job queue, because typical runs finish in well under a second.
- **HTTP transport.** stdio only. A shared HTTP service would need authentication in front
  of it.
