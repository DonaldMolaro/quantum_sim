"""MCP server for the quantum_sim command-line simulator.

The simulator binary is unchanged: each tool call starts a fresh `quantum_sim`
process, feeds it a command script on stdin, and turns the output into JSON.
Nothing is shared between calls, so every call is reproducible from its
commands and seed.

Run it with stdio transport (the AI host starts it):

    .venv/bin/python mcp_server/server.py

Configuration (environment variables):

    QSIM_BINARY              path to quantum_sim        (default: <repo>/quantum_sim)
    QSIM_MCP_OUTPUT_DIR      where visualize writes     (default: <repo>/viewer/exports/mcp)
    QSIM_MCP_OUTPUT_DIR_HOST that folder as the caller sees it (Docker mounts); used in replies
    QSIM_MCP_TIMEOUT         seconds per call           (default: 60)
    QSIM_MCP_MAX_QUBITS      largest INIT allowed       (default: 20)
    QSIM_MCP_MAX_COMMANDS    commands per call          (default: 2000)
    QSIM_MCP_MAX_SHOTS       shots per sample call      (default: 100000)
    QSIM_MCP_MEMORY_MB       address-space cap per run  (default: 4096, 0 = none)
    QSIM_MCP_MAX_CONCURRENCY simulator runs at once     (default: 2)
"""

from __future__ import annotations

import asyncio
import json
import os
import re
import sys
import tempfile
import time
from typing import Any

from mcp.server.fastmcp import FastMCP

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _env_int(name: str, default: int) -> int:
    try:
        return int(os.environ.get(name, default))
    except ValueError:
        return default


BINARY = os.environ.get("QSIM_BINARY", os.path.join(ROOT, "quantum_sim"))
OUTPUT_DIR = os.environ.get("QSIM_MCP_OUTPUT_DIR", os.path.join(ROOT, "viewer", "exports", "mcp"))
VIEWER_HTML = os.path.join(ROOT, "viewer", "viewer.html")
TIMEOUT = _env_int("QSIM_MCP_TIMEOUT", 60)
MAX_QUBITS = _env_int("QSIM_MCP_MAX_QUBITS", 20)
MAX_COMMANDS = _env_int("QSIM_MCP_MAX_COMMANDS", 2000)
MAX_SHOTS = _env_int("QSIM_MCP_MAX_SHOTS", 100000)
MEMORY_MB = _env_int("QSIM_MCP_MEMORY_MB", 4096)
MAX_CONCURRENCY = max(1, _env_int("QSIM_MCP_MAX_CONCURRENCY", 2))

# Commands that read or write files. The server runs those itself (sample, visualize)
# inside a private temp directory; callers may not name paths.
FILE_COMMANDS = {"SAVE", "LOAD", "EXPORT", "SHOTS"}
HELP_TOPICS = {"TOPICS", "GATES", "ALGORITHMS", "UTILITY", "ALL"}
PROMPT = "QSIM> "
MAX_OUTPUT_CHARS = 20000

INSTRUCTIONS = """\
quantum_sim is an educational state-vector quantum simulator driven by a small command
language, one command per list item, e.g. ["INIT 2 2", "H 0", "CX 0 1", "MEASURE 0 0",
"MEASURE 1 1"]. INIT <qubits> [classical bits] starts a circuit. Qubits are little-endian:
q0 is the least-significant (rightmost) bit of a basis state such as |10>.
Gates: H X Y Z S T SDG TDG, RX/RY/RZ/P <q> <angle>, CX CZ CP SWAP CCX CSWAP MCX, MEASURE <q> <c>.
Algorithms run as single commands: GROVER, BV, DEUTSCH_JOZSA, SIMON, SHOR, QPE, QCOUNT,
VQA, VQE, ANNEAL, ... Call the help tool for exact syntax before guessing.
Tools: run_commands (final state + per-command output), sample (measurement counts over
many shots), visualize (step-by-step HTML viewer page), help (command reference).
"""

mcp = FastMCP("quantum-sim", instructions=INSTRUCTIONS, log_level="WARNING")
_slots = asyncio.Semaphore(MAX_CONCURRENCY)


class ToolError(Exception):
    """A problem with the caller's input or the simulator run, reported to the client."""


# --------------------------------------------------------------------------- helpers

def validate_commands(commands: list[str]) -> list[str]:
    """Return the commands to run, or raise ToolError for anything the server refuses."""
    if not isinstance(commands, list) or not all(isinstance(c, str) for c in commands):
        raise ToolError("commands must be a list of strings, one simulator command each")
    cleaned = []
    for i, raw in enumerate(commands):
        if "\n" in raw or "\r" in raw:
            raise ToolError("command %d contains a line break; give one command per list item" % i)
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        tokens = line.split()
        name = tokens[0].upper()
        if name in FILE_COMMANDS:
            raise ToolError("command %d (%s): file commands are disabled here; use the sample tool "
                            "for SHOTS and the visualize tool for EXPORT" % (i, name))
        if name == "QUIT":
            raise ToolError("command %d: QUIT is not needed; each call ends on its own" % i)
        if name == "INIT" and len(tokens) > 1:
            try:
                n = int(tokens[1])
            except ValueError:
                n = 0
            if n > MAX_QUBITS:
                raise ToolError("command %d: INIT %d exceeds this server's limit of %d qubits"
                                % (i, n, MAX_QUBITS))
        cleaned.append(line)
    if not cleaned:
        raise ToolError("no commands to run")
    if len(cleaned) > MAX_COMMANDS:
        raise ToolError("too many commands (%d); the limit is %d" % (len(cleaned), MAX_COMMANDS))
    return cleaned


def _limit_memory() -> None:  # runs in the child before exec
    if MEMORY_MB > 0:
        import resource
        limit = MEMORY_MB * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


async def run_simulator(script: list[str], seed: int, workdir: str) -> str:
    """Run one simulator process on `script` (QUIT is appended) and return its combined output."""
    if not os.access(BINARY, os.X_OK):
        raise ToolError("simulator binary not found at %s (build it with `make quantum_sim` "
                        "or set QSIM_BINARY)" % BINARY)
    env = dict(os.environ, QSIM_RNG_SEED=str(seed))
    stdin = ("\n".join(["SEED %d" % seed] + script + ["QUIT"]) + "\n").encode()
    async with _slots:
        proc = await asyncio.create_subprocess_exec(
            BINARY, cwd=workdir, env=env, preexec_fn=_limit_memory,
            stdin=asyncio.subprocess.PIPE, stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.STDOUT)
        try:
            out, _ = await asyncio.wait_for(proc.communicate(stdin), timeout=TIMEOUT)
        except asyncio.TimeoutError:
            proc.kill()
            await proc.wait()
            raise ToolError("the simulator did not finish within %ds; try fewer qubits or "
                            "a smaller problem" % TIMEOUT)
    text = out.decode(errors="replace")
    if proc.returncode != 0:
        tail = text[-500:].strip()
        raise ToolError("the simulator stopped unexpectedly (exit status %d, possibly out of "
                        "memory). Last output: %s" % (proc.returncode, tail))
    return text


def split_transcript(text: str, script: list[str]) -> list[tuple[str, str]]:
    """Pair each command of the script (after the leading SEED) with the output it printed."""
    chunks = text.split(PROMPT)[1:]  # chunk 0 is the start-up banner
    full = ["SEED"] + script + ["QUIT"]
    pairs = []
    for i, cmd in enumerate(full):
        pairs.append((cmd, chunks[i] if i < len(chunks) else ""))
    return pairs[1:-1]


_TABLE_RULE = re.compile(r"^={20,}\s*$")


def strip_state_tables(output: str) -> str:
    """Drop the ===== framed state tables the shell prints after gates (run_commands returns
    the final state as structured data instead)."""
    kept, inside = [], False
    for line in output.splitlines():
        if _TABLE_RULE.match(line):
            inside = not inside
            continue
        if not inside:
            kept.append(line)
    return "\n".join(l for l in kept if l.strip()).strip()


def find_errors(pairs: list[tuple[str, str]]) -> list[dict[str, Any]]:
    errors = []
    for i, (cmd, out) in enumerate(pairs):
        for line in out.splitlines():
            s = line.strip()
            if (s.startswith(("Error", "Unknown command", "Operation failed"))
                    or re.match(r"^[A-Za-z][\w -]* error:", s)):
                errors.append({"index": i, "command": cmd, "message": s})
    return errors


def describe_state(snapshot: dict[str, Any], top_k: int) -> dict[str, Any]:
    n = snapshot["n"]
    amps = []
    for idx, re_, im in snapshot["amps"]:
        amps.append({"basis": "|" + format(idx, "0%db" % n) + ">" if n else "|>",
                     "index": idx, "re": re_, "im": im, "probability": round(re_ * re_ + im * im, 8)})
    amps.sort(key=lambda a: (-a["probability"], a["index"]))
    shown = amps[:max(1, top_k)]
    omitted = snapshot.get("p_rest", 0.0) + sum(a["probability"] for a in amps[len(shown):])
    cbits = snapshot.get("cbits", [])
    return {
        "num_qubits": n,
        "nonzero_amplitudes": snapshot.get("total", len(amps)),
        "amplitudes": shown,
        "omitted_probability": round(omitted, 12),
        "bloch": [{"qubit": q, "x": v[0], "y": v[1], "z": v[2]} for q, v in enumerate(snapshot["bloch"])],
        "classical_bits": "".join(str(b) for b in reversed(cbits)),
    }


def _clip(text: str) -> str:
    if len(text) <= MAX_OUTPUT_CHARS:
        return text
    return text[:MAX_OUTPUT_CHARS] + "\n... (output truncated)"


# --------------------------------------------------------------------------- tools

@mcp.tool()
async def run_commands(commands: list[str], seed: int = 7, top_k: int = 16,
                       show_state_tables: bool = False) -> dict[str, Any]:
    """Run simulator commands in a fresh session and return the final state.

    commands: one simulator command per item, e.g. ["INIT 2 2", "H 0", "CX 0 1"].
    seed: RNG seed, so measurement outcomes are reproducible.
    top_k: how many of the most probable basis states to return.
    show_state_tables: keep the state tables the shell prints after each gate.

    Returns per-command output, any errors, and final_state (amplitudes sorted by
    probability, Bloch vector per qubit, classical bits MSB->LSB). Basis states are
    written |q(n-1)...q1 q0>, so q0 is the rightmost bit.
    """
    try:
        script = validate_commands(commands)
        with tempfile.TemporaryDirectory(prefix="qsim-mcp-") as work:
            text = await run_simulator(script + ["STATEJSON"], seed, work)
    except ToolError as e:
        return {"ok": False, "error": str(e)}
    pairs = split_transcript(text, script + ["STATEJSON"])
    state_out = pairs.pop()[1]
    final_state = None
    for line in state_out.splitlines():
        if line.startswith("{"):
            final_state = describe_state(json.loads(line), top_k)
            break
    transcript = []
    for cmd, out in pairs:
        out = out if show_state_tables else strip_state_tables(out)
        transcript.append({"command": cmd, "output": _clip(out.strip())})
    errors = find_errors(pairs)
    return {"ok": not errors, "errors": errors, "final_state": final_state, "transcript": transcript}


_SHOT_LINE = re.compile(r"^\s*\|([01]*)>\s*:\s*(\d+)\s*\(")


@mcp.tool()
async def sample(commands: list[str], shots: int = 1024, seed: int = 7) -> dict[str, Any]:
    """Run a circuit many times and return a histogram of the classical register.

    commands: the circuit, including INIT and the MEASURE <qubit> <cbit> commands whose
    results you want counted, e.g. ["INIT 2 2", "H 0", "CX 0 1", "MEASURE 0 0", "MEASURE 1 1"].
    shots: number of repetitions.
    seed: RNG seed, so the histogram is reproducible.

    Counts are keyed by classical bits written MSB->LSB (c0 is the rightmost bit).
    """
    try:
        script = validate_commands(commands)
        if not 1 <= shots <= MAX_SHOTS:
            raise ToolError("shots must be between 1 and %d" % MAX_SHOTS)
        with tempfile.TemporaryDirectory(prefix="qsim-mcp-") as work:
            with open(os.path.join(work, "circuit.qsim"), "w") as f:
                f.write("\n".join(script) + "\n")
            text = await run_simulator(["SHOTS %d circuit.qsim" % shots], seed, work)
    except ToolError as e:
        return {"ok": False, "error": str(e)}
    counts = {}
    for line in text.splitlines():
        m = _SHOT_LINE.match(line)
        if m:
            counts[m.group(1)] = int(m.group(2))
    result: dict[str, Any] = {"ok": bool(counts), "shots": shots, "counts": counts,
                              "bit_order": "classical bits MSB->LSB (c0 rightmost)"}
    if not counts:
        result["error"] = "no results; does the circuit start with INIT <qubits> <cbits>?"
    elif not any(c.split()[0].upper() == "MEASURE" for c in script):
        result["warning"] = "the circuit has no MEASURE command, so every shot reads the initial classical bits"
    return result


@mcp.tool(name="help")
async def help_tool(topic: str = "ALL") -> str:
    """Return the simulator's command reference.

    topic: ALL (full reference), TOPICS, GATES, ALGORITHMS or UTILITY.
    """
    t = topic.strip().upper()
    if t not in HELP_TOPICS:
        return "Unknown topic %r. Choose one of: %s." % (topic, ", ".join(sorted(HELP_TOPICS)))
    try:
        with tempfile.TemporaryDirectory(prefix="qsim-mcp-") as work:
            text = await run_simulator(["HELP %s" % t], 0, work)
    except ToolError as e:
        return "Error: %s" % e
    return split_transcript(text, ["HELP %s" % t])[0][1].strip()


def _bundle_page(doc: dict[str, Any], title: str) -> str:
    """Embed an export in a copy of viewer/viewer.html (same approach as scripts/render_examples.py)."""
    with open(VIEWER_HTML, encoding="utf-8") as f:
        page = f.read()
    import html as html_mod
    data = json.dumps(doc, separators=(",", ":")).replace("</", "<\\/")
    page = page.replace("<title>Quantum Sim Viewer</title>",
                        "<title>%s - Quantum Sim Viewer</title>" % html_mod.escape(title), 1)
    marker = '<script>\n"use strict";'
    if marker not in page:
        raise ToolError("viewer/viewer.html changed: cannot find where to embed the data")
    return page.replace(marker, "<script>window.QSIM_DATA=%s;</script>\n%s" % (data, marker), 1)


@mcp.tool()
async def visualize(commands: list[str], title: str = "circuit", seed: int = 7) -> dict[str, Any]:
    """Render a circuit as a standalone HTML page that replays it step by step
    (circuit diagram, amplitudes and phases, Bloch spheres).

    commands: the circuit, e.g. ["INIT 2", "H 0", "CX 0 1"]; algorithm commands such as
    GROVER or QPE are shown as their internal steps.
    title: page title, also used in the file name.

    Step recording is limited to 10 qubits for gate-by-gate circuits (12 for algorithms).
    Returns the path of the written HTML file; open it in a browser.
    """
    try:
        script = validate_commands(commands)
        with tempfile.TemporaryDirectory(prefix="qsim-mcp-") as work:
            text = await run_simulator(script + ["EXPORT export.json"], seed, work)
            path = os.path.join(work, "export.json")
            if not os.path.exists(path):
                pairs = split_transcript(text, script + ["EXPORT export.json"])
                why = strip_state_tables(pairs[-1][1]) or "no steps were recorded"
                raise ToolError("nothing to visualize: %s (step recording covers circuits of up "
                                "to 10 qubits, 12 for algorithms)" % why)
            with open(path, encoding="utf-8") as f:
                doc = json.load(f)
        page = _bundle_page(doc, title)
        slug = re.sub(r"[^A-Za-z0-9]+", "-", title).strip("-").lower() or "circuit"
        name = "%s-%s.html" % (slug, time.strftime("%Y%m%d-%H%M%S"))
        try:
            os.makedirs(OUTPUT_DIR, exist_ok=True)
            with open(os.path.join(OUTPUT_DIR, name), "w", encoding="utf-8") as f:
                f.write(page)
        except OSError as e:
            raise ToolError("cannot write the page to %s (%s). In Docker, run the container with "
                            "--user \"$(id -u):$(id -g)\" and mount the folder with :z"
                            % (OUTPUT_DIR, e.strerror or e))
    except ToolError as e:
        return {"ok": False, "error": str(e)}
    # In Docker the file lives on a mounted folder; report where the caller can open it.
    shown_dir = os.environ.get("QSIM_MCP_OUTPUT_DIR_HOST") or OUTPUT_DIR
    return {"ok": True, "path": os.path.join(shown_dir, name), "steps": len(doc.get("steps", [])),
            "num_qubits": doc.get("num_qubits")}


def main() -> None:
    mcp.run()  # stdio transport


if __name__ == "__main__":
    sys.exit(main())
