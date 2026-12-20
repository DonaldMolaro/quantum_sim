"""End-to-end tests for the quantum_sim MCP server.

Starts mcp_server/server.py over stdio with the official MCP client, exactly as an AI
host would, and calls each tool. Needs a built ./quantum_sim (make quantum_sim).

    .venv/bin/python -m unittest mcp_server/test_server.py
"""

import functools
import json
import os
import sys
import tempfile
import unittest

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

HERE = os.path.dirname(os.path.abspath(__file__))
BELL = ["INIT 2 2", "H 0", "CX 0 1"]
BELL_MEASURED = BELL + ["MEASURE 0 0", "MEASURE 1 1"]


def with_server(test):
    """Run the test inside its own server session. The MCP client's anyio cancel scopes
    must open and close in the same task, so this cannot live in asyncSetUp/asyncTearDown."""
    @functools.wraps(test)
    async def wrapper(self):
        env = dict(os.environ, QSIM_MCP_OUTPUT_DIR=self.out_dir, QSIM_MCP_MAX_QUBITS="12")
        params = StdioServerParameters(command=sys.executable,
                                       args=[os.path.join(HERE, "server.py")], env=env)
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                self.session = session
                await test(self)
    return wrapper


class ServerTest(unittest.IsolatedAsyncioTestCase):
    def setUp(self):
        self.out_dir = tempfile.mkdtemp(prefix="qsim-mcp-test-")

    async def call(self, name, **args):
        result = await self.session.call_tool(name, args)
        self.assertFalse(result.isError, result.content)
        text = result.content[0].text
        try:
            return json.loads(text)
        except ValueError:
            return text

    @with_server
    async def test_lists_tools(self):
        tools = {t.name for t in (await self.session.list_tools()).tools}
        self.assertEqual(tools, {"run_commands", "sample", "visualize", "help"})

    @with_server
    async def test_run_commands_bell_state(self):
        r = await self.call("run_commands", commands=BELL)
        self.assertTrue(r["ok"], r)
        state = r["final_state"]
        self.assertEqual(state["num_qubits"], 2)
        self.assertEqual([a["basis"] for a in state["amplitudes"]], ["|00>", "|11>"])
        for a in state["amplitudes"]:
            self.assertAlmostEqual(a["probability"], 0.5, places=6)
        self.assertEqual([t["command"] for t in r["transcript"]], BELL)
        self.assertNotIn("=====", json.dumps(r["transcript"]))  # state tables stripped

    @with_server
    async def test_little_endian_basis(self):
        r = await self.call("run_commands", commands=["INIT 3", "X 0"])
        self.assertEqual(r["final_state"]["amplitudes"][0]["basis"], "|001>")

    @with_server
    async def test_errors_are_reported(self):
        r = await self.call("run_commands", commands=["INIT 2", "BOGUS", "H 5"])
        self.assertFalse(r["ok"])
        self.assertEqual([e["command"] for e in r["errors"]], ["BOGUS", "H 5"])

    @with_server
    async def test_file_commands_and_limits_rejected(self):
        for cmds in (["INIT 1", "SAVE /tmp/x"], ["LOAD /etc/passwd"], ["INIT 1", "EXPORT a.json"],
                     ["SHOTS 5 a.qsim"], ["INIT 1", "QUIT"], ["INIT 13"], ["INIT 1\nH 0"], []):
            r = await self.call("run_commands", commands=cmds)
            self.assertFalse(r["ok"], cmds)
            self.assertIn("error", r)

    @with_server
    async def test_sample_is_reproducible(self):
        a = await self.call("sample", commands=BELL_MEASURED, shots=300, seed=11)
        b = await self.call("sample", commands=BELL_MEASURED, shots=300, seed=11)
        self.assertTrue(a["ok"], a)
        self.assertEqual(a["counts"], b["counts"])
        self.assertEqual(set(a["counts"]), {"00", "11"})
        self.assertEqual(sum(a["counts"].values()), 300)

    @with_server
    async def test_sample_rejects_bad_shots(self):
        r = await self.call("sample", commands=BELL_MEASURED, shots=0)
        self.assertFalse(r["ok"])

    @with_server
    async def test_help(self):
        text = await self.call("help", topic="gates")
        self.assertIn("H <j>", text)
        self.assertIn("Unknown topic", await self.call("help", topic="nope"))

    @with_server
    async def test_visualize_writes_viewer_page(self):
        r = await self.call("visualize", commands=BELL, title="Bell pair")
        self.assertTrue(r["ok"], r)
        self.assertEqual(r["steps"], 3)
        self.assertTrue(r["path"].startswith(self.out_dir))
        with open(r["path"], encoding="utf-8") as f:
            page = f.read()
        self.assertIn("window.QSIM_DATA=", page)
        self.assertIn("<title>Bell pair - Quantum Sim Viewer</title>", page)

    def _unwritable_out_dir(self):
        blocker = os.path.join(self.out_dir, "not-a-dir")
        open(blocker, "w").close()
        self.out_dir = os.path.join(blocker, "pages")  # makedirs fails: parent is a file

    async def test_visualize_unwritable_output_dir(self):
        self._unwritable_out_dir()

        @with_server
        async def body(self):
            r = await self.call("visualize", commands=BELL)
            self.assertFalse(r["ok"])
            self.assertIn("cannot write the page", r["error"])
        await body(self)

    @with_server
    async def test_visualize_too_large(self):
        r = await self.call("visualize", commands=["INIT 11", "H 0"])
        self.assertFalse(r["ok"])
        self.assertIn("10 qubits", r["error"])


if __name__ == "__main__":
    unittest.main()
