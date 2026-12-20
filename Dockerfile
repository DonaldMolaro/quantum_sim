# quantum_sim as an MCP server (stdio transport).
#
#   docker build -t quantum-sim-mcp .
#   docker run -i --rm quantum-sim-mcp            # the AI host runs this itself
#
# Mount a directory on /output to keep pages written by the visualize tool:
#   docker run -i --rm -v "$PWD/viz:/output" quantum-sim-mcp

FROM python:3.13-slim AS build
RUN apt-get update && apt-get install -y --no-install-recommends g++ make \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
RUN make quantum_sim -j"$(nproc)"

FROM python:3.13-slim
COPY mcp_server/requirements.txt /app/mcp_server/requirements.txt
RUN pip install --no-cache-dir -r /app/mcp_server/requirements.txt
COPY --from=build /src/quantum_sim /app/quantum_sim
COPY mcp_server/server.py /app/mcp_server/server.py
COPY viewer/viewer.html /app/viewer/viewer.html
RUN useradd --create-home --uid 10001 qsim && mkdir -p /output && chown qsim /output
USER qsim
ENV QSIM_BINARY=/app/quantum_sim \
    QSIM_MCP_OUTPUT_DIR=/output \
    PYTHONUNBUFFERED=1
ENTRYPOINT ["python", "/app/mcp_server/server.py"]
