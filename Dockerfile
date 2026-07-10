# Perturb-seq Copilot — Streamlit app image.
# Heavy scientific stack (scanpy/pertpy/decoupler/jax/numba); build takes a while
# and the image is large (~4 GB). Runtime needs outbound internet for Enrichr,
# OmniPath, and the Anthropic API.
FROM python:3.11-slim

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    PYTHONWARNINGS=ignore \
    MPLBACKEND=Agg \
    NUMBA_CACHE_DIR=/tmp/numba_cache \
    STREAMLIT_SERVER_HEADLESS=true

# Build toolchain (for any sdist fallbacks) + OpenMP runtime + curl for healthcheck.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential gfortran libgomp1 curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Dependencies first for layer caching. Pinned lock = the exact tested stack.
COPY requirements.lock.txt ./
RUN pip install --upgrade pip && \
    pip install --prefer-binary -r requirements.lock.txt

# Application code + config + the small example dataset (powers "Try the example").
COPY .streamlit/ ./.streamlit/
COPY src/ ./src/
COPY scripts/ ./scripts/
COPY prompts/ ./prompts/
COPY templates/ ./templates/
COPY app.py README.md PLAN.md ./
COPY data/dev_subset.h5ad ./data/dev_subset.h5ad

# Writable dirs + non-root user.
RUN mkdir -p outputs/figures outputs/interpret_cache data/_nets /tmp/numba_cache && \
    useradd -m appuser && chown -R appuser /app /tmp/numba_cache
USER appuser

EXPOSE 8501
HEALTHCHECK --interval=30s --timeout=5s --start-period=45s --retries=3 \
  CMD curl -fsS http://localhost:8501/_stcore/health || exit 1

CMD ["streamlit", "run", "app.py", "--server.port=8501", "--server.address=0.0.0.0"]
