FROM python:3.12-slim-bookworm
ENV PYTHONUNBUFFERED=1 MPLBACKEND=Agg PORT=8080
RUN apt-get update && apt-get install -y --no-install-recommends \
      clustalo fasttree ncbi-tools-bin \
      libgomp1 \
    && ln -sf "$(command -v fasttree || command -v FastTree)" /usr/local/bin/FastTree \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
EXPOSE 8080
CMD ["sh", "-c", "gunicorn -b :${PORT:-8080} --timeout 300 main:app"]
