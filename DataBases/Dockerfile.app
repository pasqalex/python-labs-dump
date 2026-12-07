FROM python:3.14-slim AS builder

WORKDIR /install

COPY requirements.txt .

RUN apt-get update && \ 
    pip install --no-cache-dir --target=/install/deps -r requirements.txt


FROM python:3.14-slim

ENV PYTHONUNBUFFERED=1
ENV PYTHONPATH=/deps
ENV PATH=/deps/bin:$PATH

WORKDIR /pipe

RUN useradd -m contuser

COPY --from=builder /install/deps /deps

COPY scripts/ /pipe/scripts/
COPY tmp/ /pipe/tmp/

RUN chown -R contuser:contuser /pipe
CMD ["python", "scripts/generator.py"]