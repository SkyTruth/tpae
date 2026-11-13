# Pipeline image: run a stage with `docker run <image> src/<stage>/<script>.py`

FROM python:3.14-slim AS build
ENV POETRY_NO_INTERACTION=1 \
    POETRY_VIRTUALENVS_IN_PROJECT=true
RUN pip install --no-cache-dir "poetry==2.3.3"
WORKDIR /tpae
COPY pyproject.toml poetry.lock ./
RUN poetry install --only main --no-root

FROM python:3.14-slim
# Some scripts locate the repo root by a directory named "tpae"
WORKDIR /tpae
COPY --from=build /tpae/.venv .venv
ENV PATH=/tpae/.venv/bin:$PATH \
    PYTHONPATH=/tpae/src \
    PYTHONUNBUFFERED=1
COPY src src
ENTRYPOINT ["python"]
