# Cloud infrastructure

The pipeline runs as one Cloud Run Job per script, all from the same image, in project
`tpara-512319`, region `us-central1`. Each job is named after its script, lowercased
with hyphens for underscores (Cloud Run job names can't contain underscores):
`clean-sites`, `get-treatment-cells`, `get-control-cells`, `extract-cell-covariates`,
`mdm-match-cells`, `absolute-effectiveness`, `relative-effectiveness`, `unchunker`, and
`chunker`. The Cloud Workflow `tpara-pipeline` runs them in order. The national run
works the same way with its own jobs and workflow (see *National run*).

| File | Purpose |
|---|---|
| `../Dockerfile` | Pipeline image; runs `python <script>` |
| `../cloudbuild.yaml` | Builds and pushes the image, deploys the jobs and both workflows |
| `deploy_jobs.sh` | Job list with each job's script, CPU, memory and parallelism |
| `pipeline.workflow.yaml` | Runs the site jobs in order |
| `national.workflow.yaml` | Runs the national jobs in order |
| `bootstrap.sh` | One-time project setup: APIs, image registry, service accounts, IAM |
| `artifact_cleanup_policy.json` | Deletes images older than 30 days, keeping the 7 newest |

## One-time setup

```bash
bash infra/bootstrap.sh
```

Safe to re-run, e.g. after a permission is added to it.

## Deploy (after changing code or job settings)

From the repo root:

```bash
gcloud builds submit --project=tpara-512319 --region=us-central1 --config=cloudbuild.yaml --substitutions=_TAG=$(git rev-parse --short HEAD)
```

## Chunks

Global runs are split into chunks of up to 700 sites. The `chunker` job divides every
eligible WDPA site into chunks and writes `gs://tpara/chunks/site_chunks.parquet` (each
site's chunk) and `gs://tpara/chunks/chunks.json` (`last_chunk_index`). Run it by hand
before a run, once per WDPA release (re-running moves chunk boundaries):

```bash
gcloud run jobs execute chunker --project=tpara-512319 --region=us-central1 --tasks=1
```

In a chunk run, every stage runs one task per chunk. The workflow passes the chunks as
`CHUNK_IDS` (e.g. `0,1,2`), and task `i` runs chunk `CHUNK_IDS[i]` as site group
`chunk_<n>` (`src/utils/variables.py`). Each chunk's outputs are separate files, and
`unchunker` merges every chunk into `gs://tpara/global_results/`.

## Run

Every chunk in `chunks.json`, then merge:

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"chunks":"all"}'
```

Only some chunks, e.g. to test, or to re-run chunks that failed. `unchunker` checks that
every chunk is complete before merging; `allow_partial` merges only the complete ones
(`unchunker.py --allow-partial`):

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"chunks":[0,1],"allow_partial":true}'
```

One site group from `SITE_GROUPS` instead of chunks, as one task per stage, without
`unchunker`:

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"site_group":"BOL"}'
```

Only some stages, with either of the above (they still run in pipeline order; the others
show as skipped), e.g. after `absolute-effectiveness` failed for chunk 3:

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"chunks":[3],"stages":["absolute-effectiveness","relative-effectiveness","unchunker"]}'
```

One job on its own:

```bash
gcloud run jobs execute absolute-effectiveness --project=tpara-512319 --region=us-central1 --tasks=1 --update-env-vars=SITE_GROUP=chunk_3
```

Always pass `--tasks` when running a job by hand. Without it the job uses its default
task count, which for `mdm-match-cells` is 10.

Each job is its own named step in the workflow (`clean_sites`, `get_treatment_cells`, …),
so the console's graph and Steps tab show which job is running, and how long each took.
The workflow's result lists the Cloud Run execution of each stage; its logs are on the
Cloud Run Jobs page.

## Tasks and parallelism

Each stage runs as one job execution, with one task per chunk. Stages run one after
another, and a stage starts only when every task of the one before has finished. If a
chunk's task still fails after its one retry, the stage's other chunks finish, then the
workflow stops; re-run that chunk from that stage as above. How many tasks of a stage
run at once is set per job in `deploy_jobs.sh`:

| Job | Tasks at once | Why |
|---|---|---|
| Earth Engine stages: `clean-sites`, `get-treatment-cells`, `get-control-cells`, `extract-cell-covariates`, `absolute-effectiveness`, `relative-effectiveness` | 1 | Stays under the Earth Engine concurrent request limit |
| `mdm-match-cells` | 10 | No Earth Engine requests; CPU only |
| `unchunker`, `chunker` | 1 (always one task) | Work on every chunk at once |

## Limits

- Each task must finish within the 24 h task timeout, and the workflow waits up to 7 days
  for a stage.
- Earth Engine allows 40 concurrent requests per project, shared by everything running
  in it, including local runs.
- The site and national runs share that limit, so don't run both at once.

## National run

The national run (`src/national_stats/README.md`) treats each country as one chunk.
Its jobs are its scripts' names with a `national-` prefix, since several share a name
with a site script.

Run `national-chunker` by hand before a run, once per WDPA release. It writes
`gs://tpara/national_run/chunks/country_chunks.parquet` (one country per chunk, largest
first) and `chunks.json`:

```bash
gcloud run jobs execute national-chunker --project=tpara-512319 --region=us-central1 --tasks=1
```

Every country, then merge:

```bash
gcloud workflows run tpara-national-pipeline --project=tpara-512319 --location=us-central1 --data='{"chunks":"all"}'
```

Only some countries, by ISO3 code, e.g. to test or to re-run countries that failed. Like
a site group run, this skips `national-unchunker`:

```bash
gcloud workflows run tpara-national-pipeline --project=tpara-512319 --location=us-central1 --data='{"countries":["CRI","BRA"]}'
```

`chunks` also takes a list of chunk indexes, and `stages` and `allow_partial` work as in
the site workflow, with the national job names. To merge after re-running some
countries, run only the unchunker over every chunk:

```bash
gcloud workflows run tpara-national-pipeline --project=tpara-512319 --location=us-central1 --data='{"chunks":"all","stages":["national-unchunker"]}'
```

Each task finds its country from `COUNTRIES` (ISO3 codes, from `countries`) or
`NATIONAL_CHUNK_IDS` (from `chunks`), at its task index. One job on its own:

```bash
gcloud run jobs execute national-absolute-effectiveness --project=tpara-512319 --region=us-central1 --tasks=1 --update-env-vars=COUNTRIES=CRI
```
