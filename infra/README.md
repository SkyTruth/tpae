# Cloud infrastructure

The pipeline runs as one Cloud Run Job per stage, all from the same image. Each job is
named after its script, lowercased with hyphens for underscores (Cloud Run job names
can't contain underscores): `clean-sites`, `get-treatment-cells`, `get-control-cells`,
`extract-cell-covariates`, `mdm-match-cells`, `absolute-effectiveness`,
`relative-effectiveness`. They live in project `tpara-512319`, region `us-central1`, and
the Cloud Workflow `tpara-pipeline` runs them in order for one site group.

| File | Purpose |
|---|---|
| `../Dockerfile` | Pipeline image; runs `python <script>` |
| `../cloudbuild.yaml` | Builds and pushes the image, deploys the jobs and the workflow |
| `deploy_jobs.sh` | Stage list with each job's script, CPU and memory |
| `pipeline.workflow.yaml` | Runs the stage jobs in order |
| `bootstrap.sh` | One-time project setup: APIs, image registry, service accounts, IAM |

## One-time setup

```bash
bash infra/bootstrap.sh
```

## Deploy (after changing code or job settings)

From the repo root:

```bash
gcloud builds submit --project=tpara-512319 --region=us-central1 --config=cloudbuild.yaml --substitutions=_TAG=$(git rev-parse --short HEAD)
```

## Run

Whole pipeline for a site group (a group in `SITE_GROUPS` in `src/utils/variables.py`):

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"site_group":"BOL"}'
```

Split each stage after `clean-sites` into tasks, one per chunk of sites (each task reads its
chunk number from `CLOUD_RUN_TASK_INDEX`):

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"site_group":"BOL","task_count":40}'
```

Only some stages (they still run in pipeline order; the others show as skipped):

```bash
gcloud workflows run tpara-pipeline --project=tpara-512319 --location=us-central1 --data='{"site_group":"BOL","stages":["mdm-match-cells","absolute-effectiveness","relative-effectiveness"]}'
```

One stage on its own:

```bash
gcloud run jobs execute absolute-effectiveness --project=tpara-512319 --region=us-central1 --tasks=1 --update-env-vars=SITE_GROUP=BOL
```

Always pass `--tasks` when running a job by hand. Without it the job uses its default
task count, which for `mdm-match-cells` is 10.

Each job is its own named step in the workflow (`clean_sites`, `get_treatment_cells`, …),
so the console's graph and Steps tab show which job is running, and how long each took.
The workflow's result lists the Cloud Run execution of each stage; its logs are on the
Cloud Run Jobs page.

## Tasks and parallelism

Each stage runs as one job execution of `task_count` tasks. Stages run one after
another, and a stage starts only when every task of the one before has finished. How
many tasks of a stage run at once is set per job in `deploy_jobs.sh`:

| Job | Tasks at once | Why |
|---|---|---|
| `clean-sites` | 1 (always one task) | Plans the run |
| Earth Engine stages: `get-treatment-cells`, `get-control-cells`, `extract-cell-covariates`, `absolute-effectiveness`, `relative-effectiveness` | 1 | Stays under the Earth Engine concurrent request limit |
| `mdm-match-cells` | 10 | No Earth Engine requests; CPU only |

## Limits

- Until the scripts read `CLOUD_RUN_TASK_INDEX`, run with `task_count` 1: every task
  would otherwise process the whole site group.
- Each task must finish within the 24 h task timeout.
- Earth Engine allows 40 concurrent requests per project, shared by everything running
  in it, including local runs.
