#!/usr/bin/env bash
# Create or update one Cloud Run Job per pipeline stage, all running IMAGE.
# Called by cloudbuild.yaml; can also be run by hand after pushing an image.
#
#   bash infra/deploy_jobs.sh us-central1-docker.pkg.dev/tpara-512319/tpara/pipeline:<tag>
set -euo pipefail

IMAGE=$1
PROJECT=tpara-512319
REGION=us-central1
PIPELINE_SA=tpara-pipeline@$PROJECT.iam.gserviceaccount.com

# script  vCPU  memory  parallelism
# chunker runs by hand, before a run (once per WDPA release); the workflow runs the rest,
# with unchunker last to merge the chunks.
# Each job is named after its script, lowercased with hyphens for underscores (Cloud Run
# job names can't contain underscores): src/sites/clean_sites.py -> clean-sites.
# Parallelism is how many of a run's tasks (one per chunk) run at once. Earth Engine
# stages run one task at a time so they stay under the project's concurrent request
# limit; matching makes no Earth Engine requests and runs many at once. gcloud requires
# a job's default task count to be at least its parallelism, so the default task count
# equals the parallelism; the workflow sets the real task count for every run.
STAGES="
src/sites/clean_sites.py                                2  8Gi   1
src/cells/get_treatment_cells.py                        2  8Gi   1
src/cells/get_control_cells.py                          2  8Gi   1
src/covariates/extract_cell_covariates.py               2  8Gi   1
src/matching/MDM_match_cells.py                         8  16Gi  10
src/absolute_effectiveness/absolute_effectiveness.py    2  8Gi   1
src/relative_effectiveness/relative_effectiveness.py    2  8Gi   1
src/sites/unchunker.py                                  4  16Gi  1
src/sites/chunker.py                                    2  8Gi   1
src/national_stats/pipeline/clean_country.py            2  8Gi   1
src/national_stats/pipeline/get_treatment_cells.py      2  8Gi   1
src/national_stats/pipeline/get_control_cells.py        2  8Gi   1
src/national_stats/pipeline/extract_cell_covariates.py  2  8Gi   1
src/national_stats/pipeline/MDM_match_cells.py          8  16Gi  10
src/national_stats/pipeline/relative_effectiveness.py   2  8Gi   1
src/national_stats/pipeline/absolute_effectiveness.py   2  8Gi   1
src/national_stats/pipeline/unchunker.py                4  16Gi  1
src/national_stats/pipeline/chunker.py                  2  8Gi   1
"

echo "$STAGES" | while read -r script cpu memory parallelism; do
  [ -z "$script" ] && continue
  job=$(basename "$script" .py | tr '[:upper:]_' '[:lower:]-')
  # Several national scripts share a name with a site script
  case $script in src/national_stats/*) job=national-$job ;; esac
  gcloud run jobs deploy "$job" \
    --project=$PROJECT --region=$REGION \
    --image="$IMAGE" --args="$script" \
    --service-account=$PIPELINE_SA \
    --cpu="$cpu" --memory="$memory" \
    --tasks="$parallelism" --parallelism="$parallelism" \
    --max-retries=1 --task-timeout=24h \
    --set-env-vars=GOOGLE_CLOUD_PROJECT=$PROJECT
done
