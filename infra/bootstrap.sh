#!/usr/bin/env bash
# One-time setup of the tpara project for the pipeline: APIs, image registry, service
# accounts and IAM. Safe to re-run. Needs Owner (or equivalent) on the project.
#
#   bash infra/bootstrap.sh
set -euo pipefail
# Fail instead of waiting on a prompt that the hidden output of the existence checks hides
export CLOUDSDK_CORE_DISABLE_PROMPTS=1

PROJECT=tpara-512319
REGION=us-central1
REPO=tpara
BUCKET=tpara

PIPELINE_SA=tpara-pipeline@$PROJECT.iam.gserviceaccount.com    # runs the jobs
WORKFLOWS_SA=tpara-workflows@$PROJECT.iam.gserviceaccount.com  # runs the workflow
BUILD_SA=tpara-build@$PROJECT.iam.gserviceaccount.com          # runs Cloud Build

gcloud services enable --project=$PROJECT \
  artifactregistry.googleapis.com \
  cloudbuild.googleapis.com \
  earthengine.googleapis.com \
  iam.googleapis.com \
  run.googleapis.com \
  workflows.googleapis.com \
  workflowexecutions.googleapis.com

gcloud artifacts repositories describe $REPO --project=$PROJECT --location=$REGION >/dev/null 2>&1 ||
  gcloud artifacts repositories create $REPO --project=$PROJECT --location=$REGION \
    --repository-format=docker --description="tpara pipeline images"
# Delete images older than 30 days, but always keep the 7 most recent (Keep wins)
gcloud artifacts repositories set-cleanup-policies $REPO --project=$PROJECT \
  --location=$REGION --policy="$(dirname "$0")/artifact_cleanup_policy.json"

for sa in "$PIPELINE_SA" "$WORKFLOWS_SA" "$BUILD_SA"; do
  gcloud iam service-accounts describe "$sa" --project=$PROJECT >/dev/null 2>&1 ||
    gcloud iam service-accounts create "${sa%%@*}" --project=$PROJECT
done

project_roles() {
  local member=$1; shift
  for role in "$@"; do
    gcloud projects add-iam-policy-binding $PROJECT --member="serviceAccount:$member" \
      --role="$role" --condition=None --quiet >/dev/null
  done
}

# Jobs: Earth Engine, read/write the bucket, logs
project_roles "$PIPELINE_SA" \
  roles/earthengine.viewer \
  roles/serviceusage.serviceUsageConsumer \
  roles/logging.logWriter
gcloud storage buckets add-iam-policy-binding gs://$BUCKET \
  --member="serviceAccount:$PIPELINE_SA" --role=roles/storage.objectAdmin >/dev/null

# Workflow: run the jobs with per-run overrides, read the chunk list (chunks.json), logs
project_roles "$WORKFLOWS_SA" roles/run.developer roles/logging.logWriter
gcloud storage buckets add-iam-policy-binding gs://$BUCKET \
  --member="serviceAccount:$WORKFLOWS_SA" --role=roles/storage.objectViewer >/dev/null

# Cloud Build: read the uploaded source, push images, deploy jobs and the workflow, logs
project_roles "$BUILD_SA" \
  roles/storage.objectViewer \
  roles/artifactregistry.writer \
  roles/run.developer \
  roles/workflows.editor \
  roles/logging.logWriter

# Acting as the pipeline SA: the build deploys jobs that run as it, and the workflow
# runs those jobs. The build also deploys the workflow to run as the workflows SA.
for sa in "$BUILD_SA" "$WORKFLOWS_SA"; do
  gcloud iam service-accounts add-iam-policy-binding "$PIPELINE_SA" --project=$PROJECT \
    --member="serviceAccount:$sa" --role=roles/iam.serviceAccountUser >/dev/null
done
gcloud iam service-accounts add-iam-policy-binding "$WORKFLOWS_SA" --project=$PROJECT \
  --member="serviceAccount:$BUILD_SA" --role=roles/iam.serviceAccountUser >/dev/null

echo "Bootstrap done for $PROJECT"
