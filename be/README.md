# Perturbation Catalogue back-end

## Environment variables
Before running either of the deployment options below, run `pc_secrets dev`.
`ES_INDEX_SET` is optional and selects a suffixed Elasticsearch index set; it
defaults to the standard indexes when unset.
Set `RELEASE_VERSION_PREFIX=2026.11` for the November 2026 release. Full
dataset downloads redirect to the matching version directory on the public
[EMBL-EBI FTP service](https://ftp.ebi.ac.uk/pub/databases/PerturbationCatalogue/releases/).
Filtered CSV downloads continue to run through the API.
Reprocessed Perturb-seq datasets also provide `format=h5ad` (unfiltered) and
`format=filtered.h5ad` on `/v1/perturb-seq/{dataset_id}/download`, using the
same FTP release version. H5AD downloads do not accept row filters.

Set `RELEASE_ARTIFACT_INVENTORY` to a local file to have the API return a JSON
`404` for artifacts absent from the release. Generate it from the verified
release tree at publication. Put the release version on the first line and
one unescaped path relative to the version directory on each subsequent line
(for example, `crispr/biogrid_1161.metadata.json`). Restart the backend after
replacing the inventory. With the variable unset, the FTP service handles
missing-file responses after the redirect.

If you are running locally and as such connecting to Postges externally, allow connections from your IP:
* https://console.cloud.google.com/sql/instances
* Go to instance
* Connections
* Networking
* Authorised networks → Use my IP → Save

## Local deployment

```bash
python3 -m venv fastapi-env
source fastapi-env/bin/activate
pip install -r requirements.txt
uvicorn main:app --reload
```

## Local tests

See [tests/README.md](tests/README.md). Run with `pc_secrets -v dev && be/fastapi-env/bin/pytest -q be/tests`.

## Docker deployment

```bash
docker build -t perturbation-catalogue-be .
docker run \
  -p 8000:8080 \
  -e ES_URL=${ES_URL} \
  -e ES_USERNAME=${ES_USERNAME} \
  -e ES_PASSWORD=${ES_PASSWORD} \
  -e ES_INDEX_SET=${ES_INDEX_SET:-} \
  -e RELEASE_VERSION_PREFIX=${RELEASE_VERSION_PREFIX} \
  -e PS_HOST=${PS_HOST} \
  -e PS_PORT=${PS_PORT} \
  -e PS_USER=${PS_USER} \
  -e PS_PASSWORD=${PS_PASSWORD} \
  -e PS_DB=${PS_DB} \
  perturbation-catalogue-be
```

## Google Cloud Run deployment

1. Go to https://console.cloud.google.com/run.
1. Deploy container → Continuously deploy from a repository (source or function).
1. Set up cloud build.
1. Choose this repository → Next.
1. Branch: `^main$`; Build type: Dockerfile; Source location: `/be/Dockerfile` → Save.
1. Service name: `perturbation-catalogue-be`.
1. Choose region.
1. Pick: Allow unauthenticated invokations.
1. Billing: Request-based.
1. Container(s), volumes, networking, security → Containers → Variables & Secrets → fill in environment variables: (see the environment variables section above)
1. Networking → Enable checkbox for "Connect to VPC for outbound traffic". Leave default settings, namely; Send traffic directly to a VPC; default network and subnet.
1. Click: Create.

The deployment can then be accessed at the URL shown on the build page.

Set up path trigger:

1. Go to https://console.cloud.google.com/cloud-build/triggers.
1. Edit the perturbation-catalogue-be trigger.
1. Click on “Show included and ignored files filters”.
1. Set “Included files filters (glob)” to `be/**`.
1. Click on “Save”.

Then, repeat the steps above with the following changes:
* Branch: `^dev$`
* Service name: `perturbation-catalogue-be-dev`

Then, repeat the steps above with the following changes:
* Branch: `^main$|^dev$`
* Reverse regex: checked
* Service name: `perturbation-catalogue-be-live`

This will create a deployment which will automatically deploy the latest commit.
