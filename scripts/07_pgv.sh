#!/bin/bash
# The pgv viewer is a static site: serve it locally, or build it and copy it to a bucket.
#   07_pgv.sh serve [port]                 dev server on http://localhost:3010
#   07_pgv.sh build                        production build in $PGV_DIR/build
#   07_pgv.sh publish gs://bucket/path     build, then sync to a public Google Cloud Storage path
# After publish, open https://storage.googleapis.com/<bucket>/<path>/index.html#file=<id>
# Needs Node 16 (pgv's react-scripts 4 does not run on current Node) and `yarn install` done once.
source "$(dirname "$0")/_common.sh"
export PATH=$NODE16_BIN:$PATH
cd "$PGV_DIR"
build() { CI=false GENERATE_SOURCEMAP=false yarn build; }
case "${1:-}" in
  serve)   BROWSER=none PORT=${2:-3010} yarn start;;
  build)   build;;
  publish) [ -n "${2:-}" ] || { echo "publish needs gs://bucket/path" >&2; exit 1; }
           build
           # no-cache so a re-export shows up at once; the demo data and Finder files stay out
           gcloud storage rsync -r --cache-control="no-cache" \
             --exclude='^data/DEMO/.*|^datafiles0\.json$|\.DS_Store$' build "$2";;
  *) sed -n 2,7p "$0"; exit 1;;
esac
