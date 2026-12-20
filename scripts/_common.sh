# sourced by the shell scripts
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -f "$ROOT/config.sh" ] || { echo "copy config.example.sh to config.sh and edit it" >&2; exit 1; }
source "$ROOT/config.sh"
